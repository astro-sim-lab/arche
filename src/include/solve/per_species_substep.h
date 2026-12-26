// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// per_species_substep.h — the per-species first-order backward-difference sub-step
// (ChemSolver::per_species_substep; the scheme of Anninos et al. 1997, as in Yoshida
// et al. 2006, eq. 41), on ARCHE's network.
//
// One sub-step of width h from (y0, T0):
//   1. the rate coefficients k at (y0, T0), held over the sub-step (T fixed);
//   2. in a fixed species order, each species i in turn
//        y_i <- (y_i + h C_i) / (1 + h D_i),
//      where C_i (creation) and D_i y_i (destruction) are this network's rates per H
//      nucleus at the current y, which already holds the species updated before i
//      (Gauss-Seidel); for an absent species D_i is taken at y_i = kProbe;
//      the reactions with a D-bearing species are left out of the C and D of H,
//      H+ and H2; the D-bearing species come last, with every reaction, and the D
//      reactions' amounts h (f - b) at the swept state are then applied to H, H+
//      and H2; each species is solved together
//      with the later species that feeds it most (2x2 of the two backward
//      differences, e.g. H+ with H2+), which is then updated
//      alone in its turn; y_e is finally set from charge neutrality;
//   3. the energy explicitly at T0: e1 = e0 - h (Lambda_chem + Lambda_rad - Gamma),
//      Lambda_chem from the change y1 - y0, Lambda_rad at (y1, T0); T1 from the EOS.
// No local-error estimate: the caller takes h = eps * min(|t_rad|, |t_chem|,
// y_e/|dy_e/dt|, y_H/|dy_H/dt|, and y_H2/|dy_H2/dt| above rho/m_p = 1e7 cm^-3) at the
// sub-step start (per_species_substep_width), and recomputes T1 from e1 at the projected
// abundances. Abundances stay non-negative by construction; the element
// and charge totals are restored by the caller's projection.
//
// C_i and D_i come from the per-reaction rates `var` of compute_rhs (forward rate of
// reaction num at var[num-1], reverse at var[N_react+num-1]) and the reactant/product
// slots of the reaction table: the forward rate destroys each reactant slot and creates
// each product slot, the reverse the opposite; sentinel slots (vacant, photon, cosmic
// ray) are skipped. The sum C - D y is checked against compute_rhs's net rates.
// Models with grains and steps with Lyman-Werner rates (their sinks are added outside
// the reaction table) are not supported.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "core/species_composition.h"
#include "core/state.h"
#include "solve/integrator.h"

namespace arche {
namespace integ {

// Largest |C - D y - r| / (C + D y) accepted from creation_destruction.
constexpr double kSplitTol = 1.0e-10;
// Abundance per H nucleus at which D_i of an absent species is evaluated.
constexpr double kProbe = 1.0e-30;

// Index of D in composition::kElementNames.
inline constexpr int kElementD = 2;
static_assert(composition::kElementNames[kElementD][0] == 'D' &&
                  composition::kElementNames[kElementD][1] == '\0',
              "kElementD must index D");

// Whether each species carries deuterium.
template <class Model>
std::array<bool, Model::N_sp> d_bearing() {
  std::array<bool, Model::N_sp> d{};
  for (int i = 0; i < Model::N_sp; ++i)
    d[i] = composition::composition_of(Model::Species::canonical(i))
               .n[kElementD] > 0;
  return d;
}

// The species order of the sweep: H, H+, He, He+, He++, e, H-, H2+, H2, D, D+, HD+,
// HD, D- (those the model lacks are left out), then the rest in index order.
template <class Model>
std::array<int, Model::N_sp> substep_order() {
  using S = typename Model::Species;
  constexpr int N = Model::N_sp;
  std::array<int, N> order{};
  std::array<bool, N> used{};
  int n = 0;
  for (SpId id : {SpId::H, SpId::Hp, SpId::He, SpId::Hep, SpId::Hepp, SpId::e,
                  SpId::Hm, SpId::H2p, SpId::H2, SpId::D, SpId::Dp, SpId::HDp,
                  SpId::HD, SpId::Dm}) {
    const int s = S::local(id);
    if (s < 0) continue;
    order[n++] = s;
    used[s] = true;
  }
  for (int i = 0; i < N; ++i)
    if (!used[i]) order[n++] = i;
  return order;
}

// Creation C and destruction D (so that dy_i/dt = C_i - D_i y_i) from the per-reaction
// rates of compute_rhs. Returns the largest |C - D y - r| relative to the gross rate,
// for the consistency check.
// skip (optional): reactions (by table position) left out of C and D; the
// consistency check is then meaningless and the return value is 0.
template <class Model>
double creation_destruction(const std::array<double, Model::N_sp>& y,
                            const std::array<double, Model::N_sp>& r,
                            const std::array<double, 2 * Model::N_react>& var,
                            const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                            std::array<double, Model::N_sp>& C,
                            std::array<double, Model::N_sp>& D,
                            const std::array<bool, Model::N_react>* skip = nullptr) {
  constexpr int N = Model::N_sp;
  constexpr int NR = Model::N_react;
  std::array<double, N> Dy{};
  C.fill(0.0);
  for (int ire = 0; ire < NR; ++ire) {
    const auto& rx = tbl.reactions[ire];
    if (rx.num < 1 || rx.num > NR) continue;
    if (skip && (*skip)[ire]) continue;
    const double f = var[rx.num - 1], b = var[NR + rx.num - 1];
    for (int s : rx.reactants)
      if (s >= 0 && s < N) {
        Dy[s] += f;
        C[s] += b;
      }
    for (int s : rx.products)
      if (s >= 0 && s < N) {
        C[s] += f;
        Dy[s] += b;
      }
  }
  double worst = 0.0;
  for (int i = 0; i < N; ++i) {
    D[i] = y[i] > 0.0 ? Dy[i] / y[i] : 0.0;
    const double gross = C[i] + Dy[i];
    if (!skip && gross > 0.0)
      worst = std::max(worst, std::abs(C[i] - Dy[i] - r[i]) / gross);
  }
  return worst;
}

// Flux from species `from` into species `to` [per H nucleus s^-1]: the rates (both
// directions) of the reactions that consume one `from` and produce `to`, times the
// number of `to` produced. skip as in creation_destruction.
template <class Model>
double transfer_flux(const std::array<double, 2 * Model::N_react>& var,
                     const ReactionTable<Model::N_sp, Model::N_react>& tbl, int from,
                     int to, const std::array<bool, Model::N_react>* skip = nullptr) {
  constexpr int NR = Model::N_react;
  double F = 0.0;
  for (int ire = 0; ire < NR; ++ire) {
    const auto& rx = tbl.reactions[ire];
    if (rx.num < 1 || rx.num > NR) continue;
    if (skip && (*skip)[ire]) continue;
    int nf_r = 0, nt_r = 0, nf_p = 0, nt_p = 0;
    for (int s : rx.reactants) {
      nf_r += s == from;
      nt_r += s == to;
    }
    for (int s : rx.products) {
      nf_p += s == from;
      nt_p += s == to;
    }
    if (nf_r == 1 && nt_p > 0) F += nt_p * var[rx.num - 1];       // forward
    if (nf_p == 1 && nt_r > 0) F += nt_r * var[NR + rx.num - 1];  // reverse
  }
  return F;
}

// The sub-step width eps * min(|t_rad|, |t_chem|, y_e/|dy_e/dt|, y_H/|dy_H/dt|, and
// y_H2/|dy_H2/dt| above rho/m_p = 1e7 cm^-3) at (y, T) [s]; +inf when nothing changes.
template <class Model>
double per_species_substep_width(double nH, const std::array<double, Model::N_sp>& y,
                             double T, const ChemParams& p,
                             const ChemShielding& shield, const EscOf<Model>& es,
                             const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                             double eps) {
  using Sp = typename Model::Sp;
  Context<Model> c;
  if (!make_context<Model>(nH, y, T, 1.0, p, shield, tbl, es, nullptr, c, nullptr,
                           false, true))
    return 0.0;
  Eval<Model> ev;
  evaluate<Model>(c, y, T, &ev);
  // Lambda_chem as a rate: the change dy = r over a unit time.
  double L_chem = 0.0;
  compute_chemistry_cooling<Model>(y, ev.r, ev.k, nH, T, 1.0, p.h2heat_ncr,
                                   &p.h2heat_cascade, p.mass_factor_per_h_nucleus,
                                   L_chem,
                                   cont_emission_at_abundances(p.cont_emission,
                                                               Model::has_grain));
  // t_cool = min(|t_rad|, |t_chem|), the radiative (net of heating) and chemical
  // times taken separately, so that their cancellation does not lift the limit.
  const double edot_rad = ev.rad_end.total() - ev.Gamma;  // [erg g^-1 s^-1]
  double t = std::numeric_limits<double>::infinity();
  if (edot_rad != 0.0) t = std::min(t, c.e0 / std::abs(edot_rad));
  if (L_chem != 0.0) t = std::min(t, c.e0 / std::abs(L_chem));
  auto lim = [&](int s) {
    if (y[s] > 0.0 && ev.r[s] != 0.0) t = std::min(t, y[s] / std::abs(ev.r[s]));
  };
  lim(Sp::e);
  lim(Sp::H);
  // H2 enters the limit above rho/m_p = 1e7 cm^-3 (n_H times the mass per H nucleus
  // in units of m_p).
  if (nH * p.mass_factor_per_h_nucleus > 1.0e7) lim(Sp::H2);
  return eps * t;
}

// One sub-step of width h from (y0, T0) (see the header). The result carries the
// end state, the rates the energy update used (rad_mean = rad_end, at (y1, T0)),
// L_chem and Gamma over the sub-step, like a backward-Euler StepResult.
template <class Model>
StepResult<Model> per_species_substep(
    double nH, const std::array<double, Model::N_sp>& y0, double T0, double h,
    const ChemParams& p, const ChemShielding& shield, const EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl) {
  constexpr int N = Model::N_sp;
  StepResult<Model> s;
  s.reason = SolveFailure::nonfinite;
  Context<Model> c;
  if (!make_context<Model>(nH, y0, T0, h, p, shield, tbl, es0, nullptr, c, nullptr,
                           false, true))
    return s;
  Eval<Model> ev0;
  evaluate<Model>(c, y0, T0, &ev0);  // k at (y0, T0)
  // The D network stays out of the updates of H, H+ and H2: every reaction with a
  // D-bearing species is left out of their C and D; the D-bearing species are updated
  // last, with every reaction; then the amounts h (f_j - b_j) of the D reactions, at the
  // state after the sweep, are applied to H, H+ and H2. The fast D-H exchange (D+ + H <-> D +
  // H+) otherwise damps the H+ recombination by 1/(1 + h D_H+) inside the sweep.
  // The other species keep the D reactions in their updates: an explicit amount on a
  // trace species (H-, HeH+, ...) would turn it negative unless h is small.
  using Sp = typename Model::Sp;
  constexpr int NR = Model::N_react;
  static const std::array<bool, N> isD = d_bearing<Model>();
  auto masked = [](int i) { return i == Sp::H || i == Sp::Hp || i == Sp::H2; };
  std::array<bool, NR> dRx{};
  for (int ire = 0; ire < NR; ++ire) {
    const auto& rx = tbl.reactions[ire];
    for (int sp : rx.reactants) dRx[ire] = dRx[ire] || (sp >= 0 && sp < N && isD[sp]);
    for (int sp : rx.products) dRx[ire] = dRx[ire] || (sp >= 0 && sp < N && isD[sp]);
  }
  std::array<int, N> order{};
  {
    int n = 0;
    for (int i : substep_order<Model>())
      if (!isD[i]) order[n++] = i;
    for (int i : substep_order<Model>())
      if (isD[i]) order[n++] = i;
  }
  std::array<double, N> y = y0, r{}, C{}, D{};
  std::array<double, 2 * NR> var{};
  for (int k = 0; k < N; ++k) {
    const int i = order[k];
    compute_rhs<Model>(ev0.k, nH, y, tbl, r, var);
    // The split must reproduce the network's net rates (to rounding); a reaction
    // whose rate law the table slots do not describe would break it.
    if (creation_destruction<Model>(y, r, var, tbl, C, D) > kSplitTol) {
      s.reason = SolveFailure::output_rejected;
      return s;
    }
    const std::array<bool, NR>* skip = masked(i) ? &dRx : nullptr;
    if (skip) creation_destruction<Model>(y, r, var, tbl, C, D, skip);
    // An absent species has no D_i from Dy_i / y_i: take it at a probe abundance,
    // at which every destruction channel of species i is linear in y_i.
    if (!(y[i] > 0.0)) {
      std::array<double, N> yp = y, rp{}, Cp{}, Dp{};
      std::array<double, 2 * NR> vp{};
      yp[i] = kProbe;
      compute_rhs<Model>(ev0.k, nH, yp, tbl, rp, vp);
      creation_destruction<Model>(yp, rp, vp, tbl, Cp, Dp, skip);
      D[i] = Dp[i];
    }
    double yi = (y[i] + h * C[i]) / (1.0 + h * D[i]);
    // Species i (= a) is solved together with the species b not yet updated in this
    // sweep that feeds it the largest flux: a fast exchange with a later species
    // (H2+ + H -> H2 + H+, LiH + H -> Li + H2, LiH+ + H -> Li+ + H2, D+ + H -> D + H+, ...)
    // otherwise takes b's old value in C_a while b's own update balances it at the new
    // a, which breaks the totals by h times the gross exchange rate. The 2x2 of the two
    // backward differences:
    //   (1 + h D_a) a' - h T_ab b'  = a + h (C_a - T_ab b)
    //   -h T_ba a'  + (1 + h D_b) b' = b + h (C_b - T_ba a)
    // T_ab, T_ba: conversion frequencies b -> a and a -> b [s^-1], at kProbe for an
    // absent species; b is then updated alone in its turn.
    {
      int b = -1;
      double F_best = 0.0;
      const std::array<bool, NR>* skip_any = nullptr;
      for (int pos = k + 1; pos < N; ++pos) {
        const int j = order[pos];
        const std::array<bool, NR>* sk = (masked(i) || masked(j)) ? &dRx : nullptr;
        const double F = transfer_flux<Model>(var, tbl, j, i, sk);
        if (F > F_best) {
          F_best = F;
          b = j;
          skip_any = sk;
        }
      }
      if (b >= 0) {
        const int a = i;
        const std::array<bool, NR>* skip_b = masked(b) ? &dRx : nullptr;
        std::array<double, N> yp = y, rp{}, Cb{}, Db{};
        std::array<double, 2 * NR> vp{};
        if (!(yp[a] > 0.0)) yp[a] = kProbe;
        if (!(yp[b] > 0.0)) yp[b] = kProbe;
        compute_rhs<Model>(ev0.k, nH, yp, tbl, rp, vp);
        const double T_ab = transfer_flux<Model>(vp, tbl, b, a, skip_any) / yp[b];
        const double T_ba = transfer_flux<Model>(vp, tbl, a, b, skip_any) / yp[a];
        creation_destruction<Model>(yp, rp, vp, tbl, Cb, Db, skip_b);  // D_b
        const double D_b = Db[b];
        creation_destruction<Model>(y, r, var, tbl, Cb, Db, skip_b);  // C_b at y
        const double a11 = 1.0 + h * D[a], a12 = -h * T_ab;
        const double a21 = -h * T_ba, a22 = 1.0 + h * D_b;
        const double b1 = y[a] + h * (C[a] - T_ab * y[b]);
        const double b2 = y[b] + h * (Cb[b] - T_ba * y[a]);
        yi = (b1 * a22 - a12 * b2) / (a11 * a22 - a12 * a21);
      }
    }
    if (!arche::is_finite(yi) || yi < 0.0) return s;
    y[i] = yi;
  }
  // The D reactions' amounts on H, H+ and H2.
  compute_rhs<Model>(ev0.k, nH, y, tbl, r, var);
  std::array<double, N> dy{};
  for (int ire = 0; ire < NR; ++ire) {
    if (!dRx[ire]) continue;
    const auto& rx = tbl.reactions[ire];
    if (rx.num < 1 || rx.num > NR) continue;
    const double A = h * (var[rx.num - 1] - var[NR + rx.num - 1]);
    for (int sp : rx.reactants)
      if (sp >= 0 && sp < N) dy[sp] -= A;
    for (int sp : rx.products)
      if (sp >= 0 && sp < N) dy[sp] += A;
  }
  for (int i = 0; i < N; ++i) {
    if (!masked(i)) continue;
    const double yi = y[i] + dy[i];
    if (!arche::is_finite(yi) || yi < 0.0) return s;
    y[i] = yi;
  }
  // The electrons from charge neutrality after every sub-step: the sweep updates e and
  // the ions separately, with an imbalance of
  // first order in h that the projection would otherwise spread over all species.
  {
    static const std::array<int, N> q = [] {
      std::array<int, N> a{};
      for (int i = 0; i < N; ++i)
        a[i] = composition::composition_of(Model::Species::canonical(i)).q;
      return a;
    }();
    double ne = 0.0;
    for (int i = 0; i < N; ++i)
      if (i != Sp::e) ne += q[i] * y[i];
    if (!arche::is_finite(ne) || ne < 0.0) return s;
    y[Sp::e] = ne;
  }
  Eval<Model> ev1;
  evaluate<Model>(c, y, T0, &ev1);  // L_chem from y - y0, Lambda_rad at (y, T0)
  const double mH = p.mass_factor_per_h_nucleus;
  const double e1 =
      c.e0 - h * (ev1.L_chem + ev1.rad_end.total() - ev1.Gamma);
  if (!arche::is_finite(e1) || !(e1 > 0.0)) return s;
  const double T1 =
      thermo::temperature_from_specific_internal_energy<Model>(y, mH, e1);
  if (!arche::is_finite(T1) || !(T1 > 0.0)) return s;
  s.ok = true;
  s.reason = SolveFailure::none;
  s.y = y;
  s.T = T1;
  s.var = ev1.var;
  s.L_chem = ev1.L_chem;
  s.Gamma = ev1.Gamma;
  s.rad_mean = ev1.rad_end;
  s.rad_end = ev1.rad_end;
  s.es_end = ev1.es_end;
  return s;
}

}  // namespace integ
}  // namespace arche
