// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

// The Saha regime and cold gas: the regime starts at 2000 K, whatever saha_threshold_nH.
//
// [a] A call that starts below 2000 K above the threshold density is the network's: bit for
//     bit that of use_saha = false, and it succeeds (100-1999 K, 1.1e18-1e22 cm^-3, and at
//     1e16 cm^-3 with the threshold at 1e15).  From 2000 K the Saha regime is used.
// [b] No solver accepts a composition that breaks the element totals: starts next to the
//     root at 100-400 K, where the constants reach the limits of double; and
//     saha_newton_log does not take a step cut down because the balance beyond it is not
//     finite for convergence.
// [c] Where the Saha composition is not found from 2000 K on, the network takes the rest of
//     the call, SolveStatus::saha_unsolved_attempts counts its attempts, and the call
//     succeeds: backward Euler, BDF2 and with ionization.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "core/saha_newton.h"
#include "core/species_composition.h"
#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

namespace {

int failures = 0;
void check(bool ok, const std::string& what, double v) {
  if (!ok) ++failures;
  std::printf("%s %s (%.3e)\n", ok ? "ok  " : "FAIL", what.c_str(), v);
}

template <class M>
using Y = std::array<double, M::N_sp>;
template <class M>
using Table = arche::ReactionTable<M::N_sp, M::N_react>;

// Largest relative error of the element totals of y, and |charge| relative to the charge
// carried, against those of y0.
template <class M>
void totals_error(const Y<M>& y0, const Y<M>& y, double& element, double& charge) {
  element = 0.0;
  double q = 0.0, carried = 0.0;
  for (int i = 0; i < M::N_sp; ++i) {
    const double c = arche::composition::composition_of(M::Species::canonical(i)).q;
    q += c * (y[i] - y0[i]);
    carried += std::abs(c) * y[i];
  }
  charge = carried > 0.0 ? std::abs(q) / carried : 0.0;
  for (int e = 0; e < static_cast<int>(arche::composition::kNElements); ++e) {
    double a = 0.0, b = 0.0;
    for (int i = 0; i < M::N_sp; ++i) {
      const double n = arche::composition::composition_of(M::Species::canonical(i)).n[e];
      a += n * y0[i];
      b += n * y[i];
    }
    if (a > 0.0) element = std::max(element, std::abs(b / a - 1.0));
  }
}

template <class M>
Y<M> molecular(bool light_elements) {
  using Sp = typename M::Sp;
  Y<M> y{};
  y[Sp::H2] = 0.49998;
  y[Sp::H] = 4.0e-5;
  y[Sp::He] = 0.08333;
  if (light_elements) {
    y[Sp::D] = 2.6e-5;
    y[Sp::Li] = 4.65e-10;
  }
  return y;
}

// ---- [b]
template <class M>
void no_false_root(const char* name, const Table<M>& tbl, Y<M> y0) {
  arche::ChemParams p{};
  double element = 0.0;
  int accepted = 0;
  for (double lg = 18.02; lg < 22.1; lg += 0.1) {
    Y<M> from = y0;
    for (double T = 400.0; T > 100.0; T /= 1.02) {
      Y<M> y{};
      if (!arche::integ::saha_at<M>(std::pow(10.0, lg), T, p, tbl, from, y)) continue;
      double e = 0.0, q = 0.0;
      totals_error<M>(from, y, e, q);
      element = std::max(element, e);
      ++accepted;
      if (e < 1.0e-6) from = y;
    }
  }
  check(accepted > 0 && element < 1.0e-9,
        std::string("[b] ") + name + ": element totals of the accepted compositions", element);
}

void no_false_convergence() {
  // f = y - 1 from y = 2, not finite below y = 2 (1 - 1.5e-12): the Newton step (-0.5 in
  // ln y) is finite only after 39 halvings, below the step taken for convergence (1e-12).
  std::array<double, 1> x = {2.0};
  const bool converged = arche::saha_newton_log<1>(
      x, {true}, [](const std::array<double, 1>& y, std::array<double, 1>& f) {
        f[0] = y[0] >= 2.0 * (1.0 - 1.5e-12) ? y[0] - 1.0
                                            : std::numeric_limits<double>::infinity();
      });
  check(!converged, "[b] saha_newton_log: a root behind non-finite balances is not found",
        x[0]);
}

// ---- [a], [c]
template <class M>
arche::ChemFullRates one_call(const Table<M>& tbl, const Y<M>& y, double nH, double T,
                              double dt_over_t_ff, double zeta, arche::ChemParams p,
                              arche::ChemCell<M>& cell) {
  cell.state.y = y;
  cell.state.nH = nH;
  cell.state.T_K = T;
  p.T_rad = 2.725;
  p.T_gr_K = T;
  p.Z_metal = 1.0e-3;
  arche::ChemShielding shield{};
  shield.zeta = zeta;
  const double rho = 1.4 * arche::phys::m_p * nH;
  const double mu = 2.3;
  shield.cnt_column = 0.5 * rho *
                      std::sqrt(arche::phys::pi * arche::phys::k_B * T /
                                (arche::phys::G * mu * arche::phys::m_p * rho));
  const double t_ff = std::sqrt(3.0 * arche::phys::pi / (32.0 * arche::phys::G * rho));
  return arche::chem_full_step<M>(cell, dt_over_t_ff * t_ff, p, shield, tbl);
}

template <class M>
void regime(const char* name, const Table<M>& tbl) {
  using Sp = typename M::Sp;
  Y<M> y = molecular<M>(false);
  if constexpr (M::has_grain) {
    y[Sp::CO] = 7.0e-8;
    y[Sp::H2O] = 1.9e-7;
  }
  int failed = 0, not_network = 0, not_saha = 0;
  for (double nH : {1.0e16, 1.1e18, 1.0e20, 1.0e22})
    for (double T : {100.0, 300.0, 1000.0, 1700.0, 1999.0, 2001.0, 3000.0}) {
      arche::ChemParams p{};
      if (nH < 1.0e18) p.saha_threshold_nH = 1.0e15;
      auto cell = std::make_unique<arche::ChemCell<M>>();
      const auto r = one_call<M>(tbl, y, nH, T, 1.0e-3, 0.0, p, *cell);
      p.use_saha = false;
      auto net = std::make_unique<arche::ChemCell<M>>();
      const auto rn = one_call<M>(tbl, y, nH, T, 1.0e-3, 0.0, p, *net);
      failed += int(r.solver_failed);
      const bool same = cell->state.y == net->state.y && r.Lambda_net == rn.Lambda_net &&
                        r.status.attempted_substeps == rn.status.attempted_substeps;
      if (T < 2000.0) not_network += int(!same || r.status.saha_unsolved_attempts != 0);
      else not_saha += int(same && r.status.saha_unsolved_attempts == 0);
    }
  const std::string tag = std::string("[a] ") + name + ": ";
  check(failed == 0, tag + "failed calls", failed);
  check(not_network == 0, tag + "calls below 2000 K that are not the network's", not_network);
  check(not_saha == 0, tag + "calls from 2000 K that are the network's", not_saha);
}

template <class M>
void unsolved(const char* name, const Table<M>& tbl, const Y<M>& y, double nH, double T) {
  using I = arche::Integrator;
  struct Case {
    const char* name;
    I integrator;
    double zeta;
  };
  for (const Case& c : {Case{"backward Euler", I::BackwardEuler, 0.0},
                        Case{"BDF2", I::BackwardEulerBDF2, 0.0},
                        Case{"zeta = 1e-25 s^-1", I::BackwardEuler, 1.0e-25}}) {
    arche::ChemParams p{};
    p.integrator = c.integrator;
    auto cell = std::make_unique<arche::ChemCell<M>>();
    const auto r = one_call<M>(tbl, y, nH, T, 1.0e-8, c.zeta, p, *cell);
    double element = 0.0, charge = 0.0;
    totals_error<M>(y, cell->state.y, element, charge);
    const std::string tag = std::string("[c] ") + name + ", " + c.name + ": ";
    check(!r.solver_failed && element < 1.0e-9, tag + "the call succeeds, element totals", element);
    check(r.status.saha_unsolved_attempts > 0, tag + "attempts by the network",
          r.status.saha_unsolved_attempts);
  }
}

}  // namespace

int main() {
  using PF = arche::Nakauchi2019;
  using PM = arche::Nakauchi2019_Minimal;
  using MF = arche::Nakauchi2021;
  using MM = arche::Nakauchi2021_Minimal;
  const auto prim = arche::make_zero_metal_table("data/primordial.h5");
  const auto prim_min = arche::make_minimal_table("data/primordial.h5");
  const auto metal = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table("data/metal_grain.h5"));
  const auto metal_min = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(*metal));

  regime<PF>("Nakauchi2019", prim);
  regime<PM>("Nakauchi2019_Minimal", prim_min);
  regime<MF>("Nakauchi2021", *metal);
  regime<MM>("Nakauchi2021_Minimal", *metal_min);

  no_false_convergence();
  no_false_root<PF>("Nakauchi2019", prim, molecular<PF>(true));
  no_false_root<PM>("Nakauchi2019_Minimal", prim_min, molecular<PM>(true));
  no_false_root<MF>("Nakauchi2021", *metal, molecular<MF>(true));
  no_false_root<MM>("Nakauchi2021_Minimal", *metal_min, molecular<MM>(true));

  // Molecular gas with C and O as free atoms, C/O = 2 or CO2-rich: starts from which the
  // metal solver does not find the state.
  Y<MF> cf = molecular<MF>(true);
  cf[MF::Sp::C] = 10.0;
  cf[MF::Sp::O] = 21.0;
  unsolved<MF>("Nakauchi2021", *metal, cf, 1.0e22, 2010.0);
  Y<MM> cm = molecular<MM>(true);
  cm[MM::Sp::C] = 9.8e-4;
  cm[MM::Sp::O] = 4.9e-4;
  unsolved<MM>("Nakauchi2021_Minimal", *metal_min, cm, 1.0e20, 2010.0);
  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
