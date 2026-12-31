// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// photo_reverse_levels.cc — ChemParams::photo_reverse_levels (core/state.h,
// kinetics/hydrogen_excitation.h weigh_recombination_reverse,
// weight_photo_reverses): the photon reverse of H+ + e -> H + photon (row 2,
// case B) by entrance level.
//
// Checks:
//   [a] table of f_n = alpha_n / alpha_B: every entry in (0, 1), f_>5 > 0 at
//       every node, recombination_fractions reproduces the nodes, holds the end
//       values outside 10 K-10^6 K and gives NaN for T <= 0 or NaN; default
//       ChemParams = populations.
//   [b] recombination_reverse_weight: all b = 1 with s = 1/4 gives 1 (1e-14) at
//       every node; b_2..b_5 = 0 gives 0; a hand case at log10 T = 3.6 against
//       the table values written out (1e-13).
//   [c] weigh_recombination_reverse: (i) a collision-dominated state from solve
//       (b_2, b_3 = 1 and s = 1/4 within 1e-3) gives k within 2e-3; (ii) a
//       low-density state gives k W of [b] (b_n from solve) within 1e-12;
//       (iii) populations at LTE for a field temperature T_f give k within
//       1e-13 (b_n is taken against LTE at T_f); (iv) 0 stays 0, NaN
//       populations give NaN, a cold state (50 K, x_n underflowing) gives a
//       finite value; (v) weight_photo_reverses with lte leaves the coefficient
//       bit for bit, with populations gives k W.
//   [d] kernel (Nakauchi2019, Nakauchi2019_Minimal, Nakauchi2021,
//       Nakauchi2021_Minimal), compute_base_rates at optically thick states:
//       populations and lte differ in the case-B reverse slot only, by the W of
//       [b] with b_n from solve at the kernel's inputs (1e-12); the reverse of
//       H + e -> H- + photon and every other slot bit for bit.  Nakauchi2021
//       with PhotoReverseField::Mix, Z = 1e-3, n_H = 1e14 cm^-3, T = 500 K,
//       T_gr = 800 K (the grain term is the whole coefficient): populations /
//       lte = W at T_gr, b_n against LTE at T_gr (1e-10); T_gr = 300 K (the gas
//       term dominates): between W(T) and W(T)(1 + 1e-3).
//   [e] chem_full_step rejects a cast photo_reverse_levels.
//
// Usage:  photo_reverse_levels [primordial.h5] [metal_grain.h5]

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "half_jeans_column.h"
#include "solve/chemistry.h"

namespace {

using namespace arche;
namespace hx = arche::hydrogen_excitation;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool bit_eq(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

double rel(double a, double b) {
  const double s = std::max(std::abs(a), std::abs(b));
  return s > 0.0 ? std::abs(a - b) / s : 0.0;
}

hx::Shells departures(const hx::AtomicFractions& atom, double T) {
  hx::Shells b{};
  for (int n = 1; n <= 5; ++n)
    b[n - 1] = atom.partition * atom.x[n - 1] *
               std::exp(hx::energy(n) / (phys::k_B_eV * T)) / (n * n);
  return b;
}

void check_table() {
  const auto& t = hx::recombination_fractions_table;
  bool in_range = true, high_pos = true, nodes = true;
  double min_high = 1.0;
  for (int i = 0; i < 51; ++i) {
    double sum = 0.0;
    for (double f : t[i]) {
      in_range = in_range && f > 0.0 && f < 1.0;
      sum += f;
    }
    min_high = std::min(min_high, 1.0 - sum);
    high_pos = high_pos && 1.0 - sum > 0.0;
    const auto f = hx::recombination_fractions(std::pow(10.0, 1.0 + 0.1 * i));
    for (int k = 0; k < 5; ++k) nodes = nodes && rel(f[k], t[i][k]) < 1.0e-12;
  }
  check(in_range, "every f_n of the table in (0, 1)");
  char buf[160];
  std::snprintf(buf, sizeof buf, "f_>5 = 1 - sum > 0 at every node (min %.5f)",
                min_high);
  check(high_pos, buf);
  check(nodes, "recombination_fractions reproduces the 51 nodes (1e-12)");
  const auto lo = hx::recombination_fractions(1.0);
  const auto hi = hx::recombination_fractions(1.0e8);
  bool ends = true;
  for (int k = 0; k < 5; ++k)
    ends = ends && lo[k] == t[0][k] && hi[k] == t[50][k];
  check(ends, "held at the end values below 10 K and above 1e6 K");
  check(std::isnan(hx::recombination_fractions(0.0)[0]) &&
            std::isnan(hx::recombination_fractions(-5.0)[2]) &&
            std::isnan(hx::recombination_fractions(std::nan(""))[4]),
        "T <= 0 or NaN gives NaN");
  check(ChemParams{}.photo_reverse_levels == PhotoReverseLevels::populations,
        "ChemParams{}.photo_reverse_levels == populations");
}

void check_weight() {
  double err_lte = 0.0, max_zero = 0.0;
  for (int i = 0; i <= 50; ++i) {
    const auto f = hx::recombination_fractions(std::pow(10.0, 1.0 + 0.1 * i));
    const hx::Shells one{1., 1., 1., 1., 1.}, zero{1., 0., 0., 0., 0.};
    err_lte = std::max(err_lte,
                       std::abs(hx::recombination_reverse_weight(f, one, .25) - 1.));
    max_zero = std::max(max_zero,
                        std::abs(hx::recombination_reverse_weight(f, zero, .1)));
  }
  char buf[200];
  std::snprintf(buf, sizeof buf, "LTE (b = 1, s = 1/4) gives W = 1: max |W - 1| = %.2e",
                err_lte);
  check(err_lte < 1.0e-14, buf);
  check(max_zero == 0.0, "b_2..b_5 = 0 gives W = 0");
  // log10 T = 3.6: f = 0.06977, 0.17608, 0.15635, 0.10857, 0.07944 (table row).
  const auto f = hx::recombination_fractions(std::pow(10.0, 3.6));
  const hx::Shells b{1., 0.07, 1.e-3, 2.e-3, 3.e-3};
  const double hand = 0.07 * (4. * 0.1 * 0.06977 + (4. / 3.) * 0.9 * 0.17608) +
                      0.15635e-3 + 0.10857 * 2.e-3 +
                      (1. - 0.06977 - 0.17608 - 0.15635 - 0.10857) * 3.e-3;
  const double W = hx::recombination_reverse_weight(f, b, 0.1);
  std::snprintf(buf, sizeof buf, "hand case at log10 T = 3.6: W = %.10e, hand %.10e",
                W, hand);
  check(rel(W, hand) < 1.0e-13, buf);
}

void check_weigh() {
  char buf[240];
  // (i) collision-dominated
  {
    const double T = 6500.0;
    const auto atom = hx::solve(T, 1.e18, 1.e12, 1.e12, 1.e6, std::array<double, 10>{});
    const auto b = departures(atom, T);
    const double k = hx::weigh_recombination_reverse(1.0, atom, T);
    std::snprintf(buf, sizeof buf,
                  "collision-dominated (b_2 %.6f, b_3 %.6f, s %.6f): k W / k = %.6f",
                  b[1], b[2], atom.s_fraction, k);
    check(std::abs(b[1] - 1.) < 1e-3 && std::abs(b[2] - 1.) < 1e-3 &&
              std::abs(atom.s_fraction - .25) < 1e-3 && std::abs(k - 1.) < 2e-3,
          buf);
  }
  // (ii) low density, (iv), (v)
  {
    const double T = 6500.0, k0 = 3.7e-9;
    const auto atom = hx::solve(T, 90., 1., 1.e20, 1.e14, std::array<double, 10>{});
    const auto b = departures(atom, T);
    const double W = hx::recombination_reverse_weight(hx::recombination_fractions(T), b,
                                                      atom.s_fraction);
    const double k = hx::weigh_recombination_reverse(k0, atom, T);
    std::snprintf(buf, sizeof buf,
                  "low density (b_2 %.3e, s %.3e, W %.4e): k W within 1e-12 (%.2e)",
                  b[1], atom.s_fraction, W, rel(k, k0 * W));
    check(rel(k, k0 * W) < 1.0e-12, buf);
    check(hx::weigh_recombination_reverse(0.0, atom, T) == 0.0, "0 stays 0");
    auto bad = atom;
    bad.x.fill(std::numeric_limits<double>::quiet_NaN());
    check(std::isnan(hx::weigh_recombination_reverse(k0, bad, T)),
          "NaN populations give NaN");
    constexpr int N = 1;
    std::array<double, 2 * N> kk{1., k0};
    DirectRates<N> sink{kk};
    ChemParams p;
    p.photo_reverse_levels = PhotoReverseLevels::lte;
    hx::weight_photo_reverses<N>(sink, atom, T, p, 0);
    check(bit_eq(kk[N], k0), "weight_photo_reverses with lte: bit for bit");
    p.photo_reverse_levels = PhotoReverseLevels::populations;
    hx::weight_photo_reverses<N>(sink, atom, T, p, 0);
    check(rel(kk[N], k0 * W) < 1.0e-12, "weight_photo_reverses with populations: k W");
  }
  // (iii) LTE at a field temperature T_f
  {
    double worst = 0.0;
    for (double T_f : {300., 3000., 2.e4}) {
      hx::AtomicFractions atom{};
      const double kT = phys::k_B_eV * T_f;
      double Z = 1.;
      for (int n = 2; n <= 5; ++n) Z += n * n * std::exp(-hx::energy(n) / kT);
      for (int n = 1; n <= 5; ++n)
        atom.x[n - 1] = n * n * std::exp(-hx::energy(n) / kT) / Z;
      atom.partition = 1.;  // the gas-temperature partition is not used
      atom.s_fraction = .25;
      worst = std::max(worst, rel(hx::weigh_recombination_reverse(2.e-7, atom, T_f), 2.e-7));
    }
    std::snprintf(buf, sizeof buf,
                  "LTE populations at T_f = 300, 3000, 2e4 K weighted at T_f: max rel %.2e",
                  worst);
    check(worst < 1.0e-13, buf);
  }
  // (iv) cold state
  {
    const double T = 50.0;
    const auto atom = hx::solve(T, 1.e12, 1.e-2, 1.e15, 1.e10, std::array<double, 10>{});
    const double k = hx::weigh_recombination_reverse(1.e-300, atom, T);
    std::snprintf(buf, sizeof buf, "cold state (50 K, x_2 %.2e): finite k W = %.3e",
                  atom.x[1], k);
    check(std::isfinite(k) && k >= 0.0, buf);
  }
}

template <class Model, class Table>
std::vector<double> rates(const Table& tbl, double nH, double T, double mu,
                          const std::array<double, Model::N_sp>& y,
                          PhotoReverseLevels lv, PhotoReverseField field, double Z,
                          double T_gr) {
  using Sp = typename Model::Sp;
  ChemParams p;
  p.T_rad = 2.725;
  p.T_gr_K = T_gr;
  p.Z_metal = Z;
  p.photo_reverse_levels = lv;
  p.photo_reverse_field = field;
  p.electron_fraction = y[Sp::e];
  p.Hm = y[Sp::Hm];  // the photon depth of the default (abundances_tau) reads these
  p.Hp = y[Sp::Hp];
  p.H = y[Sp::H];
  p.H2 = 2.0 * y[Sp::H2];
  p.He = y[Sp::He];
  auto k = std::make_unique<std::array<double, 2 * Model::N_react>>();
  compute_base_rates<Model>(nH, T, mu, p, tbl, *k, half_jeans_column(nH, T, mu));
  return std::vector<double>(k->begin(), k->end());
}

template <class Model, class Table>
void check_kernel(const char* name, const Table& tbl) {
  using Sp = typename Model::Sp;
  constexpr int N = Model::N_react;
  const int fwd = Model::cooling::rate_idx::Hp_rec_caseB;
  struct State {
    double nH, T, ye;
  };
  auto composition = [](double ye) {
    std::array<double, Model::N_sp> y{};
    y[Sp::H] = 0.6;
    y[Sp::H2] = 0.2;
    y[Sp::He] = 0.08;
    y[Sp::e] = ye;
    y[Sp::Hp] = ye;
    return y;
  };
  // The kernel's inputs of solve (MassPerH::Constant, mu = 2).
  const double mu = 2.0;
  auto levels = [&](double nH, double T, double ye) {
    const double rho = nH * kMassPerHConstant * phys::m_p;
    const double lj = std::sqrt(phys::pi * phys::k_B * T / (phys::G * mu * phys::m_p * rho));
    return hx::solve(T, nH * 0.6, nH * ye, .5 * lj,
                     std::sqrt(3. * phys::pi / (32. * phys::G * rho)),
                     std::array<double, 10>{});
  };
  // log10 R = log10(rho / T6^3) > -5 (kappa_LTE > 0).
  for (const State s : {State{1.e16, 3000., 1.e-9}, State{1.e16, 3000., 1.e-6},
                        State{1.e17, 5000., 1.e-7}}) {
    const auto y = composition(s.ye);
    const auto kp = rates<Model>(tbl, s.nH, s.T, mu, y, PhotoReverseLevels::populations,
                                 PhotoReverseField::Tgas, 0.0, 20.0);
    const auto kl = rates<Model>(tbl, s.nH, s.T, mu, y, PhotoReverseLevels::lte,
                                 PhotoReverseField::Tgas, 0.0, 20.0);
    const auto atom = levels(s.nH, s.T, s.ye);
    const auto b = departures(atom, s.T);
    const double W = hx::recombination_reverse_weight(hx::recombination_fractions(s.T),
                                                      b, atom.s_fraction);
    std::vector<int> diff;
    for (int i = 0; i < 2 * N; ++i)
      if (!bit_eq(kp[i], kl[i])) diff.push_back(i);
    const bool slot_ok = diff.size() == 1 && diff[0] == fwd + N;
    const double r2 = kp[fwd + N] / kl[fwd + N];
    char buf[300];
    std::snprintf(buf, sizeof buf,
                  "%s n_H %.0e T %.0f y(e) %.0e (k_rev %.2e, b_2 %.3e, W %.3e): %zu slot(s) "
                  "differ; ratio / W - 1 = %.2e",
                  name, s.nH, s.T, s.ye, kl[fwd + N], b[1], W, diff.size(), r2 / W - 1.);
    check(kl[fwd + N] > 0.0 && slot_ok && rel(r2, W) < 1.0e-12, buf);
  }
  if constexpr (std::is_same_v<Model, Nakauchi2021>) {
    // Dust-thick cold gas (kappa_LTE = 0; tau from the grains), T_gr below and
    // above T and below the sublimation temperatures.
    const double nH = 1.e14, T = 500., Z = 1.e-3, ye = 1.e-7;
    const auto y = composition(ye);
    const auto atom = levels(nH, T, ye);
    const int r = fwd + N;
    for (const double T_gr : {300., 800.}) {
      auto run = [&](PhotoReverseLevels lv, PhotoReverseField f) {
        return rates<Model>(tbl, nH, T, mu, y, lv, f, Z, T_gr);
      };
      const auto lt = run(PhotoReverseLevels::lte, PhotoReverseField::Tgas);
      const auto lm = run(PhotoReverseLevels::lte, PhotoReverseField::Mix);
      const auto pm = run(PhotoReverseLevels::populations, PhotoReverseField::Mix);
      // At 800 K the grain term is ~1e51 times the gas term (K(T_gr) / K(T)), so
      // populations / lte = W(T_gr), b_n against LTE at T_gr.  At 300 K the gas
      // term dominates the lte coefficient, and the ratio lies between W(T) and
      // W(T)(1 + 1e-3): the cold field adds photoionization of the n = 5 level
      // (0.54 eV), populated at T, which is not small against LTE at 300 K.
      const double r_pm = pm[r] / lm[r];
      char buf[300];
      bool ok = lm[r] > 0.0;
      if (T_gr > T) {
        const double W = hx::weigh_recombination_reverse(lm[r], atom, T_gr) / lm[r];
        std::snprintf(buf, sizeof buf,
                      "%s Mix, T_gr = %.0f K (mix / gas coefficient %.2e): ratio = W(T_gr) "
                      "= %.3e within 1e-10 (%.2e)",
                      name, T_gr, lm[r] / lt[r], W, rel(r_pm, W));
        ok = ok && rel(r_pm, W) < 1.0e-10;
      } else {
        const double W = hx::weigh_recombination_reverse(lt[r], atom, T) / lt[r];
        std::snprintf(buf, sizeof buf,
                      "%s Mix, T_gr = %.0f K (mix / gas coefficient %.2e): W(T) = %.6e <= "
                      "ratio %.6e <= W(T)(1 + 1e-3)",
                      name, T_gr, lm[r] / lt[r], W, r_pm);
        ok = ok && r_pm >= W * (1. - 1e-14) && r_pm <= W * (1. + 1e-3);
      }
      check(ok, buf);
    }
  }
}

template <class Model, class Table>
void check_invalid(const char* name, const Table& tbl) {
  using Sp = typename Model::Sp;
  auto cell = std::make_unique<ChemCell<Model>>();
  cell->state.nH = 1.0e4;
  cell->state.T_K = 300.0;
  cell->state.mu = 1.22;
  cell->state.y[Sp::H] = 0.999;
  cell->state.y[Sp::He] = 0.08;
  cell->state.y[Sp::e] = 1.e-4;
  cell->state.y[Sp::Hp] = 1.e-4;
  ChemParams p;
  p.T_rad = 2.725;
  p.photo_reverse_levels = static_cast<PhotoReverseLevels>(5);
  bool threw = false;
  try {
    chem_full_step<Model>(*cell, 1.0e3, p, ChemShielding{}, tbl);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  check(threw, std::string(name) + ": chem_full_step rejects a cast photo_reverse_levels");
}

}  // namespace

int main(int argc, char** argv) {
  const std::string prim_table = (argc > 1) ? argv[1] : PRIM_CHEM_TABLE;
  const std::string metal_table = (argc > 2) ? argv[2] : METAL_CHEM_TABLE;
  try {
    std::printf("[a] table\n");
    check_table();
    std::printf("[b] weight\n");
    check_weight();
    std::printf("[c] weigh_recombination_reverse\n");
    check_weigh();
    std::printf("[d] kernel\n");
    {
      const auto t = std::make_unique<ZeroMetalTable>(make_zero_metal_table(prim_table));
      check_kernel<Nakauchi2019>("Nakauchi2019", *t);
      std::printf("[e] invalid value\n");
      check_invalid<Nakauchi2019>("Nakauchi2019", *t);
    }
    {
      const auto t = std::make_unique<zero_metal_minimal::MinimalTable>(
          make_minimal_table(prim_table));
      check_kernel<Nakauchi2019_Minimal>("Nakauchi2019_Minimal", *t);
    }
    {
      const auto t = std::make_unique<MetalGrainTable>(make_metal_grain_table(metal_table));
      check_kernel<Nakauchi2021>("Nakauchi2021", *t);
      const auto tm = std::make_unique<metal_grain_minimal::MinimalTable>(
          make_metal_minimal_table(*t));
      check_kernel<Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *tm);
    }
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
