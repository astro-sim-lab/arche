// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// metal_fit_ranges.cc — CTest gate for the metal rows held at an end of the temperature
// range of their fit, and for rows 616 and 643 (compute_metal_rates,
// models/metal_grain/reaction_metal.h; docs/physics/04_metal_network.md, 4.2.3-4.2.4).
//
//   [a] fits — each forward coefficient equals alpha (T/300)^beta exp(-gamma/T) with the
//       coefficients of the source written out here, at T clamped to the range where the
//       row is held, from 2.7 to 41000 K (relative 1e-13).
//   [b] limits — H2 + CH4+ stays below the Langevin rate 2 pi e (alpha_pol / mu)^1/2, and
//       rows 130, 160, 178 and 191 below 1e-9 cm^3 s^-1, at every temperature.
//   [c] continuity — no jump at an end of a held range.
//   [d] reverses — finite and not negative at every temperature.
//   [e] H2 + CH -> CH3 + photon — within 16 % of the radiative association rates of
//       Brownsword et al. (1997, ApJ 485, 195) calibrated with their measured
//       collisional association; HCO + O2 -> CO2 + OH has no rate.
//   [f] compact model — Nakauchi2021_Minimal has the coefficients of the full model in
//       the slots of the reactions it keeps.
//
// Needs data/metal_grain.h5; runs from the project root.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "half_jeans_column.h"
#include "solve/chemistry.h"
#include "models/metal_grain/reactions.h"  // metal_grain::net::kMetalMinimalKeep

namespace {

using arche::ChemParams;
using arche::Nakauchi2021;
using arche::Nakauchi2021_Minimal;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

constexpr int kNM = Nakauchi2021::N_react;
constexpr double kMu = 1.22;
constexpr double kInf = std::numeric_limits<double>::infinity();
using KF = std::array<double, 2 * kNM>;

ChemParams base_params() {
  ChemParams p{};
  p.T_rad = 2.725;
  p.T_gr_K = 20.0;
  p.Z_metal = 1.0e-4;
  p.H = 0.5;
  p.H2 = 0.9;
  p.He = 8.33e-2;
  return p;
}

// One fit: the row is held below lo and above hi (0 and infinity: extrapolated).
struct Fit {
  int row;
  double alpha, beta, gamma;
  double lo = 0.0, hi = kInf;
  double operator()(double T) const {
    const double t = std::min(std::max(T, lo), hi);
    return alpha * std::pow(t / 300.0, beta) * std::exp(-gamma / t);
  }
};

const std::vector<Fit>& fits() {
  static const std::vector<Fit> v = {
      // RATE12
      {130, 8.54e-14, 3.25, 1200.0, 0.0, 2500.0},
      {160, 1.34e-15, 5.05, 1636.0, 0.0, 2500.0},
      {178, 4.64e-12, 0.7, -25.6, 200.0},
      {187, 4.69e-19, 1.52, -50.5, 10.0},
      {191, 5.56e-11, 0.41, -26.9, 10.0},
      {263, 1.36e-9, -0.14, -3.4, 10.0, 400.0},
      {346, 5.66e-10, 0.36, -8.6, 10.0},
      {367, 4.89e-11, -0.14, -36.1, 15.0},
      {507, 2.36e-12, -0.29, -17.6, 10.0},
      // Brownsword et al. (1997), fit of check_brownsword
      {643, 1.13e-17, -1.372, 16.16, 10.0},
  };
  return v;
}
// Row 195 has two fits.
double fit_195(double T) {
  return T < 2000.0 ? Fit{195, 6.02e-11, 0.10, -4.50, 10.0}(T)
                    : Fit{195, 1.02e-10, 0.0, 914.0}(T);
}

std::vector<double> temperatures() {
  std::vector<double> t;
  for (int i = 0; i <= 200; ++i) t.push_back(2.7 * std::pow(41000.0 / 2.7, i / 200.0));
  for (double T : {10.0, 15.0, 200.0, 300.0, 400.0, 2000.0, 2500.0}) {
    t.push_back(T);
    t.push_back(std::nextafter(T, 0.0));
    t.push_back(std::nextafter(T, 1.0e9));
  }
  return t;
}

void rates(const arche::MetalGrainTable& mt, double nH, double T, KF& k) {
  arche::compute_base_rates<Nakauchi2021>(nH, T, kMu, base_params(), mt, k,
                                          half_jeans_column(nH, T, kMu));
}

void check_fits(const arche::MetalGrainTable& mt) {
  auto k = std::make_unique<KF>();
  double worst = 0.0;
  int worst_row = 0;
  long bad_rev = 0;
  auto cmp = [&](int row, double T, double want) {
    const double got = (*k)[row - 1];
    // Below the smallest normal double a coefficient has fewer digits (or is 0).
    if (want < std::numeric_limits<double>::min() && got < std::numeric_limits<double>::min())
      return;
    const double e = std::abs(got / want - 1.0);
    if (!(e <= worst)) worst = e, worst_row = row;
    if (!(e <= 1.0e-13)) std::printf("      row %d T %.6g: %.17g, fit %.17g\n", row, T, got, want);
  };
  for (double T : temperatures()) {
    rates(mt, 1.0e4, T, *k);
    for (const Fit& f : fits()) cmp(f.row, T, f(T));
    cmp(195, T, fit_195(T));
    auto rev = [&](int row) {
      const double r = (*k)[row - 1 + kNM];
      if (!(std::isfinite(r) && r >= 0.0)) ++bad_rev;
    };
    for (const Fit& f : fits()) rev(f.row);
    rev(195);
  }
  char buf[200];
  std::snprintf(buf, sizeof buf, "%zu rows equal their fits, largest relative difference %.2e (row %d)",
                fits().size() + 1, worst, worst_row);
  check(worst <= 1.0e-13, buf);
  check(bad_rev == 0, "reverses finite and >= 0 (" + std::to_string(bad_rev) + " bad)");
}

// Langevin rate 2 pi e (alpha_pol / mu)^1/2 [cm^3 s^-1]; alpha_pol [1e-24 cm^3],
// masses in atomic mass units.
double langevin(double alpha_pol, double m1, double m2) {
  constexpr double e_esu = 4.80320471e-10, amu = 1.66053907e-24, pi = 3.14159265358979324;
  const double mu = m1 * m2 / (m1 + m2) * amu;
  return 2.0 * pi * e_esu * std::sqrt(alpha_pol * 1.0e-24 / mu);
}

void check_limits(const arche::MetalGrainTable& mt) {
  struct Limit { const char* name; int row; double k; };
  const Limit lim[] = {
      // polarizability of H2 0.804e-24 cm^3
      {"H2 + CH4+", 367, langevin(0.804, 2 * 1.008, 12.011 + 4 * 1.008)},
      {"O + H2O2", 130, 1.0e-9},
      {"CH3 + H2CO", 160, 1.0e-9},
      {"O2 + HCO", 178, 1.0e-9},
      {"C + O2", 191, 1.0e-9},
  };
  auto k = std::make_unique<KF>();
  for (const Limit& l : lim) {
    double top = 0.0;
    for (double T : temperatures()) {
      rates(mt, 1.0e4, T, *k);
      top = std::max(top, (*k)[l.row - 1]);
    }
    char buf[120];
    std::snprintf(buf, sizeof buf, "%s (%d): at most %.2e cm^3 s^-1 <= %.2e", l.name, l.row, top, l.k);
    check(top <= l.k, buf);
  }
}

void check_continuity(const arche::MetalGrainTable& mt) {
  struct Join { int row; double T; };
  std::vector<Join> joins = {{195, 10.0}};
  for (const Fit& f : fits()) {
    if (f.lo > 0.0) joins.push_back({f.row, f.lo});
    if (std::isfinite(f.hi)) joins.push_back({f.row, f.hi});
  }
  auto a = std::make_unique<KF>();
  auto b = std::make_unique<KF>();
  long bad = 0;
  for (const Join& j : joins) {
    rates(mt, 1.0e4, j.T * (1.0 - 1.0e-9), *a);
    rates(mt, 1.0e4, j.T * (1.0 + 1.0e-9), *b);
    if (!(std::abs((*b)[j.row - 1] / (*a)[j.row - 1] - 1.0) <= 1.0e-7)) {
      ++bad;
      std::printf("      row %d jumps at %.6g K\n", j.row, j.T);
    }
  }
  check(bad == 0, "no jump at " + std::to_string(joins.size()) + " ends");
}

void check_brownsword(const arche::MetalGrainTable& mt) {
  // 10-80 K: the values recommended in their section 4.  160 and 300 K: Table 4
  // (tunneling, Troe C6*) times measured over calculated in Table 3.
  struct Point { double T, k; };
  const Point pts[] = {{10.0, 2.5e-16}, {20.0, 1.8e-16}, {40.0, 1.3e-16}, {80.0, 6.0e-17},
                       {160.0, 1.7e-17 * 1.4e-29 / 1.0e-29}, {300.0, 8.6e-18 * 5.1e-30 / 4.2e-30}};
  auto k = std::make_unique<KF>();
  double worst = 0.0;
  for (const Point& p : pts) {
    rates(mt, 1.0e4, p.T, *k);
    worst = std::max(worst, std::abs((*k)[643 - 1] / p.k - 1.0));
  }
  char buf[120];
  std::snprintf(buf, sizeof buf, "row 643 within %.3f of the calibrated rates, 10-300 K (<= 0.16)", worst);
  check(worst <= 0.16, buf);
  long nonzero = 0;
  for (double T : temperatures()) {
    rates(mt, 1.0e4, T, *k);
    if ((*k)[616 - 1] != 0.0 || (*k)[616 - 1 + kNM] != 0.0) ++nonzero;
  }
  check(nonzero == 0, "row 616 has no rate in either direction");
}

void check_minimal(const arche::MetalGrainTable& mt) {
  constexpr int Nc = Nakauchi2021_Minimal::N_react;
  const auto mn = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(mt));
  auto kf = std::make_unique<KF>();
  auto kc = std::make_unique<std::array<double, 2 * Nc>>();
  auto bits = [](double x, double y) { return std::memcmp(&x, &y, sizeof x) == 0; };
  long diff = 0, touched = 0;
  for (double nH : {1.0e2, 1.0e8, 1.0e14})
    for (double T : {3.0, 9.0, 17.0, 100.0, 300.0, 1000.0, 5.0e3, 5.0e4}) {
      rates(mt, nH, T, *kf);
      arche::compute_base_rates<Nakauchi2021_Minimal>(nH, T, kMu, base_params(), *mn, *kc,
                                                      half_jeans_column(nH, T, kMu));
      int s = 0;
      for (int row : arche::metal_grain::net::kMetalMinimalKeep) {
        touched += std::any_of(fits().begin(), fits().end(), [row](const Fit& f) { return f.row == row; });
        // Row 23, 2H + grain -> H2: the compact model carries it because it has no
        // grain-surface chemistry; the full model holds this forward slot at 0.
        if (row != 23 && !bits((*kc)[s], (*kf)[row - 1])) ++diff;
        if (!bits((*kc)[s + Nc], (*kf)[row - 1 + kNM])) ++diff;
        ++s;
      }
    }
  check(touched > 0 && diff == 0,
        "Nakauchi2021_Minimal has the coefficients of the full model (" + std::to_string(diff) + " differing)");
}

}  // namespace

int main() {
  try {
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table("data/metal_grain.h5"));
    std::printf("[a][d] fits and reverses\n");
    check_fits(*mt);
    std::printf("[b] collision limits\n");
    check_limits(*mt);
    std::printf("[c] continuity\n");
    check_continuity(*mt);
    std::printf("[e] rows 643 and 616\n");
    check_brownsword(*mt);
    std::printf("[f] compact model\n");
    check_minimal(*mt);
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
