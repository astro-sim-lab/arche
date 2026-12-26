// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// fesc_bound.cc — CTest gate for the line escape fractions of cooling/cooling.h:
// fesc_H2 and fesc_HD are escape probabilities in (0, 1], fesc_HD evaluates the
// fit its comment states, and at 10 K it matches the single-line escape fraction
// of the HD J = 1 -> 0 line.
//
// fesc_H2: alpha(T) is a polynomial in T that turns negative above about
// 1.54e4 K, where (1 + x)^(-alpha) exceeds 1; the code bounds it by 1.
// fesc_HD: alpha and log10 N_c are quintics in x = log10(T / K) with x held in
// [1, 4] (10-1e4 K); alpha is positive there, so the fit stays in (0, 1].
//
//   [a] T = 10 ... 3e4 K (301 values, log-spaced) x column density
//       Nc = 0, 1e10 ... 1e30 cm^-2: 0 < fesc <= 1 and finite, for both gases.
//       The H2 fit's critical column 10^beta rises from 1e49 cm^-2 at
//       1.54e4 K (alpha < 0 above it), so within Nc <= 1e30 cm^-2 the
//       unbounded value is 1 to rounding.  A second grid (T = 1.5e4-3e4 K,
//       Nc = 1e40-1e80 cm^-2) reaches the range: where the H2 form before the
//       bound exceeds 1 or is not finite, fesc_H2 is 1; such points must exist
//       or the test does not discriminate.
//   [a2] fesc_H2(Nc = 1e60 cm^-2, T = 1.6e4 K) <= 1 (the unbounded fit gives
//       about 10).
//   [e] fesc_HD equals a transcription of its fit made here (same Horner
//       order) at every point of the [a] grid to 1e-13 relative (the two
//       evaluate the same expression; the tolerance only absorbs a different
//       contraction or inlining of the arithmetic by the compiler, while a
//       wrong coefficient or sign changes the value far above 1e-13: a change
//       in the last printed digit of a coefficient gives >~ 1e-8).
//   [f] alpha of the fesc_HD fit is positive on x = 1 ... 4 (3001 values,
//       10-1e4 K), and fesc_HD is held at the edges of the fit range:
//       fesc_HD(Nc, 5 K) == fesc_HD(Nc, 10 K) and
//       fesc_HD(Nc, 3e4 K) == fesc_HD(Nc, 1e4 K) for every Nc of [a].
//   [b] hd_cooling at the failing state of an adiabatic primordial run (nH =
//       5.2e22 cm^-3, T = 15076 K, y_HD = 4.4e-6, Nc_HD = 1e30 cm^-2, tau =
//       4.6e13): the rate is finite (it is 0: exp(-tau) = 0).
//   [c] h2_cooling at nH = 5.2e22 cm^-3, T = 2e4 K, Nc_H2 = 1e30 cm^-2, tau = 100:
//       finite and >= 0.
//   [h] h2_cooling below the lower edges of its fits, at nH = 1e3 cm^-3 and
//       T = 1e-3 ... 10 K: finite, >= 0 and non-decreasing in T; 0 at 0.5 K, where
//       the Boltzmann factor of every coefficient underflows; > 0 at 2.725 K.
//   [d] at T = 100 K and 1000 K, Nc = 1e18 cm^-2, both fractions are strictly
//       between 0 and 1: the bound by 1 does not bind there.
//   [g] physical anchor, independent of the fit coefficients.  At T = 10 K
//       only the J = 1 -> 0 line of HD radiates (J = 1 holds 8e-6 of the
//       molecules in LTE, J = 2 1e-16), so the escape fraction of an
//       LTE slab is that of this line, (1 - e^-tau) / tau with tau = kappa Nc,
//         kappa = (A lambda^3 / 8 pi) (g_u x_l / g_l - x_u) / dv_D,
//       dv_D = (2 k_B T / m_HD)^(1/2).  Line data from the ExoMol HD line list
//       ADJSAAM (Amaral et al. 2019): A = 5.4424e-8 s^-1, upper level at
//       89.232132 cm^-1 (nu = 2.6751e12 Hz, lambda = 112.07 um, E/k_B =
//       128.39 K), g_u / g_l = 3, m_HD = 3.02192681 u.  At 10 K x_u = 8.0e-6,
//       x_l = 1 - x_u and dv_D = 2.346e4 cm s^-1, so kappa = 3.898e-19 cm^2
//       (per HD molecule in the column).  fesc_HD must
//       agree with this value within 0.1 dex (measured 0.037 dex) at
//       Nc = 1e18, 1e19 and 1e20 cm^-2 (tau = 0.39, 3.9 and 39).  This is a
//       gross-error and tau-convention anchor at 10 K, where only J = 1 -> 0
//       emits: a tau scaled by 1/sqrt(pi), 2, 0.5 or sqrt(2) fails it.  It
//       does not test the line weighting and does not distinguish the
//       previous fit, which [e] pins through the coefficients.
//
// Header-only and data-free.  Exit 0 when every check passes, 1 otherwise.

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "cooling/cooling.h"

namespace {

int g_fail = 0;

void check(bool ok, const char* what) {
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what);
  }
}

double poly5(double x, const double (&a)[6]) {
  return a[0] + x * (a[1] + x * (a[2] + x * (a[3] + x * (a[4] + x * a[5]))));
}

// The H2 fit before the bound, transcribed here (not calling cooling.h): the escape
// fraction (1 + x)^(-alpha) with alpha(T) a quintic in T that turns negative at high T.
double old_fesc_h2(double Nc, double T) {
  static const double a1[6] = {0.978382, 3.99572e-4, -1.73108e-6, 1.15363e-9, 8.24607e-13,
                               -7.65975e-16};
  static const double a2[6] = {0.827472, 1.07697e-4, -8.25123e-8, 1.92812e-12, 5.7192e-15,
                               -7.869e-19};
  static const double a3[6] = {1.11569, -3.29302e-4, 1.01846e-7, -1.46666e-11, 1.00764e-15,
                               -2.68873e-20};
  static const double b[6] = {24.0561, 1.10043e-3, -2.87224e-7, 6.11525e-11, -6.55034e-15,
                              2.54997e-19};
  const double alpha = poly5(T, T < 9.9607e2 ? a1 : (T < 4.0017e3 ? a2 : a3));
  return std::pow(10.0, -alpha * std::log10(1.0 + Nc / std::pow(10.0, poly5(T, b))));
}

// HD J = 1 -> 0 line data (ExoMol ADJSAAM, Amaral et al. 2019) for check [g].
constexpr double kHdA10 = 5.4424e-8;               // Einstein A [s^-1]
constexpr double kHdE1 = 89.232132;                // upper-level energy / (h c) [cm^-1]
constexpr double kHdMass = 3.02192681;             // HD mass [u]
constexpr double kAtomicMass = 1.66053906892e-24;  // u [g] (CODATA 2022)
constexpr double kLight = 2.99792458e10;           // c [cm s^-1] (exact)

// Single-line LTE-slab escape fraction of HD J = 1 -> 0 at T [K] and column
// Nc [cm^-2]; kappa_out [cm^2] receives the optical depth per unit column,
// tau = kappa_out Nc.
double hd_line10_fesc(double Nc, double T, double& kappa_out) {
  const double lambda = 1.0 / kHdE1;  // [cm]
  const double boltz = 3.0 * std::exp(-arche::phys::h_P * kLight * kHdE1 /
                                      (arche::phys::k_B * T));  // x_u / x_l
  const double x_l = 1.0 / (1.0 + boltz), x_u = boltz / (1.0 + boltz);
  const double dv = std::sqrt(2.0 * arche::phys::k_B * T / (kHdMass * kAtomicMass));
  kappa_out = kHdA10 * lambda * lambda * lambda / (8.0 * arche::phys::pi) *
              (3.0 * x_l - x_u) / dv;
  const double tau = kappa_out * Nc;
  return -std::expm1(-tau) / tau;
}

// The HD fit, transcribed here (not calling cooling.h): alpha and log10(N_c / cm^-2)
// quintics in x = log10(T / K), x held in [1, 4].
const double kHdAlpha[6] = {-7.941082e-01, 4.802674e+00, -4.572247e+00,
                            2.009351e+00,  -4.215040e-01, 3.352144e-02};
const double kHdLgNc[6] = {2.338395e+01,  -1.391849e+01, 1.460409e+01,
                           -7.052348e+00, 1.681014e+00,  -1.523898e-01};

double hd_x(double T) { return std::min(4.0, std::max(1.0, std::log10(T))); }

double fit_fesc_hd(double Nc, double T) {
  const double x = hd_x(T);
  return std::min(1.0, std::pow(1.0 + Nc / std::pow(10.0, poly5(x, kHdLgNc)),
                                -poly5(x, kHdAlpha)));
}

}  // namespace

int main() {
  long n = 0, bad_h2 = 0, bad_hd = 0, diff_hd = 0, edge_hd = 0;
  double max_rel_hd = 0.0;
  for (int it = 0; it <= 300; ++it) {
    const double T = 10.0 * std::pow(3.0e3, it / 300.0);  // [K]
    for (int ic = -1; ic <= 20; ++ic) {
      const double Nc = ic < 0 ? 0.0 : std::pow(10.0, 10.0 + ic);  // [cm^-2]
      const double a = arche::fesc_H2(Nc, T), b = arche::fesc_HD(Nc, T);
      ++n;
      bad_h2 += !(std::isfinite(a) && a > 0.0 && a <= 1.0);
      bad_hd += !(std::isfinite(b) && b > 0.0 && b <= 1.0);
      const double fb = fit_fesc_hd(Nc, T);
      const double rel = std::abs(b - fb) / std::abs(fb);
      max_rel_hd = std::max(max_rel_hd, rel);
      diff_hd += !(rel <= 1.0e-13);
    }
  }
  // H2: the form before the bound exceeds 1 only at columns far above the grid above
  // (10^beta = 1e49 cm^-2 at 1.54e4 K), so a second grid reaches it.
  long over_h2 = 0;
  for (int it = 0; it <= 60; ++it) {
    const double T = 1.5e4 * std::pow(2.0, it / 60.0);  // [K]
    for (double Nc : {1.0e40, 1.0e50, 1.0e60, 1.0e80}) {
      const double oa = old_fesc_h2(Nc, T), a = arche::fesc_H2(Nc, T);
      if (!std::isfinite(oa) || oa > 1.0) {
        ++over_h2;
        bad_h2 += (a != 1.0);
      }
    }
  }
  // HD: alpha of the fit on its range, and the values held at its edges.
  double alpha_min = 1.0e300, alpha_max = -1.0e300;
  for (int ix = 0; ix <= 3000; ++ix) {
    const double alpha = poly5(1.0 + ix / 1000.0, kHdAlpha);
    alpha_min = std::min(alpha_min, alpha);
    alpha_max = std::max(alpha_max, alpha);
  }
  for (int ic = -1; ic <= 20; ++ic) {
    const double Nc = ic < 0 ? 0.0 : std::pow(10.0, 10.0 + ic);  // [cm^-2]
    edge_hd += (arche::fesc_HD(Nc, 5.0) != arche::fesc_HD(Nc, 10.0));
    edge_hd += (arche::fesc_HD(Nc, 3.0e4) != arche::fesc_HD(Nc, 1.0e4));
  }
  // HD at 10 K: the single J = 1 -> 0 line.
  double kappa10 = 0.0, max_dlog_line = 0.0;
  for (double Nc : {1.0e18, 1.0e19, 1.0e20}) {  // [cm^-2]
    const double f_line = hd_line10_fesc(Nc, 10.0, kappa10);
    max_dlog_line =
        std::max(max_dlog_line, std::abs(std::log10(arche::fesc_HD(Nc, 10.0) / f_line)));
  }
  std::printf("points %ld; H2 outside (0, 1]: %ld, HD outside (0, 1]: %ld; "
              "H2 points where the form before the bound exceeds 1 or is not finite: %ld "
              "(second grid); fesc_HD vs transcription: %ld points above 1e-13 (max relative "
              "difference %.3e); HD alpha on 10-1e4 K: %.4f to %.4f; HD edge mismatches: %ld; "
              "HD J = 1-0 line at 10 K: kappa %.4e cm^2, max |dlog10 fesc_HD / line| %.4f dex "
              "(Nc = 1e18-1e20 cm^-2)\n",
              n, bad_h2, bad_hd, over_h2, diff_hd, max_rel_hd, alpha_min, alpha_max,
              edge_hd, kappa10, max_dlog_line);
  check(bad_h2 == 0, "[a] fesc_H2 in (0, 1]");
  check(bad_hd == 0, "[a] fesc_HD in (0, 1]");
  check(over_h2 > 0, "[a] the form before the bound exceeds 1 at some H2 points");
  check(arche::fesc_H2(1.0e60, 1.6e4) <= 1.0, "[a2] fesc_H2 <= 1 where the fit alone gives > 1");
  check(diff_hd == 0, "[e] fesc_HD equals the transcription of its fit (1e-13 relative)");
  check(alpha_min > 0.0, "[f] alpha of the fesc_HD fit > 0 on 10-1e4 K");
  check(edge_hd == 0, "[f] fesc_HD held at 10 K and 1e4 K outside the fit range");

  const double hd = arche::hd_cooling(5.2e22, 15076.0, 1.0e-24 * 5.2e22 * 1.4 /*rho*/,
                                      4.4e-6, 1.0e30, 4.6e13);
  check(std::isfinite(hd), "[b] hd_cooling finite at the failing state");

  // nH, T, rho, y_H, y_H2, y_e, y_H+, y_He, Nc_H2, tau
  const double h2 = arche::h2_cooling(5.2e22, 2.0e4, 1.0e-24 * 5.2e22 * 1.4, 0.5, 0.25,
                                      1.0e-3, 1.0e-3, 0.08, 1.0e30, 100.0);
  check(std::isfinite(h2) && h2 >= 0.0, "[c] h2_cooling finite and >= 0 above 1.54e4 K");

  // [h] Below the lower edges of the H2 fits (10 K, 100 K) the coefficients carry the
  // Boltzmann factor of h2_below_edge, which underflows to 0 below 0.64-0.68 K.  The
  // rate stays finite and >= 0 down to 1e-3 K (it was 0/0 = NaN at T <= 0.70 K for this
  // state), is 0 where every coefficient underflows, and falls with T below 10 K.
  {
    // nH = 1e3 cm^-3, y_H = 0.999, y_H2 = 1e-6, y_e = y_H+ = 1e-4, y_He = 0.0833
    const double nH = 1.0e3, rho = nH * 1.3332 * 1.67262192e-24;
    auto h2_at = [&](double T) {
      return arche::h2_cooling(nH, T, rho, 0.999, 1.0e-6, 1.0e-4, 1.0e-4, 0.0833, 0.0,
                               0.0);
    };
    int bad = 0;
    double prev = 0.0;
    for (double T : {1.0e-3, 0.1, 0.5, 0.65, 0.70, 0.74, 0.8, 1.0, 2.725, 5.0, 10.0}) {
      const double v = h2_at(T);
      if (!(std::isfinite(v) && v >= 0.0 && v >= prev)) ++bad;
      prev = v;
    }
    check(bad == 0, "[h] h2_cooling finite, >= 0 and non-decreasing in T on 1e-3-10 K");
    check(h2_at(0.5) == 0.0, "[h] h2_cooling = 0 where every coefficient underflows");
    check(h2_at(2.725) > 0.0, "[h] h2_cooling > 0 at the z = 0 CMB temperature");
  }

  for (double T : {100.0, 1000.0}) {
    const double a = arche::fesc_H2(1.0e18, T), b = arche::fesc_HD(1.0e18, T);
    check(a > 0.0 && a < 1.0 && b > 0.0 && b < 1.0, "[d] fesc strictly inside (0, 1)");
  }
  check(max_dlog_line <= 0.1,
        "[g] fesc_HD at 10 K within 0.1 dex of the single-line J = 1-0 value");
  std::printf("fesc_bound: %s (%d failure%s)\n", g_fail == 0 ? "PASS" : "FAIL", g_fail,
              g_fail == 1 ? "" : "s");
  return g_fail == 0 ? 0 : 1;
}
