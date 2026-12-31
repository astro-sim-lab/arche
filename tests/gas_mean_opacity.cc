// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// gas_mean_opacity.cc — test of the Planck and Rosseland means at the cell's abundances
// (cooling/gas_opacity.h) and of ContEmission::abundances_tau, the default of the models
// without grains (core/state.h).
//
//   [a] per process, the Planck mean against the thin emission fits of Matsukoba et al.
//       (2019, MNRAS 484, 2605, Table A2) through Kirchhoff's law, 4 sigma T^4 kappa_P =
//       4 pi f(T) n(A) n(B) / rho, with the Saha factors of their eq. A9 for the
//       bound-free terms (z_H = z_e = 2, z_H+ = z_H- = 1, chi = 13.6 and 0.755 eV):
//       H- bf within 4 % and H ff within 2 % at 1000-20000 K, H bf within 4 % at 2000-20000 K,
//       H2-H2 CIA within 5 % at 1000-2000 K and H2-He within 30 % (HITRAN against
//       M19's CIE fits, which the emission does not use); H- ff 1.55-1.70 times the fit at
//       1500-20000 K (the fit applies the stimulated emission twice, pi^2/6 = 1.645).
//   [b] the means at LTE abundances (H, H+, e, H-, H2, He; Saha with M19's z and chi,
//       z_H2 a level sum, below) against M19 Tables A3 and A4 at log T = 2.7-4.2 and
//       log rho = -16, -12, -8, -6: kappa_P within 0.1 dex; kappa_R within 0.1 dex at
//       log T >= 3.5 and within 0.7 dex below (CIA windows, see gas_opacity.h).
//   [c] kappa_P at ARCHE's own LTE abundances (equichem of
//       Nakauchi2019, X = 0.75) against the LTE table detail::eval_opacity at its nodes,
//       1000-4500 K, log R = -5 ... 4 (0.5 steps): printed; within 15 % at 3500-4500 K for log R
//       = -3 ... 1 (H- regime) and at 1000-1500 K for log R >= -4.5 (CIA regime), and at
//       >= 85 % of all points. Outside: the H2 dissociation band (ratio 0.33-1.94, where
//       kappa_P changes by up to 30 times its relative T change), the onset of the H
//       bound-free term at 4000-4500 K and log R <= -3.5 (up to 1.77; the Lyman
//       continuum, next item), and 3250-3750 K at log R >= 2.5 (up to 1.24).
//       At 1000-7000 K the table is Lenzuni, Chernoff & Salpeter (1991, ApJS 76, 759;
//       LCS91) Table 11A (X = 0.72). Its values fit a Planck mean without the Lyman
//       continuum but with the bound-free terms of H from n >= 2. At 4000-7000 K and
//       X = 0.72 it is compared with kappa_P without the ground-level H bound-free term
//       plus the n = 2-5 terms (Kramers cross section, LTE level populations; test code
//       only): within 12 % at the 195 nodes of log R <= 2 (survey: 0.90-1.09) and within
//       25 % at the 52 nodes of log R >= 2.5 (0.96-1.24; the n >= 2 terms are < 1 %
//       there, the cause is not identified). Against kappa_P itself (ground level only)
//       the smallest ratio must be < 0.5 (survey: 0.19).
//   [d] limits: electrons alone give kappa_P = 0 and kappa_R = n_e sigma_T / rho
//       (1e-12); kappa_P is linear in each absorber; kappa_R <= kappa_P + kappa_sca.
//   [f] continuity: kappa_P and kappa_R change by <= 5e-3 dex per 1e-4 dex in T at
//       300-5e4 K (three states); kappa_P,em = kappa_P at LTE abundances (5e-3);
//       prim_photon_tau (models/rate_kernel.h): thin limit kappa_P,em x column, the
//       LTE limit 1 - e^-tau_P, the cap where S > B.
//   [e] wiring: ChemParams{}.cont_emission is model_default; chem_full_step of
//       Nakauchi2019 with the default and with abundances_tau bit-identical; tau_cnt =
//       k_gas x column for both choices, which give different k_gas; on the thin side
//       tau_cnt = 0 and k_gas = sqrt(kP kR) of the end state; lines_at's tau and
//       H2 attenuation, and the rate kernel's row-7 reverse against prim_photon_tau;
//       Nakauchi2021 with
//       the default bit-identical to lte_table; abundances_tau on Nakauchi2021 throws.
//   [g] tables (gas_planck_means, gas_rosseland_bound): kappa_P, kappa_P,em within 2e-3
//       of the functions evaluated directly (1-1e8 K, four compositions, n_H 1e2-1e17);
//       kappa_A >= kappa_R (four compositions; single absorbers; H- with any other
//       absorber at 1e-14-1e2 of it, 10-1000 K); each Rosseland function of the table
//       at least 1/1.25 of its direct value (the 64-node H- bf term at T >= 200 K);
//       kappa_P within 0.02 dex of the 64-node Planck sums at T >= 1000 K; outside the
//       table (64-node sums) within 0.02 dex of it at 1e8 K and at 1 K (the H- bf
//       Planck terms excepted at 1 K); hm_bf_planck within 1e-6 of an independent
//       integral.
//   [h] lines_at's depth across the thin band: 0 below, sqrt(kP kR) column above,
//       continuous in between.
// Reads data/primordial.h5 and data/metal_grain.h5 (WORKING_DIRECTORY = source dir).
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>

#include "half_jeans_column.h"
#include "cooling/gas_opacity.h"
#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "models/rate_kernel.h"
#include "solve/chemistry.h"

namespace {

int g_fail = 0;
void check(bool ok, const char* what, double v) {
  std::printf("%s %s (%.6e)\n", ok ? "ok  " : "FAIL", what, v);
  if (!ok) ++g_fail;
}

constexpr double kB = arche::phys::k_B, hP = arche::phys::h_P, me = arche::phys::m_e,
                 mp = arche::phys::m_p, eV = arche::phys::eV_to_erg,
                 sigB = arche::phys::sigma_B, pi = arche::phys::pi;
constexpr double mH = mp + me;

double m19_f(const std::array<double, 5>& a, double T) {
  const double x = std::log10(T);
  return std::pow(10.0, a[0] + x * (a[1] + x * (a[2] + x * (a[3] + x * a[4]))));
}
// [n(H-) / (n(H) n(e))]* and [n(H) / (n(H+) n(e))]* of M19 eq. A9 [cm^3].
double saha_Hm(double T) {
  return 0.25 * std::pow(hP * hP / (2.0 * pi * me * kB * T), 1.5) *
         std::pow((mH + me) / mH, 1.5) * std::exp(0.755 * eV / (kB * T));
}
double ln_saha_H(double T) {
  return 1.5 * std::log(hP * hP / (2.0 * pi * me * kB * T)) + 1.5 * std::log(mH / mp) +
         13.6 * eV / (kB * T);
}

void check_processes() {
  std::printf("[a] Planck mean per process against M19 Table A2 (Kirchhoff)\n");
  const std::array<double, 5> a_Hfb = {-22.410, -0.51833, 2.3058e-3, 0, 0},
                              a_Hmfb = {-31.211, 1.1678, -3.0473e-2, 0, 0},
                              a_Hmff = {-38.564, 3.4681, -0.17880, 0, 0},
                              a_Hff = {-28.030, 0.54235, -5.3291e-3, 0, 0},
                              a_HH = {75.232, -1.4487e2, 65.126, -12.304, 0.84166},
                              a_HHe = {87.458, -1.6412e2, 75.157, -14.482, 1.0120};
  const double rho = 1.0, n = 1.0;
  double w_hmbf = 0, w_hff = 0, w_hbf = 0, lo_ff = 1e9, hi_ff = 0, w_hh = 0, w_he = 0;
  for (double T : {1000., 1500., 2000., 3000., 5000., 7000., 10000., 15000., 20000.}) {
    const double B = 4.0 * sigB * T * T * T * T;
    auto P = [&](double nH, double nHp, double ne, double nHm, double nH2, double nHe) {
      return arche::gas_mean_opacity(T, rho, nH, nHp, ne, nHm, nH2, nHe).kP;
    };
    const double r_hmbf = P(0, 0, 0, n, 0, 0) / (4 * pi * m19_f(a_Hmfb, T) / saha_Hm(T) / B);
    const double r_hff = P(0, n, n, 0, 0, 0) / (4 * pi * m19_f(a_Hff, T) / B);
    // Without the ground-state H bf term, 4e14 times larger at 7000 K and n(H) = n(e) = 1:
    // the difference of two means would keep only two digits.
    const double r_hmff = arche::gas_planck_means(T, rho, n, 0, n, 0, 0, 0, false).kP /
                          (4 * pi * m19_f(a_Hmff, T) / B);
    std::printf("     T = %6.0f K: H- bf %.4f, H ff %.4f, H- ff %.4f", T, r_hmbf, r_hff,
                r_hmff);
    w_hmbf = std::fmax(w_hmbf, std::fabs(r_hmbf - 1));
    w_hff = std::fmax(w_hff, std::fabs(r_hff - 1));
    // Below 1400 K kP follows the continuation of John's fit.
    if (T >= 1500.) {
      lo_ff = std::fmin(lo_ff, r_hmff);
      hi_ff = std::fmax(hi_ff, r_hmff);
    }
    if (T >= 2000.) {
      // n(H) = 1: the M19 fit over the Saha factor, computed in logs (exp(13.6 eV/kT)).
      const double k19 = 4 * pi * std::exp(std::log(m19_f(a_Hfb, T)) - ln_saha_H(T)) / B;
      const double r = P(n, 0, 0, 0, 0, 0) / k19;
      std::printf(", H bf %.4f", r);
      w_hbf = std::fmax(w_hbf, std::fabs(r - 1));
    }
    if (T <= 2000.) {
      const double rhh = P(0, 0, 0, 0, n, 0) / (4 * pi * m19_f(a_HH, T) / B);
      const double rhe = (P(0, 0, 0, 0, n, n) - P(0, 0, 0, 0, n, 0)) /
                         (4 * pi * m19_f(a_HHe, T) / B);
      std::printf(", H2-H2 %.4f, H2-He %.4f", rhh, rhe);
      w_hh = std::fmax(w_hh, std::fabs(rhh - 1));
      w_he = std::fmax(w_he, std::fabs(rhe - 1));
    }
    std::printf("\n");
  }
  check(w_hmbf <= 0.04, "H- bf within 4 % of M19 (1000-20000 K)", w_hmbf);
  check(w_hff <= 0.02, "H ff within 2 % of M19 (1000-20000 K)", w_hff);
  check(w_hbf <= 0.04, "H bf (ground level) within 4 % of M19 (2000-20000 K)", w_hbf);
  check(lo_ff >= 1.55 && hi_ff <= 1.70, "H- ff 1.55-1.70 x the M19 fit (1500-20000 K; pi^2/6)", hi_ff);
  check(w_hh <= 0.05, "H2-H2 CIA within 5 % of M19 (1000-2000 K)", w_hh);
  check(w_he <= 0.30, "H2-He CIA within 30 % of M19 (1000-2000 K)", w_he);
}

// LTE abundances (number densities) of H, H+, e, H-, H2 and He for mass density rho
// [g cm^-3] with y(He) = 0.0833 per H nucleus, in M19's convention (eq. A9; z_H2 a level
// sum from v = 0, J = 0 with nuclear-spin weights 1 (even J) and 3 (odd J) over 4,
// Dunham constants of H2 X: we 4401.21, wexe 121.34, Be 60.853, ae 3.062, De 0.0471
// cm^-1, D0 = 4.4781 eV).
struct Lte {
  double H, Hp, e, Hm, H2, He;
};
double z_H2(double T) {
  const double we = 4401.21, wexe = 121.34, Be = 60.853, ae = 3.062, De = 0.0471;
  const double hc = hP * arche::phys::c_light, D0 = 4.4781 * eV;
  double z = 0.0, E00 = 0.0, Gprev = -1.0;
  bool first = true;
  for (int v = 0; v < 15; ++v) {
    const double Gv = we * (v + .5) - wexe * (v + .5) * (v + .5);
    if (Gv < Gprev) break;
    Gprev = Gv;
    const double Bv = Be - ae * (v + .5);
    double Eprev = -1e30;
    for (int J = 0; J < 60; ++J) {
      const double jj = J * (J + 1.0);
      const double E = Gv + Bv * jj - De * jj * jj;
      if (first) {
        E00 = E;
        first = false;
      }
      const double Ee = (E - E00) * hc;
      if (Ee > D0 || E < Eprev) break;
      Eprev = E;
      z += (2 * J + 1) * (J % 2 == 0 ? 1.0 : 3.0) * std::exp(-Ee / (kB * T));
    }
  }
  return z / 4.0;
}
Lte lte_m19(double rho, double T) {
  const double yHe = 0.0833;
  const double nHt = rho / (mH * (1.0 + 4.0 * yHe));
  const double lnKH = ln_saha_H(T), KHm = saha_Hm(T);
  const double lnKH2 = std::log(z_H2(T) / 4.0) +
                       1.5 * std::log(hP * hP / (pi * mH * kB * T)) +
                       4.4781 * eV / (kB * T);
  auto split = [&](double ne, double& nH, double& np) {
    const double a = 2.0 * std::exp(lnKH2), b = 1.0 + std::exp(-lnKH) / ne + KHm * ne;
    nH = (a * nHt > 1e-8 * b * b) ? (-b + std::sqrt(b * b + 4 * a * nHt)) / (2 * a) : nHt / b;
    np = nH * std::exp(-lnKH) / ne;
  };
  auto resid = [&](double lne) {
    const double ne = std::exp(lne);
    double nH, np;
    split(ne, nH, np);
    return std::log(np + 1e-300) - std::log(ne + KHm * ne * nH);
  };
  double lo = std::log(nHt) - 400.0, hi = std::log(2.0 * nHt);
  for (int it = 0; it < 200; ++it) {  // bisection (resid decreases with ne)
    const double mid = 0.5 * (lo + hi);
    (resid(mid) > 0 ? lo : hi) = mid;
  }
  const double ne = std::exp(0.5 * (lo + hi));
  Lte r{};
  split(ne, r.H, r.Hp);
  r.e = ne;
  r.Hm = KHm * r.H * ne;
  r.H2 = std::exp(lnKH2) * r.H * r.H;
  r.He = yHe * nHt;
  return r;
}

void check_m19_tables() {
  std::printf("[b] LTE means against M19 Tables A3 (Planck) and A4 (Rosseland)\n");
  struct Row {
    double lgT;
    double P[4], R[4];
  };
  const double lr[4] = {-16, -12, -8, -6};
  const Row rows[] = {
      {2.7, {-13.898, -9.898, -5.898, -3.898}, {-11.122, -9.115, -6.605, -5.222}},
      {3.0, {-13.815, -9.814, -5.814, -3.814}, {-9.951, -8.536, -6.066, -4.364}},
      {3.3, {-15.656, -11.469, -5.667, -3.643}, {-7.454, -7.837, -5.354, -4.417}},
      {3.5, {-9.727, -7.762, -5.793, -4.094}, {-4.495, -5.506, -5.329, -4.325}},
      {3.6, {-6.646, -5.705, -3.755, -2.851}, {-2.538, -4.143, -3.822, -2.984}},
      {3.7, {-3.707, -3.370, -2.177, -1.207}, {-0.856, -2.630, -2.220, -1.273}},
      {3.9, {-3.940, -0.023, 1.033, 1.258}, {-0.526, -0.556, -0.227, 0.745}},
      {4.2, {-5.279, -1.279, 2.705, 4.128}, {-0.526, -0.513, 0.228, 1.911}}};
  double wP = 0, wRhi = 0, wRlo = 0;
  for (const Row& r : rows) {
    const double T = std::pow(10.0, r.lgT);
    std::printf("     log T = %.1f: dlog kP, dlog kR =", r.lgT);
    for (int i = 0; i < 4; ++i) {
      const double rho = std::pow(10.0, lr[i]);
      const Lte n = lte_m19(rho, T);
      const auto k = arche::gas_mean_opacity(T, rho, n.H, n.Hp, n.e, n.Hm, n.H2, n.He);
      const double dP = std::log10(k.kP) - r.P[i], dR = std::log10(k.kR) - r.R[i];
      std::printf(" (%+.3f, %+.3f)", dP, dR);
      wP = std::fmax(wP, std::fabs(dP));
      (r.lgT >= 3.5 ? wRhi : wRlo) = std::fmax(r.lgT >= 3.5 ? wRhi : wRlo, std::fabs(dR));
    }
    std::printf("\n");
  }
  check(wP <= 0.1, "kappa_P within 0.1 dex of Table A3", wP);
  check(wRhi <= 0.1, "kappa_R within 0.1 dex of Table A4 at log T >= 3.5", wRhi);
  check(wRlo <= 0.7, "kappa_R within 0.7 dex of Table A4 at log T < 3.5", wRlo);
}

void check_lte_table(const arche::ReactionTable<arche::Nakauchi2019::N_sp,
                                                arche::Nakauchi2019::N_react>& tbl) {
  using M = arche::Nakauchi2019;
  using Sp = M::Sp;
  std::printf("[c] kappa_P at ARCHE's LTE abundances / LTE table\n");
  const double yHe = 8.33e-2, mf = 1.0 + 4.0 * yHe;
  int n_all = 0, n_ok = 0;
  bool core_ok = true;
  double worst_core = 0.0;
  for (double T = 1000.0; T <= 4500.0; T += 250.0) {
    std::printf("     %4.0f K:", T);
    for (double lR = -5.0; lR <= 4.001; lR += 0.5) {
      const double T6 = T / 1.0e6, rho = std::pow(10.0, lR) * T6 * T6 * T6;
      const double nH = rho / (mf * mp);
      std::array<double, M::N_sp> y{};
      y[Sp::H] = 1.0;
      y[Sp::He] = yHe;
      y[Sp::e] = 1e-10;
      y[Sp::Hp] = 1e-10;
      arche::equichem<M::N_sp, M::N_react>(nH, T, y, tbl);
      const double r = arche::gas_mean_opacity_abund<Sp, M::N_sp>(y, nH, T, mf).kP /
                       arche::detail::eval_opacity(T, rho);
      std::printf(" %.2f", r);
      ++n_all;
      const bool ok = std::fabs(r - 1.0) <= 0.15;
      n_ok += ok;
      const bool core = (T >= 3500.0 && lR >= -3.0 && lR <= 1.0) ||
                        (T <= 1500.0 && lR >= -4.5);
      if (core) {
        core_ok = core_ok && ok;
        worst_core = std::fmax(worst_core, std::fabs(r - 1.0));
      }
    }
    std::printf("\n");
  }
  check(core_ok, "within 15 % at 3500-4500 K (log R -3..1) and 1000-1500 K (>= -4.5)",
        worst_core);
  check(n_ok >= 0.85 * n_all, "within 15 % at >= 85 % of the 1000-4500 K nodes",
        static_cast<double>(n_ok) / n_all);
}

// Planck mean [cm^2 g^-1] of the H bound-free terms from levels n = 2..5, the levels of
// LCS91 (Sect. 2.3, Fig. 8a) (test only; the model has the ground level only).
// Kramers: sigma_n(nu) = sigma_0 n (nu_n / nu)^3 for nu >=
// nu_n = nu_1 / n^2, sigma_0 = 2.815e29 / nu_1^3 cm^2 (Rybicki & Lightman 1979, eq. 10.56, as
// in gas_opacity.h for n = 1; g_bf = 1). LTE populations n_n = n(H) 2 n^2 e^{-(chi_1 -
// chi_n)/kT} / z, z = sum_{m=1..5} 2 m^2 e^{-(chi_1 - chi_m)/kT}, chi_n = chi_1 / n^2.
// With the stimulated-emission factor, B_nu (1 - e^-x) = (2 h nu^3 / c^2) e^-x, so the
// Planck mean of one level is n_n sigma_n(nu_n) x_n^3 e^{-x_n} (15 / pi^4) / rho, x_n =
// chi_n / kT (the same closed form as the n = 1 term of gas_planck_means).
double kp_hbf_excited(double T, double rho, double nH) {
  constexpr double chi1 = 13.598434 * eV, nu1 = chi1 / hP;  // [erg], [Hz]
  constexpr double sigma0 = 2.815e29 / (nu1 * nu1 * nu1);   // [cm^2]
  constexpr double pi4_15 = 6.493939402266829;
  constexpr int n_max = 5;
  const double kT = kB * T;
  double z = 0.0;
  for (int m = 1; m <= n_max; ++m) z += 2.0 * m * m * std::exp(-(chi1 - chi1 / (m * m)) / kT);
  double sum = 0.0;  // [cm^2] per H atom
  for (int n = 2; n <= n_max; ++n) {
    const double xn = chi1 / (n * n) / kT;
    const double pop = 2.0 * n * n * std::exp(-(chi1 - chi1 / (n * n)) / kT) / z;
    sum += pop * sigma0 * n * xn * xn * xn * std::exp(-xn);
  }
  return nH * sum / (pi4_15 * rho);
}

void check_lte_table_hot(const arche::ReactionTable<arche::Nakauchi2019::N_sp,
                                                    arche::Nakauchi2019::N_react>& tbl) {
  using M = arche::Nakauchi2019;
  using Sp = M::Sp;
  std::printf("[c] 4000-7000 K: LTE table / (kappa_P - H bf(n=1) + H bf(n=2-5)), X = 0.72\n");
  const double yHe = 0.28 / (4.0 * 0.72), mf = 1.0 + 4.0 * yHe;  // X = 0.72, Y = 0.28 (LCS91)
  double lo_min = 1e300, lo_max = 0.0, hi_min = 1e300, hi_max = 0.0;  // log R <= 2, >= 2.5
  double gmin = 1e300, gmax = 0.0;
  for (double T = 4000.0; T <= 7000.1; T += 250.0) {
    std::printf("     %4.0f K:", T);
    for (double lR = -5.0; lR <= 4.001; lR += 0.5) {
      const double T6 = T / 1.0e6, rho = std::pow(10.0, lR) * T6 * T6 * T6;
      const double nH = rho / (mf * mp);
      std::array<double, M::N_sp> y{};
      y[Sp::H] = 1.0;
      y[Sp::He] = yHe;
      y[Sp::e] = 1e-10;
      y[Sp::Hp] = 1e-10;
      arche::equichem<M::N_sp, M::N_react>(nH, T, y, tbl);
      const double nHa = y[Sp::H] * nH, nHp = y[Sp::Hp] * nH, ne = y[Sp::e] * nH,
                   nHm = y[Sp::Hm] * nH, nH2 = y[Sp::H2] * nH, nHe = y[Sp::He] * nH;
      const double kP = arche::gas_planck_means(T, rho, nHa, nHp, ne, nHm, nH2, nHe).kP;
      const double k_dec =
          arche::gas_planck_means(T, rho, nHa, nHp, ne, nHm, nH2, nHe, false).kP +
          kp_hbf_excited(T, rho, nHa);
      const double tab = arche::detail::eval_opacity(T, rho);
      const double r = tab / k_dec;
      std::printf(" %.2f", r);
      double& rmin = lR < 2.25 ? lo_min : hi_min;
      double& rmax = lR < 2.25 ? lo_max : hi_max;
      rmin = std::fmin(rmin, r);
      rmax = std::fmax(rmax, r);
      const double rg = tab / kP;
      gmin = std::fmin(gmin, rg);
      gmax = std::fmax(gmax, rg);
    }
    std::printf("\n");
  }
  std::printf("     table / kappa_P (ground level only): %.3f-%.3f\n", gmin, gmax);
  std::printf("     table / sum: %.3f-%.3f (log R <= 2), %.3f-%.3f (log R >= 2.5)\n", lo_min,
              lo_max, hi_min, hi_max);
  check(lo_min >= 0.88 && lo_max <= 1.12, "4000-7000 K, log R <= 2: within 12 % of the sum",
        std::fmax(1.0 - lo_min, lo_max - 1.0));
  check(hi_min >= 0.75 && hi_max <= 1.25, "4000-7000 K, log R >= 2.5: within 25 % of the sum",
        std::fmax(1.0 - hi_min, hi_max - 1.0));
  check(gmin < 0.5, "the ground-level H bf alone does not describe the table (ratio < 0.5)", gmin);
}

void check_limits() {
  std::printf("[d] limits\n");
  const double T = 3000.0, rho = 1e-10, ne = 1e10;
  const auto k = arche::gas_mean_opacity(T, rho, 0, 0, ne, 0, 0, 0);
  check(k.kP == 0.0, "electrons alone: kappa_P = 0", k.kP);
  check(std::fabs(k.kR / (ne * 6.6524587e-25 / rho) - 1.0) <= 1e-12,
        "electrons alone: kappa_R = n_e sigma_T / rho", k.kR);
  const auto k1 = arche::gas_mean_opacity(T, rho, 1e13, 1e5, 1e5, 1e3, 1e12, 1e12);
  const auto k2 = arche::gas_mean_opacity(T, rho, 1e13, 1e5, 1e5, 2e3, 1e12, 1e12);
  const auto k0 = arche::gas_mean_opacity(T, rho, 1e13, 1e5, 1e5, 0, 1e12, 1e12);
  check(std::fabs((k2.kP - k0.kP) / (k1.kP - k0.kP) - 2.0) <= 1e-10,
        "kappa_P linear in n(H-)", k2.kP);
  const auto kx = arche::gas_mean_opacity(T, rho, 0, 0, 0, 0, 0, 0);
  check(kx.kP == 0.0 && kx.kR == 0.0, "no matter: both 0", kx.kR);
}

void check_continuity_and_photon() {
  std::printf("[f] continuity in T, kappa_P,em, photon factor\n");
  // kappa_R and kappa_P along T at 1e-4 dex steps (the H bf edge, the John table
  // switches and the CIA rows move through the 64 nodes): the largest step between
  // neighbours, for a neutral molecular and two partly ionized states.
  struct St { double nH, yH, yHp, ye, yHm, yH2; };
  const St st[] = {{1e14, 0.1, 1e-9, 1e-9, 1e-14, 0.45},
                   {1e12, 0.3, 0.7, 0.7, 1e-8, 1e-6},
                   {1e8, 0.7, 0.3, 0.3, 1e-10, 1e-8}};
  double worst = 0.0;
  for (const St& q : st) {
    const double rho = q.nH * 1.3332 * mp;
    double prevR = 0.0, prevP = 0.0;
    for (double lt = 2.5; lt <= 4.7; lt += 1.0e-4) {
      const double T = std::pow(10.0, lt);
      const auto k = arche::gas_mean_opacity(T, rho, q.yH * q.nH, q.yHp * q.nH, q.ye * q.nH,
                                             q.yHm * q.nH, q.yH2 * q.nH, 0.0833 * q.nH);
      if (prevR > 0.0) {
        worst = std::fmax(worst, std::fabs(std::log10(k.kR / prevR)));
        worst = std::fmax(worst, std::fabs(std::log10(k.kP / prevP)));
      }
      prevR = k.kR;
      prevP = k.kP;
    }
  }
  check(worst <= 5.0e-3, "kappa_R, kappa_P change by <= 5e-3 dex per 1e-4 dex in T", worst);
  // kappa_P,em = kappa_P at LTE abundances (M19 convention; chi_H- 0.755 vs 0.7551 eV).
  double wem = 0.0;
  for (double lt : {3.0, 3.3, 3.5, 3.6, 3.7, 3.9, 4.2})
    for (double lr : {-14., -10., -7.}) {
      const double T = std::pow(10.0, lt), rho = std::pow(10.0, lr);
      const Lte n = lte_m19(rho, T);
      const auto k = arche::gas_mean_opacity(T, rho, n.H, n.Hp, n.e, n.Hm, n.H2, n.He);
      wem = std::fmax(wem, std::fabs(k.kP_em / k.kP - 1.0));
    }
  check(wem <= 5.0e-3, "kappa_P,em = kappa_P at LTE abundances (5e-3)", wem);
  // Photon factor: thin limit kappa_P,em x column, thick limit at LTE 1 - e^-tau_P, cap.
  {
    using Sp = arche::Nakauchi2019::Sp;
    arche::ChemParams p{};
    const double T = 4000.0, nH = 1e12, rho = nH * 1.3332 * mp;
    p.H = 0.99;
    p.Hp = 1e-6;
    p.electron_fraction = 1e-6;
    p.Hm = 1e-9;  // far above its Saha value
    p.H2 = 2e-6;
    p.He = 0.0833;
    const auto k = arche::gas_planck_means(T, rho, p.H * nH, p.Hp * nH, p.electron_fraction * nH,
                                           p.Hm * nH, 0.5 * p.H2 * nH, p.He * nH);
    const double col = 1e-3 / k.kP;  // tau_P = 1e-3
    const double f = -std::expm1(-arche::prim_photon_tau(nH, T, rho, col, p));
    check(std::fabs(f / (k.kP_em * col * (-std::expm1(-1e-3) / 1e-3)) - 1.0) <= 1e-10,
          "thin: 1 - e^-tau_cnt = kappa_P,em column (1 - e^-tau_P)/tau_P", f);
    check(k.kP_em < 0.1 * k.kP, "H- above Saha: kappa_P,em << kappa_P", k.kP_em / k.kP);
    (void)sizeof(Sp);
    const Lte n = lte_m19(1e-8, 5000.0);
    arche::ChemParams q{};
    const double nHt = 1e-8 / (mH * (1.0 + 4.0 * 0.0833));
    q.H = n.H / nHt;
    q.Hp = n.Hp / nHt;
    q.electron_fraction = n.e / nHt;
    q.Hm = n.Hm / nHt;
    q.H2 = 2.0 * n.H2 / nHt;
    q.He = n.He / nHt;
    const auto kl = arche::gas_planck_means(5000.0, 1e-8, n.H, n.Hp, n.e, n.Hm, n.H2, n.He);
    const double col2 = 0.7 / kl.kP;
    const double f2 = -std::expm1(-arche::prim_photon_tau(nHt, 5000.0, 1e-8, col2, q));
    check(std::fabs(f2 / -std::expm1(-0.7) - 1.0) <= 3e-3,
          "LTE: 1 - e^-tau_cnt = 1 - e^-tau_P (3e-3)", f2);
    p.Hm = 1e-20;  // H- far below and H+ far above their Saha values: S > B, capped
    p.Hp = 1e-2;
    p.electron_fraction = 1e-2;
    const auto k3 = arche::gas_planck_means(T, rho, p.H * nH, p.Hp * nH,
                                            p.electron_fraction * nH, p.Hm * nH,
                                            0.5 * p.H2 * nH, p.He * nH);
    std::printf("     H- 1e-20: kappa_P,em / kappa_P = %.4e\n", k3.kP_em / k3.kP);
    const double t3 = arche::prim_photon_tau(nH, T, rho, 1e3 / k3.kP, p);
    check(t3 == 700.0, "S > B in thick gas: capped at the LTE field", t3);
  }
}

void check_wiring(const std::string& prim_h5, const std::string& metal_h5) {
  std::printf("[e] wiring\n");
  using M = arche::Nakauchi2019;
  using Sp = M::Sp;
  check(arche::ChemParams{}.cont_emission == arche::ContEmission::model_default,
        "ChemParams{}.cont_emission == model_default", 0.0);
  auto tbl = arche::make_zero_metal_table(prim_h5);
  const double nH = 5.0e11, T = 4800.0;
  auto make = [&] {
    arche::ChemCell<M> c;
    c.state.y.fill(0.0);
    c.state.nH = nH;
    c.state.T_K = T;
    c.state.y[Sp::H] = 1.0 - 2e-7 - 2e-6;
    c.state.y[Sp::H2] = 1e-7;
    c.state.y[Sp::Hp] = 2e-6;
    c.state.y[Sp::e] = 2e-6;
    c.state.y[Sp::Hm] = 1e-11;
    c.state.y[Sp::He] = 8.33e-2;
    c.state.mu = 1.22;
    return c;
  };
  auto run = [&](arche::ContEmission e, arche::ChemCell<M>& c) {
    arche::ChemParams p{};
    p.T_rad = 57.225;
    p.cont_emission = e;
    arche::ChemShielding sh{};
    sh.cnt_column = 1.0e3;  // [g cm^-2]
    return arche::chem_full_step<M>(c, 1.0e3, p, sh, tbl);
  };
  auto ca = make(), cb = make(), cl = make();
  const auto ra = run(arche::ContEmission::model_default, ca);
  const auto rb = run(arche::ContEmission::abundances_tau, cb);
  const auto rl = run(arche::ContEmission::lte_table, cl);
  check(!ra.solver_failed && ca.state.y == cb.state.y && ra.Lambda_net == rb.Lambda_net,
        "default == abundances_tau (end y, Lambda_net bit for bit)", ra.Lambda_net);
  // (k_gas and tau_cnt are those of the integrator's end state, whose T the API does
  // not return.)
  check(std::fabs(ra.tau_cnt / (ra.k_gas * 1.0e3) - 1.0) <= 1e-14 &&
            std::fabs(rl.tau_cnt / (rl.k_gas * 1.0e3) - 1.0) <= 1e-14,
        "tau_cnt = k_gas x column (abundances_tau, lte_table)", ra.tau_cnt);
  // On the thin side (column 1e-12 g cm^-2): tau_cnt = 0, k_gas still sqrt(kP kR) of the
  // end state (the same k_gas as with the thick column, whose end state differs).
  {
    auto ct = make();
    arche::ChemParams p{};
    p.T_rad = 57.225;
    p.cont_emission = arche::ContEmission::abundances_tau;
    arche::ChemShielding sh{};
    sh.cnt_column = 1.0e-12;
    const auto rt = arche::chem_full_step<M>(ct, 1.0e3, p, sh, tbl);
    check(!rt.solver_failed && rt.tau_cnt == 0.0 && rt.k_gas > 0.0 &&
              std::fabs(rt.k_gas / ra.k_gas - 1.0) < 0.1,
          "thin side: tau_cnt = 0, k_gas = sqrt(kP kR) at the end state", rt.k_gas);
  }
  // At the input state: sqrt(kP kR) at y differs from the table there.
  {
    const double rho = nH * (arche::kMassPerHConstant * mp);
    const auto c0 = make();
    const double k_abund = arche::gas_mean_opacity_abund<Sp, M::N_sp>(
                               c0.state.y, nH, T, arche::kMassPerHConstant)
                               .k_eff();
    std::printf("     input state: sqrt(kP kR) %.4e, table %.4e cm^2 g^-1\n", k_abund,
                arche::detail::eval_opacity(T, rho));
    check(k_abund > 0.0 && ra.k_gas != rl.k_gas, "abundances_tau depth differs from table",
          k_abund);
  }
  std::printf("     n_H = %.1e, T = %.0f K: tau_cnt abundances_tau %.4e, lte_table %.4e\n",
              nH, T, ra.tau_cnt, rl.tau_cnt);
  // The consumers of the depth: lines_at (H2 line attenuation e^-tau) and the rate
  // kernel (photon factor of the row-7 reverse, H- + photon -> H + e).
  {
    const double nH1 = 1.0e13, T1 = 4000.0;
    std::array<double, M::N_sp> y{};
    y[Sp::H] = 0.9;
    y[Sp::H2] = 0.05;
    y[Sp::Hp] = 1e-6;
    y[Sp::e] = 1e-6;
    y[Sp::Hm] = 1e-10;
    y[Sp::He] = 8.33e-2;
    arche::ChemShielding sh{};
    sh.cnt_column = 30.0;
    sh.Nc_H2 = 1e20;
    sh.Nc_HD = 1e14;
    auto rad = [&](arche::ContEmission e) {
      arche::ChemParams p{};
      p.T_rad = 57.225;
      p.cont_emission = e;
      arche::integ::Radiative r;
      arche::integ::continuum_at<M>(nH1, T1, p, sh, r);
      arche::integ::EscOf<M> es{};
      arche::integ::lines_at<M>(y, nH1, T1, p, sh, es, r);
      return r;
    };
    const auto rA = rad(arche::ContEmission::abundances_tau);
    const auto rL = rad(arche::ContEmission::lte_table);
    // lines_at: kappa_P from the tables, kappa_R from gas_mean_opacity (thick here).
    const double rho1 = nH1 * (arche::kMassPerHConstant * mp);
    const double kA = std::sqrt(
        arche::gas_planck_means(T1, rho1, y[Sp::H] * nH1, y[Sp::Hp] * nH1, y[Sp::e] * nH1,
                                y[Sp::Hm] * nH1, y[Sp::H2] * nH1, y[Sp::He] * nH1)
            .kP *
        arche::gas_mean_opacity_abund<Sp, M::N_sp>(y, nH1, T1, arche::kMassPerHConstant).kR);
    std::printf("     lines_at: tau abundances_tau %.4e, lte_table %.4e, Lambda_H2 %.4e / %.4e\n",
                rA.tau, rL.tau, rA.H2, rL.H2);
    check(std::fabs(rA.tau / (kA * sh.cnt_column) - 1.0) <= 1e-14 &&
              std::fabs(rA.H2 / rL.H2 / std::exp(rL.tau - rA.tau) - 1.0) <= 1e-12,
          "lines_at: tau = sqrt(kP(table) kR) column, Lambda_H2 scales by e^-(tau_A - tau_L)",
          rA.tau);
    // Rate kernel, row 7 reverse (index 6 + N_react).
    arche::ChemParams p{};
    p.T_rad = 57.225;
    p.electron_fraction = y[Sp::e];
    p.Hm = y[Sp::Hm];
    p.Hp = y[Sp::Hp];
    p.H = y[Sp::H];
    p.H2 = 2.0 * y[Sp::H2];
    p.He = y[Sp::He];
    const double mu = 1.25;
    const double rho = nH1 * (p.mass_factor_per_h_nucleus * mp);
    const double col = half_jeans_column(nH1, T1, mu);
    std::array<double, 2 * M::N_react> kA7{}, kL7{};
    p.cont_emission = arche::ContEmission::abundances_tau;
    arche::compute_base_rates<M>(nH1, T1, mu, p, tbl, kA7, col);
    const double tph = arche::prim_photon_tau(nH1, T1, rho, col, p);
    p.cont_emission = arche::ContEmission::lte_table;
    arche::compute_base_rates<M>(nH1, T1, mu, p, tbl, kL7, col);
    const double ttab = arche::detail::eval_opacity(T1, rho) * col;
    const int i7 = 6 + M::N_react;
    // field_dilution's form (kinetics/rates.h): t - t^2/2 below 1e-3, 1 - e^-t above.
    auto esc = [](double t) { return t <= 1.0e-3 ? t - 0.5 * t * t : 1.0 - std::exp(-t); };
    const double want = esc(tph) / esc(ttab);
    std::printf("     row 7 reverse: abundances_tau / lte_table %.6e, photon factors %.6e\n",
                kA7[i7] / kL7[i7], want);
    check(kL7[i7] > 0.0 && std::fabs(kA7[i7] / kL7[i7] / want - 1.0) <= 1e-9,
          "rate kernel: row-7 reverse scales with the photon factor of prim_photon_tau",
          kA7[i7]);
  }
  // The table remains the default. The grain mixture uses the cell abundances.
  using MG = arche::Nakauchi2021;
  const auto mt = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table(metal_h5));
  auto mrun = [&](arche::ContEmission e, std::array<double, MG::N_sp>& y_end,
                  double& L, bool& threw) {
    auto cell = std::make_unique<arche::ChemCell<MG>>();
    cell->state.y.fill(0.0);
    cell->state.nH = 1.0e11;
    cell->state.T_K = 600.0;
    cell->state.mu = 2.27;
    cell->state.y[MG::Sp::H] = 1.0e-3 - 1.0e-8;
    cell->state.y[MG::Sp::H2] = 0.4995;
    cell->state.y[MG::Sp::Hp] = 1.0e-8;
    cell->state.y[MG::Sp::e] = 1.0e-8;
    cell->state.y[MG::Sp::He] = 0.0833;
    arche::ChemParams p{};
    p.T_rad = 57.0;
    p.T_gr_K = 50.0;
    p.Z_metal = 1.0e-4;
    p.cont_emission = e;
    arche::ChemShielding sh{};
    threw = false;
    try {
      auto r = arche::chem_full_step<MG>(*cell, 1.0e3, p, sh, *mt);
      y_end = cell->state.y;
      L = r.Lambda_net;
      check(!r.solver_failed, "Nakauchi2021: continuum option solves the interval", L);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
  };
  std::array<double, MG::N_sp> y1{}, y2{}, y3{};
  double L1 = 0, L2 = 0, L3 = 0;
  bool t1, t2, t3;
  mrun(arche::ContEmission::model_default, y1, L1, t1);
  mrun(arche::ContEmission::lte_table, y2, L2, t2);
  mrun(arche::ContEmission::abundances_tau, y3, L3, t3);
  check(!t1 && !t2 && y1 == y2 && L1 == L2, "Nakauchi2021: default == lte_table", L1);
  check(!t3 && std::isfinite(L3) && L3 != L1,
        "Nakauchi2021: abundances_tau changes net cooling", L3);
  mrun(arche::ContEmission::abundances, y3, L3, t3);
  check(t3, "Nakauchi2021: emission-only selection is rejected", 0.0);
}

void check_tables() {
  std::printf("[g] tabulated means (gas_planck_means, gas_rosseland_bound)\n");
  namespace d = arche::gas_opacity_detail;
  // Four compositions (H, H+, e, H-, H2, He per H nucleus) x n_H = 1e2-1e17 cm^-3,
  // T = 1-1e8 K in 0.00037 dex steps (off the 0.002 dex grid).
  const double fr[4][6] = {{1, 1e-4, 1e-4, 1e-12, 1e-3, 0.08},
                           {0.5, 1e-8, 1e-8, 1e-15, 0.25, 0.08},
                           {1e-3, 1e-10, 1e-10, 1e-18, 0.5, 0.08},
                           {0.9, 0.1, 0.1, 1e-8, 0.01, 0.08}};
  double wP = 0.0, wE = 0.0, minA = 1e300, w64 = 0.0, T64 = 0.0;
  double minR[d::kNFn], TminR[d::kNFn];
  for (int j = 0; j < d::kNFn; ++j) minR[j] = 1e300, TminR[j] = 0.0;
  for (double lgT = 0.0; lgT < 8.0; lgT += 0.00037) {
    const double T = std::pow(10.0, lgT);
    const auto fx = d::exact_functions(T);
    {
      // Each Rosseland function of the table against its direct value. Excluded: the
      // 64-node H- bf term below 200 K, where it steps as the edge moves through the
      // nodes; the bound does not need it there (gas_rosseland_bound's comment; the
      // H- mixtures below).
      const auto ft = d::functions_of_T(T);
      for (int j = d::kRHmbf; j < d::kNFn; ++j) {
        if (j == d::kRHmbf && T < 200.0) continue;
        if (fx[j] > 0.0 && ft[j] / fx[j] < minR[j]) {
          minR[j] = ft[j] / fx[j];
          TminR[j] = T;
        }
      }
    }
    for (const auto& f : fr)
      for (int s = 0; s < 6; ++s) {
        const double nH = std::pow(10.0, 2 + 3 * s), rho = nH * 1.33 * mp;
        const double n[6] = {f[0] * nH, f[1] * nH, f[2] * nH, f[3] * nH, f[4] * nH, f[5] * nH};
        const auto e = arche::gas_mean_opacity(T, rho, n[0], n[1], n[2], n[3], n[4], n[5]);
        const auto t = arche::gas_planck_means(T, rho, n[0], n[1], n[2], n[3], n[4], n[5]);
        const double kA =
            arche::gas_rosseland_bound(T, rho, n[0], n[1], n[2], n[3], n[4], n[5]);
        // The same sums with the functions of T evaluated directly (no table).
        const double com = n[0] * n[2] * fx[d::kPHmff] + n[2] * n[1] * fx[d::kPHff] +
                           n[4] * (n[4] * fx[d::kPHH] + n[5] * fx[d::kPHHe]);
        const auto ft = d::functions_of_T(T);
        const double com_t = n[0] * n[2] * ft[d::kPHmff] + n[2] * n[1] * ft[d::kPHff] +
                             n[4] * (n[4] * ft[d::kPHH] + n[5] * ft[d::kPHHe]);
        const double hbf = t.kP * rho - n[3] * ft[d::kPHmbf] - com_t;  // H bf, closed form
        const double hbf_em = t.kP_em * rho - n[0] * n[2] * ft[d::kPHmEm] - com_t;
        const double xP = n[3] * fx[d::kPHmbf] + com + hbf;
        const double xE = n[0] * n[2] * fx[d::kPHmEm] + com + hbf_em;
        if (xP > 0.0) wP = std::fmax(wP, std::fabs(t.kP * rho / xP - 1.0));
        if (xE > 0.0) wE = std::fmax(wE, std::fabs(t.kP_em * rho / xE - 1.0));
        if (e.kR > 0.0) minA = std::fmin(minA, kA / e.kR);
        // The 64-node Planck sums (node_functions) with the same closed-form H bf term.
        const auto f64 = d::node_functions<d::kNodes>(T);
        const double x64 = n[3] * f64[d::kPHmbf] + n[0] * n[2] * f64[d::kPHmff] +
                           n[2] * n[1] * f64[d::kPHff] +
                           n[4] * (n[4] * f64[d::kPHH] + n[5] * f64[d::kPHHe]) + hbf;
        if (x64 > 0.0 && T >= 1000.0) {
          const double r = std::fabs(std::log10(t.kP * rho / x64));
          if (r > w64) {
            w64 = r;
            T64 = T;
          }
        }
      }
  }
  check(wP <= 2e-3, "kappa_P: table within 2e-3 of the functions evaluated directly", wP);
  check(wE <= 2e-3, "kappa_P,em: table within 2e-3 of the functions evaluated directly", wE);
  check(minA >= 1.0, "kappa_A (table, x 1.25) >= kappa_R (64 nodes)", minA);
  double minRall = 1e300;
  for (int j = d::kRHmbf; j < d::kNFn; ++j) {
    std::printf("     Rosseland function %d: table / direct >= %.4f (at %.4g K)\n", j, minR[j],
                TminR[j]);
    minRall = std::fmin(minRall, minR[j]);
  }
  check(minRall >= 1.0 / 1.25, "Rosseland functions: table >= direct / 1.25", minRall);
  // kappa_A >= kappa_R for single absorbers (1-1e8 K) and for H- with one other absorber
  // at 1e-14-1e2 of n(H-) (10-1000 K, where the table's H- bf Rosseland term is low).
  double minS = 1e300, minM = 1e300;
  for (int c = 0; c < 7; ++c)
    for (double lgT = 0.0; lgT < 8.0; lgT += 0.00037) {
      const double T = std::pow(10.0, lgT), n0 = 1e10, rho = n0 * mp;
      double q[6] = {0, 0, 0, 0, 0, 0};  // H, H+, e, H-, H2, He
      switch (c) {
        case 0: q[3] = n0; break;
        case 1: q[1] = q[2] = n0; break;
        case 2: q[0] = n0; q[2] = 1e-3 * n0; break;
        case 3: q[4] = n0; break;
        case 4: q[4] = q[5] = n0; break;
        case 5: q[0] = n0; break;
        default: q[2] = n0; break;
      }
      const double kR = arche::gas_mean_opacity(T, rho, q[0], q[1], q[2], q[3], q[4], q[5]).kR;
      const double kA = arche::gas_rosseland_bound(T, rho, q[0], q[1], q[2], q[3], q[4], q[5]);
      if (kR > 0.0) minS = std::fmin(minS, kA / kR);
    }
  for (int c = 0; c < 4; ++c)
    for (double le = -14.0; le <= 2.0; le += 0.5)
      for (double lgT = 1.0; lgT < 3.0; lgT += 0.001) {
        const double T = std::pow(10.0, lgT), n0 = 1e10, rho = n0 * mp, x = std::pow(10.0, le) * n0;
        double q[6] = {0, 0, 0, n0, 0, 0};
        if (c == 0) q[2] = x; else if (c == 1) q[0] = x; else if (c == 2) q[4] = x; else q[4] = q[5] = x;
        const double kR = arche::gas_mean_opacity(T, rho, q[0], q[1], q[2], q[3], q[4], q[5]).kR;
        const double kA = arche::gas_rosseland_bound(T, rho, q[0], q[1], q[2], q[3], q[4], q[5]);
        if (kR > 0.0) minM = std::fmin(minM, kA / kR);
      }
  check(minS >= 1.0, "kappa_A >= kappa_R for single absorbers, 1-1e8 K", minS);
  check(minM >= 1.0, "kappa_A >= kappa_R for H- with another absorber, 10-1000 K", minM);
  // Outside the table (outside_functions) against the table at its ends.
  double wO = 0.0;
  for (const double Te : {1.0, 1.0e8}) {
    const auto a = d::functions_of_T(Te * 0.99999), b = d::functions_of_T(Te * 1.00001);
    for (int j = 0; j < d::kNFn; ++j) {
      if (Te == 1.0 && (j == d::kPHmbf || j == d::kPHmEm)) continue;
      if (a[j] > 0.0 && b[j] > 0.0) wO = std::fmax(wO, std::fabs(std::log10(a[j] / b[j])));
    }
  }
  check(wO <= 0.02, "outside the table: within 0.02 dex of it at 1 K and 1e8 K", wO);
  std::printf("     kappa_P table vs 64-node Planck sums at T >= 1000 K: %.4f dex at %.0f K\n",
              w64, T64);
  check(w64 <= 0.02, "kappa_P: tables vs the 64 nodes within 0.02 dex at T >= 1000 K", w64);
  // The CIA Planck terms (1024 nodes in the tables) against the 64 nodes, 200-1000 K.
  double wC = 0.0;
  for (double T = 200.0; T < 1000.0; T *= 1.001) {
    const auto f64 = d::node_functions<d::kNodes>(T);
    const auto ft = d::functions_of_T(T);
    for (int j : {d::kPHH, d::kPHHe})
      if (f64[j] > 0.0) wC = std::fmax(wC, std::fabs(std::log10(ft[j] / f64[j])));
  }
  std::printf("     CIA Planck terms, tables vs 64 nodes at 200-1000 K: %.4f dex\n", wC);
  // hm_bf_planck against an independent integral: x = x0 + s^2 (the edge t^1.5 becomes
  // s^4), midpoints in s up to x0 + 60, normalised by pi^4 / 15.
  double wH = 0.0;
  for (double T : {50.0, 300.0, 1000.0, 5000.0, 3.0e4}) {
    double fa = 0.0, fe = 0.0;
    d::hm_bf_planck(T, fa, fe);
    const double x0 = 1.0e4 * d::kHcK / (1.6419 * T);
    const int n = 400000;
    const double s1 = std::sqrt(std::fmax(100.0, x0 + 60.0) - x0), ds = s1 / n;
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      const double sm = (i + 0.5) * ds, x = x0 + sm * sm;
      const double lam = 1.0e4 * d::kHcK / (x * T);
      sum += 2.0 * sm * ds * d::hm_bf(lam) * -std::expm1(-x) * x * x * x / std::expm1(x);
    }
    wH = std::fmax(wH, std::fabs(fa / (sum / 6.493939402266829) - 1.0));
  }
  check(wH <= 1e-6, "hm_bf_planck within 1e-6 of a midpoint integral in s = sqrt(x - x0)", wH);
}

// lines_at's depth across the thin band: tau = cont_thin_weight(tau_A) x the depth, so
// tau is continuous in the column; it equals the depth above the band and is 0 below.
void check_thin_switch() {
  std::printf("[h] thin/thick band of lines_at\n");
  using M = arche::Nakauchi2019;
  using Sp = M::Sp;
  const double nH = 1.0e6, T = 800.0;
  std::array<double, M::N_sp> y{};
  y[Sp::H] = 0.9;
  y[Sp::H2] = 0.05;
  y[Sp::Hp] = 1e-6;
  y[Sp::e] = 1e-6;
  y[Sp::Hm] = 1e-12;
  y[Sp::He] = 8.33e-2;
  arche::ChemParams p{};
  p.T_rad = 57.225;
  p.cont_emission = arche::ContEmission::abundances_tau;
  const double rho = nH * (p.mass_factor_per_h_nucleus * mp);
  const double n[6] = {y[Sp::H] * nH, y[Sp::Hp] * nH, y[Sp::e] * nH, y[Sp::Hm] * nH,
                       y[Sp::H2] * nH, y[Sp::He] * nH};
  const double kP = arche::gas_planck_means(T, rho, n[0], n[1], n[2], n[3], n[4], n[5]).kP;
  const double kA = arche::gas_rosseland_bound(T, rho, n[0], n[1], n[2], n[3], n[4], n[5]);
  const double kR = arche::gas_mean_opacity(T, rho, n[0], n[1], n[2], n[3], n[4], n[5]).kR;
  const double kE = std::sqrt(kP * kR);
  double max_jump = 0.0, prev = -1.0;
  bool below0 = true, above1 = true;
  for (double lt = -7.0; lt <= -2.0; lt += 1e-3) {
    const double tau_A = std::pow(10.0, lt);
    arche::ChemShielding sh{};
    sh.cnt_column = tau_A / std::sqrt(kP * kA);
    arche::integ::Radiative r;
    arche::integ::continuum_at<M>(nH, T, p, sh, r);
    arche::integ::EscOf<M> es{};
    arche::integ::lines_at<M>(y, nH, T, p, sh, es, r);
    if (tau_A <= arche::kTauThin0 * 0.999 && r.tau != 0.0) below0 = false;
    if (tau_A >= arche::kTauThin1 * 1.001 &&
        std::fabs(r.tau / (kE * sh.cnt_column) - 1.0) > 1e-14)
      above1 = false;
    if (prev >= 0.0) max_jump = std::fmax(max_jump, std::fabs(r.tau - prev) / (kE * sh.cnt_column));
    prev = r.tau;
  }
  check(below0, "tau = 0 below the band", 0.0);
  check(above1, "tau = sqrt(kP kR) column above the band", 0.0);
  // 1e-3 dex steps in the column: tau changes by < 1 % of the depth per step.
  check(max_jump <= 1e-2, "tau continuous across the band (per 1e-3 dex in column)", max_jump);
}

}  // namespace

int main() {
  const std::string prim_h5 = "data/primordial.h5", metal_h5 = "data/metal_grain.h5";
  check_processes();
  check_m19_tables();
  auto tbl = arche::make_zero_metal_table(prim_h5);
  check_lte_table(tbl);
  check_lte_table_hot(tbl);
  check_limits();
  check_continuity_and_photon();
  check_tables();
  check_thin_switch();
  check_wiring(prim_h5, metal_h5);
  if (g_fail) {
    std::printf("FAIL (%d failures)\n", g_fail);
    return 1;
  }
  std::printf("PASS\n");
  return 0;
}
