// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// cooling.h — radiative cooling and heating rates (zero-metal network)
//
// Provides H2 and HD line cooling (H2_cooling, fesc_H2, c_H2, HD_cooling,
// fesc_HD) and the line/continuum cooling drivers (line_cool, cnt_cool,
// cnt_thin_abund / cnt_cool_abund).
//
// All Lambda values are specific cooling rates [erg g⁻¹ s⁻¹]

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "cooling/gas_opacity.h"
#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "core/exp_range.h"
#include "kinetics/rates.h"  // detail::eval_opacity (k_prm)
#include "thermo/h2_thermodynamics.h"

namespace arche {

// ─────────────────────────────────────────────────────────────────────────────
// c_H2 — compatibility entry point for the H2 EOS factor.
//
// The implementation belongs to thermo so the EOS layer does not depend on
// cooling.  Keep this wrapper while existing cooling and solver callers use
// arche::c_H2().
// ─────────────────────────────────────────────────────────────────────────────
inline double c_H2(double T_K) { return thermo::c_H2(T_K); }

// ─────────────────────────────────────────────────────────────────────────────
// fesc_H2 — H2 line escape fraction (fitting formula)
//   alpha(T): Fukushima, Omukai & Hosokawa (2018), MNRAS 473, 4754,
//   Appendix B Eqs. (B2)-(B4); coefficients verified
//   digit-for-digit against the paper. Block splits (996.07 K, 4001.70 K)
//   are the alpha fit crossings, C0-continuous; coefficients unchanged.
// ─────────────────────────────────────────────────────────────────────────────
inline double fesc_H2(double Nc_H2, double T_K) {
  double a0, a1, a2, a3, a4, a5;
  if (T_K < 9.9607e2) {
    a0 = 0.978382;
    a1 = 3.99572e-4;
    a2 = -1.73108e-6;
    a3 = 1.15363e-9;
    a4 = 8.24607e-13;
    a5 = -7.65975e-16;
  } else if (T_K < 4.0017e3) {
    a0 = 0.827472;
    a1 = 1.07697e-4;
    a2 = -8.25123e-8;
    a3 = 1.92812e-12;
    a4 = 5.7192e-15;
    a5 = -7.869e-19;
  } else {
    a0 = 1.11569;
    a1 = -3.29302e-4;
    a2 = 1.01846e-7;
    a3 = -1.46666e-11;
    a4 = 1.00764e-15;
    a5 = -2.68873e-20;
  }
  double alpha =
      a0 + T_K * (a1 + T_K * (a2 + T_K * (a3 + T_K * (a4 + T_K * a5))));

  constexpr double b0 = 24.0561, b1 = 1.10043e-3, b2 = -2.87224e-7,
                   b3 = 6.11525e-11, b4 = -6.55034e-15, b5 = 2.54997e-19;
  double beta =
      b0 + T_K * (b1 + T_K * (b2 + T_K * (b3 + T_K * (b4 + T_K * b5))));

  double lnf = -alpha * std::log10(1.0 + Nc_H2 / std::pow(10.0, beta));
  // An escape probability is at most 1.  alpha(T) is a fit of a polynomial in T and
  // turns negative above about 1.54e4 K, where the fit would give fesc > 1.
  return std::min(std::pow(10.0, lnf), 1.0);
}

// h2_below_edge — factor for an H2 cooling fit below its lower edge T_e.
//   Below T_e each fit is evaluated at T_e (its polynomial is not extrapolated:
//   the Glover 2015b LTE octic rises below 80 K) and multiplied by
//   exp[-theta (1/T - 1/T_e)], theta = E(J=2)/k_B = 509.85 K of the lowest H2
//   transition (J = 2 -> 0).  The factor is 1 at T_e (continuous) and -> 0 as
//   T -> 0 (in double precision it is 0 below 0.640 K for T_e = 10 K and
//   0.680 K for T_e = 100 K; h2_cooling then returns 0).
//   Assumption: below the fit range the cooling is dominated by
//   J = 2 -> 0 (ortho J = 3 -> 1, 845 K, falls off faster).  Without it the
//   CMB term h2_cooling(T_rad) of line_cool was the 100 K value for any
//   T_rad < 100 K, which cancelled the H2 cooling of gas at T <= 100 K and cut
//   it by 35 % at 120 K (LTE limit).
inline double h2_below_edge(double T_K, double T_e) {
  constexpr double theta_J2 = 509.85;  // [K]
  return (T_K < T_e) ? std::exp(-theta_J2 * (1.0 / T_K - 1.0 / T_e)) : 1.0;
}

// ─────────────────────────────────────────────────────────────────────────────
// H2CoolingCoeffs / h2_cooling_coeffs — the temperature fits of h2_cooling
//   [erg s^-1 per H2 molecule]: low-density de-excitation coefficients for
//   each collider (multiplied by y_i nH in h2_cooling) and the LTE limit.
//   Shared by h2_cooling and by the rotational share x_rot of the cascade
//   choice of the H2 formation heating (cooling/h2_formation_cascade.h).
// ─────────────────────────────────────────────────────────────────────────────
struct H2CoolingCoeffs {
  double L0_H2_H;   // H2-H, Glover & Abel 2008
  double L0_H2_H2;  // H2-H2, Glover & Abel 2008
  double L0_H2_He;  // H2-He, Glover & Abel 2008
  double L0_H2_Hp;  // H2-H+, Glover 2015 Paper I
  double L0_H2_e;   // H2-e, Glover & Abel 2008 / Glover 2015 Paper I
  double L_LTE;     // LTE limit, Glover 2015 Paper II §4.1.2
};

namespace detail {
inline H2CoolingCoeffs h2_cooling_coeffs_eval(double T_K) {
  const double T3 = T_K / 1.0e3;
  const double lgT3 = std::log10(T3);

  // Fixed reference log10 values for clamping
  constexpr double lgT1 = -2.0;  // log10(10/1000)
  constexpr double lgT2 = -1.0;  // log10(100/1000)
  constexpr double lgT4 = 1.0;   // log10(10000/1000)
  // log10(6000/1000) = log10(6.0); std::log10 is not a constexpr function in
  // C++17, so the full-precision literal is used.  A literal truncated to 10
  // digits would leave a ~1e-11 dex step in the fit at T = 6000 K.
  constexpr double lgT6 = 0.7781512503836436;

  // Horner-form polynomial evaluation
  auto poly5 = [](double x, double a0, double a1, double a2, double a3,
                  double a4, double a5) -> double {
    return a0 + x * (a1 + x * (a2 + x * (a3 + x * (a4 + x * a5))));
  };
  auto poly8 = [](double x, double a0, double a1, double a2, double a3,
                  double a4, double a5, double a6, double a7,
                  double a8) -> double {
    return a0 +
           x * (a1 +
                x * (a2 +
                     x * (a3 +
                          x * (a4 + x * (a5 + x * (a6 + x * (a7 + x * a8)))))));
  };

  // H2-H de-excitation coefficient — Glover & Abel (2008) Table (3:1 ortho:para).
  // GA08's published table is DISCONTINUOUS at its own interval boundary: the
  // 10-100 K and 100-1000 K sub-fits jump -8.478% at 100 K (this is in the
  // published table, not a transcription error). To remove the representable step
  // in Lambda_net, the changeover is set to 115.47 K, where the two GA08 sub-fits
  // cross (C0-continuous). This extends GA08's 10-100 K fit ~15 K above its stated
  // top; coefficients are unchanged.
  double L0_H2_H;
  if (T_K < 1.154726e2) {
    double t = (T_K < 1.0e1) ? lgT1 : lgT3;  // T<10: clamp at T=10K
    L0_H2_H = std::pow(10.0, poly5(t, -16.818342, 37.383713, 58.145166,
                                   48.656103, 20.159831, 3.8479610));
  } else if (T_K <= 1.0e3) {
    L0_H2_H = std::pow(10.0, poly5(lgT3, -24.311209, 3.5692468, -11.332860,
                                   -27.850082, -21.328264, -4.2519023));
  } else if (T_K <= 6.0e3) {
    L0_H2_H = std::pow(10.0, poly5(lgT3, -24.311209, 4.6450521, -3.7209846,
                                   5.9369081, -5.5108047, 1.5538288));
  } else {  // T > 6000: clamp at T=6000K
    L0_H2_H = std::pow(10.0, poly5(lgT6, -24.311209, 4.6450521, -3.7209846,
                                   5.9369081, -5.5108047, 1.5538288));
  }

  // ── H2–H2 collision (Glover & Abel 2008) ─────────────────────────────────
  double L0_H2_H2;
  {
    double t = (T_K < 1.0e2) ? lgT2 : (T_K <= 6.0e3) ? lgT3 : lgT6;
    L0_H2_H2 = std::pow(10.0, poly5(t, -23.962112, 2.0943374, -0.77151436,
                                    0.43693353, -0.14913216, -0.033638326));
  }

  // ── H2–He collision (Glover & Abel 2008) ─────────────────────────────────
  double L0_H2_He;
  {
    double t = (T_K < 1.0e1) ? lgT1 : (T_K <= 6.0e3) ? lgT3 : lgT6;
    L0_H2_He = std::pow(10.0, poly5(t, -23.689237, 2.1892372, -0.81520438,
                                    0.29036281, -0.16596184, 0.19191375));
  }

  // ── H2–H+ collision (Glover 2015 Paper I, Eq. (16)/(A3)) ─────────────────
  double L0_H2_Hp;
  {
    double t = (T_K < 1.0e1) ? lgT1 : (T_K <= 1.0e4) ? lgT3 : lgT4;
    L0_H2_Hp = std::pow(10.0, poly5(t, -22.089523, 1.5714711, 0.015391166,
                                    -0.23619985, -0.51002221, 0.32168730));
  }

  // H2-e de-excitation coefficient — composite fit (C0-continuous by construction):
  //   T < 80.86 K      : Glover & Abel (2008), e- 6-coeff fit      (MNRAS 388, 1627)
  //   80.86 - 501.86 K : Glover (2015) Paper I Eq.(14)             (MNRAS 451, 2082)
  //   > 501.86 K       : Glover (2015) Paper I Eq.(15)
  // Changeover temperatures are the fit crossings (80.86 K, 501.86 K) so each join
  // is continuous; the polynomial coefficients are unchanged from the two papers.
  double L0_H2_e;
  if (T_K < 8.086e1) {
    double t = (T_K < 1.0e1) ? lgT1 : lgT3;  // T<10: clamp at T=10K
    L0_H2_e =
        std::pow(10.0, poly8(t, -34.286155, -48.537163, -77.121176, -51.352459,
                             -15.169160, -0.98120322, 0.0, 0.0, 0.0));
  } else if (T_K <= 5.0186e2) {
    L0_H2_e = std::pow(
        10.0, poly8(lgT3, -21.928796, 16.815730, 96.743155, 343.19180,
                    734.71651, 983.67576, 801.81247, 364.14446, 70.609154));
  } else if (T_K <= 1.0e4) {
    L0_H2_e = std::pow(
        10.0, poly8(lgT3, -22.921189, 1.6802758, 0.93310622, 4.0406627,
                    -4.7274036, -8.8077017, 8.9167183, 6.4380698, -6.3701156));
  } else {  // T > 10000: clamp at T=10000K
    L0_H2_e = std::pow(
        10.0, poly8(lgT4, -22.921189, 1.6802758, 0.93310622, 4.0406627,
                    -4.7274036, -8.8077017, 8.9167183, 6.4380698, -6.3701156));
  }

  // ── LTE limit (Glover 2015 Paper II §4.1.2) ──────────────────────────────
  double L_LTE;
  {
    double t = (T_K <= 1.0e2) ? lgT2 : (T_K <= 1.0e4) ? lgT3 : lgT4;
    L_LTE = std::pow(
        10.0, poly8(t, -20.584225, 5.0194035, -1.5738805, -4.7155769, 2.4714161,
                    5.4710750, -3.9467356, -2.2148338, 1.8161874));
  }
  return H2CoolingCoeffs{L0_H2_H, L0_H2_H2, L0_H2_He, L0_H2_Hp, L0_H2_e, L_LTE};
}

}  // namespace detail

// h2_cooling_coeffs_eval keeping its last results per thread: the fits depend on T_K alone,
// and one evaluation of a cell asks for the same few temperatures many times.  Defined out
// of line in cooling/cooling_memo.cc, so every caller shares one compiled evaluation and a
// kept result is exactly what that evaluation returns (core/exact_memo.h).
H2CoolingCoeffs h2_cooling_coeffs(double T_K);

// ─────────────────────────────────────────────────────────────────────────────
// h2_cooling — H2 line cooling rate [erg g⁻¹ s⁻¹]
//   Low-density rates: GA08 (H2-H, H2-H2, H2-He); Glover (2015) Paper I (H2-e, H2-H+)
//   LTE limit:        Glover (2015) Paper II §4.1.2 (attributed therein to
//                      Glover 2011, Habilitation thesis, Univ. Heidelberg)
//
//   y_a  = y[Sp::H]  (H atoms)
//   y_m  = y[Sp::H2]  (H2)
//   y_e  = y[Sp::e]  (e−)
//   y_Hp = y[Sp::Hp]  (H+)
//   y_He = y[Sp::He]  (He)
// ─────────────────────────────────────────────────────────────────────────────
inline double h2_cooling(double nH, double T_K, double rho, double y_a,
                         double y_m, double y_e, double y_Hp, double y_He,
                         double Nc_H2, double tau_cnt) {
  H2CoolingCoeffs c = h2_cooling_coeffs(T_K);
  // Below the lower edges (10 K; 100 K for H2-H2 and the LTE limit): edge value x
  // Boltzmann factor (h2_below_edge).  Applied here, not in h2_cooling_coeffs, whose
  // other user (h2_formation_cascade.h xrot_cooling) keeps the held edge values.
  c.L0_H2_H *= h2_below_edge(T_K, 1.0e1);
  c.L0_H2_H2 *= h2_below_edge(T_K, 1.0e2);
  c.L0_H2_He *= h2_below_edge(T_K, 1.0e1);
  c.L0_H2_Hp *= h2_below_edge(T_K, 1.0e1);
  c.L0_H2_e *= h2_below_edge(T_K, 1.0e1);

  // Combined low-density rate [erg/s per H2 molecule]
  double L0_H2 = (y_a * c.L0_H2_H + y_m * c.L0_H2_H2 + y_He * c.L0_H2_He +
                  y_Hp * c.L0_H2_Hp + y_e * c.L0_H2_e) *
                 nH;
  const double L_LTE = c.L_LTE * h2_below_edge(T_K, 1.0e2);
  // Far below the edges (T <~ 0.7 K) the factors underflow L0_H2 and L_LTE to 0, and
  // L_LTE / L0_H2 below would be 0/0.  The interpolation is 0 when either is 0 (as
  // it already evaluates to where only one is), so return 0 there.
  if (L0_H2 == 0.0 || L_LTE == 0.0) return 0.0;

  // Critical-density interpolation
  double frac_cr = L_LTE / L0_H2;
  double Lambda_H2 = L_LTE / (1.0 + frac_cr);

  // Line escape fraction
  double fesc = fesc_H2(Nc_H2, T_K);

  // Specific cooling rate [erg g⁻¹ s⁻¹]
  return Lambda_H2 * y_m * nH * fesc * exp_or_zero(-tau_cnt) / rho;
}

// ─────────────────────────────────────────────────────────────────────────────
// fesc_HD — HD line escape fraction (fitting formula)
//   f_esc = (1 + N_HD / N_c)^(-alpha), alpha and log10(N_c / cm^-2) quintics in
//   x = log10(T / K).
//   Fitted to the escape fraction of an LTE slab of HD.  As Fukushima, Omukai
//   & Hosokawa (2018), MNRAS 473, 4754, App. B do for H2, it is an average of
//   the line escape fractions f_i = (1 - e^-tau_i) / tau_i.  Here the average
//   is weighted by L_i = x_u A_i h nu_i, sum_i L_i f_i / sum_i L_i, with
//     tau_i = (A_i lambda_i^3 / 8 pi) (g_u x_l / g_l - x_u) N_HD / dv_D,
//   dv_D = (2 k_B T / m_HD)^(1/2), x_u and x_l the LTE level fractions, over
//   the 5153 bound-bound transitions of the ExoMol HD line list ADJSAAM
//   (Amaral et al. 2019, ApJ 878, 95).  With these definitions the H2 line
//   list of Roueff et al. (2019, A&A 630, A58) reproduces the H2 fit of
//   fesc_H2 over 100-8000 K: the average with tau scaled by 1.001 to rms
//   0.036 dex, a fit made by the same procedure to rms 0.026 dex (at most
//   0.136 dex).
//   Fit range 10-1e4 K; x is held at 1 below 10 K and at 4 above 1e4 K.
//   alpha = 0.28-1.07, positive over the range.  Largest error against the
//   line-by-line mean 0.209 dex (473 K); the two-parameter form fitted at
//   each temperature alone has 0.154 dex.  Errors are measured over
//   N_HD = 1e13-1e26 cm^-2 where the line-by-line mean exceeds 1e-3; below
//   that the fit is not the optically thick asymptote (alpha > 1 below 42 K).
// ─────────────────────────────────────────────────────────────────────────────
inline double fesc_HD(double Nc_HD, double T_K) {
  constexpr double a0 = -7.941082e-01, a1 = 4.802674e+00, a2 = -4.572247e+00,
                   a3 = 2.009351e+00, a4 = -4.215040e-01, a5 = 3.352144e-02;
  constexpr double b0 = 2.338395e+01, b1 = -1.391849e+01, b2 = 1.460409e+01,
                   b3 = -7.052348e+00, b4 = 1.681014e+00, b5 = -1.523898e-01;
  // fit range 10-1e4 K, held at the edges
  const double x = std::min(4.0, std::max(1.0, std::log10(T_K)));
  const double alpha = a0 + x * (a1 + x * (a2 + x * (a3 + x * (a4 + x * a5))));
  const double lgNc = b0 + x * (b1 + x * (b2 + x * (b3 + x * (b4 + x * b5))));
  // alpha > 0 on the fit range, so the value is at most 1 for Nc_HD >= 0.  The
  // bound maps a negative column (an undershoot of y_HD) to 1, the optically
  // thin value; std::min(1.0, NaN) is also 1.
  return std::min(1.0, std::pow(1.0 + Nc_HD / std::pow(10.0, lgNc), -alpha));
}

// ─────────────────────────────────────────────────────────────────────────────
// hd_lte_coeff — HD cooling per molecule in LTE [erg s^-1 per HD molecule]
//   Coppola, Lodi & Tennyson (2011), MNRAS 415, 487, eq. (7)
//   and Table 1 (HD, N = 5): log10 W = sum_n a_n (log10 T)^n, the radiative
//   cooling function of HD with LTE level populations (their eqs. 3-4; dipole and
//   quadrupole lines of Abgrall et al. 1982).  The fit is given for 10-1e4 K
//   (the range of their Fig. 1; "the fits are valid only in the temperature range
//   specified in the figures").
//   Above 1e4 K: held at the 1e4 K value.
//   Below 10 K: the 10 K value times exp[-theta (1/T - 1/10 K)], theta =
//   E(v=0, J=1)/k_B = 128.385 K (89.232132 cm^-1, ExoMol ADJSAAM, Amaral et al.
//   2019), the J = 1 -> 0 line.  The quintic is not extrapolated: it exceeds the
//   LTE level sum by 0.41 dex at 7 K and 3.9 dex at 2.725 K.  Against the LTE sum
//   over the bound levels of ADJSAAM the coded function deviates by at most
//   0.102 dex over 10-1e4 K (at 243 K), 0.077 dex over 2.725-10 K, and, with the
//   hold, by -0.24 dex at 2e4 K.
// ─────────────────────────────────────────────────────────────────────────────
inline double hd_lte_coeff(double T_K) {
  constexpr double a0 = -55.5725, a1 = 56.649, a2 = -37.9102, a3 = 12.698,
                   a4 = -2.02424, a5 = 0.122393;
  constexpr double T_lo = 10.0, T_hi = 1.0e4;
  constexpr double theta_J1 = 128.385;  // [K]
  const double x = std::log10(std::min(T_hi, std::max(T_lo, T_K)));
  const double L =
      std::pow(10.0, a0 + x * (a1 + x * (a2 + x * (a3 + x * (a4 + x * a5)))));
  return (T_K < T_lo) ? L * std::exp(-theta_J1 * (1.0 / T_K - 1.0 / T_lo)) : L;
}

// ─────────────────────────────────────────────────────────────────────────────
// hd_low_coeff — HD cooling per molecule and per H nucleus in the low-density
//   limit [erg cm^3 s^-1]; the low-density cooling per HD is n_H times this.
//   T >= T_x: Lipovka, Nunez-Lopez & Avila-Reese (2005), MNRAS 361, 850,
//             eq. (5), their low-density limit
//             (HD-H collisions, v = 0-3, J <= 8; computed for 1e2-2e4 K).  The
//             source gives eq. (5) without a density factor; it is read here as
//             the value per n_H = 1 cm^-3 (eq. (4) at n_H = 1 cm^-3 agrees with it
//             to 0.038 dex over 100-1e4 K).  Held at its 2e4 K value above 2e4 K.
//   T <  T_x: Galli & Palla (1998), A&A 335, 403,
//             eq. (A.8), 2 g10 E10 e^(-E10/kT) + (5/3) g21 E21 e^(-E21/kT),
//             E10 = 128 k_B, E21 = 255 k_B, with the HD-He de-excitation
//             coefficients g_J'J = a0 + a1 T^alpha of their Table A.3 (Schaefer
//             1990, fitted for T <= 600 K) divided by 1.27 for HD-H, as their
//             text prescribes.  The source states eq. (A.8) for T <~ 1e3 K.
//   T_x = 181.868 K, where the two fits are equal (C0-continuous).  Over
//   100-600 K, where both apply, they differ by at most 0.082 dex (at 100 K).
// ─────────────────────────────────────────────────────────────────────────────
inline double hd_low_coeff(double T_K) {
  constexpr double T_x = 181.868473812699;  // [K]
  if (T_K >= T_x) {
    const double x = std::log10(std::min(2.0e4, T_K));
    return std::pow(10.0, -42.45906 +
                              x * (21.90083 +
                                   x * (-10.1954 + x * (2.19788 + x * -0.17286))));
  }
  constexpr double k_B = phys::k_B;
  constexpr double E10 = 128.0, E21 = 255.0;  // [K]
  const double g10 = (4.4e-12 + 3.6e-13 * std::pow(T_K, 0.77)) / 1.27;
  const double g21 = (4.1e-12 + 2.1e-13 * std::pow(T_K, 0.92)) / 1.27;
  return 2.0 * g10 * E10 * k_B * std::exp(-E10 / T_K) +
         (5.0 / 3.0) * g21 * E21 * k_B * std::exp(-E21 / T_K);
}

// ─────────────────────────────────────────────────────────────────────────────
// hd_lipovka2005_coeff — HD cooling per molecule [erg s^-1], Lipovka et al.
//   (2005) eq. (4) and Table 1 (bivariate quartic in log10 T and log10 n_H),
//   used at every T.  n_H < 1 cm^-3: the 1 cm^-3 value times n_H; n_H > 1e8
//   cm^-3: held at 1e8 cm^-3.  The form of HdCooling::lipovka2005.
// ─────────────────────────────────────────────────────────────────────────────
inline double hd_lipovka2005_coeff(double nH, double T_K) {
  double lgT = std::log10(T_K);
  double L0_HD;

  if (nH < 1.0) {
    // Low-density limit: L0_HD ∝ nH
    double lgL = -42.57688 + 21.93385 * lgT - 10.19097 * (lgT * lgT) +
                 2.19906 * (lgT * lgT * lgT) -
                 0.17334 * (lgT * lgT * lgT * lgT);
    L0_HD = std::pow(10.0, lgL) * nH;
  } else {
    double lgn = (nH < 1.0e8) ? std::log10(nH) : std::log10(1.0e8);

    // Lipovka (2005) bivariate polynomial in log10(T) and log10(n)
    double lgL =
        -42.57688 + 0.92433 * lgn + 0.54962 * (lgn * lgn) -
        0.07676 * (lgn * lgn * lgn) + 0.00275 * (lgn * lgn * lgn * lgn) +
        (21.93385 + 0.77952 * lgn - 1.06447 * (lgn * lgn) +
         0.11864 * (lgn * lgn * lgn) - 0.00366 * (lgn * lgn * lgn * lgn)) *
            lgT +
        (-10.19097 - 0.54263 * lgn + 0.62343 * (lgn * lgn) -
         0.07366 * (lgn * lgn * lgn) + 0.002514 * (lgn * lgn * lgn * lgn)) *
            (lgT * lgT) +
        (2.19906 + 0.11711 * lgn - 0.13768 * (lgn * lgn) +
         0.01759 * (lgn * lgn * lgn) - 0.000666317 * (lgn * lgn * lgn * lgn)) *
            (lgT * lgT * lgT) +
        (-0.17334 - 0.00835 * lgn + 0.0106 * (lgn * lgn) -
         0.001482 * (lgn * lgn * lgn) + 0.000061926 * (lgn * lgn * lgn * lgn)) *
            (lgT * lgT * lgT * lgT);

    L0_HD = std::pow(10.0, lgL);
  }
  return L0_HD;
}

// ─────────────────────────────────────────────────────────────────────────────
// hd_cooling_coeff — HD cooling per molecule, optically thin [erg s^-1]
//   HdCooling::ncr (default): L = L_LTE (1 + x^beta)^(-1/beta), x = L_LTE / (n_H
//   L_low) = n_cr / n_H, beta = kHdTransitionBeta = 0.55: n_H L_low for x >> 1 and
//   L_LTE for x << 1.  beta = 1 is the critical-density form of Coppola et al.
//   (2011), eqs. (1)-(2) (as in Galli & Palla 1998 and Hollenbach & McKee 1979),
//   whose transition is sharper than that of a multi-level calculation.
//   beta is this code's fit to Lipovka et al. (2005) eq. (4) (their multi-level
//   calculation) over 100-1e3 K and 1-1e8 cm^-3, least squares in log10 L on a grid
//   uniform in log T and log n_H: rms 0.053 dex, max 0.169 dex (beta = 1: 0.132 and
//   0.364 dex).  Not fitted above 1e3 K, where eq. (4) leaves out levels (v > 3, J > 8)
//   that L_LTE has; used at every T (assumption below 100 K).
//   The collider density is n_H (H nuclei), as in the fits of L_low (HD-H).  The form
//   is at most L_LTE (1 + x^beta >= 1 in floating point) and increases with n_H.
//   It is 0 where L_LTE or n_H L_low is 0 (T -> 0, n_H = 0).  A NaN T or n_H,
//   or T < 0, gives NaN (as the logarithms of the previous form did), so that a
//   bad state is not masked by the edge rules.
//   L_LTE / L_low cannot overflow: L_LTE <= 1.8e-16 erg s^-1 and a positive
//   L_low is at least the smallest subnormal, 4.9e-324.
//   HdCooling::lipovka2005: hd_lipovka2005_coeff.
// ─────────────────────────────────────────────────────────────────────────────
inline constexpr double kHdTransitionBeta = 0.55;

namespace detail {
// HdCooling::ncr at (n_H, T_K).
inline double hd_ncr_coeff_eval(double nH, double T_K) {
  if (!(T_K >= 0.0) || arche::is_nan(nH))
    return std::numeric_limits<double>::quiet_NaN();
  const double L_LTE = hd_lte_coeff(T_K);
  const double L_low = nH * hd_low_coeff(T_K);
  if (!(L_LTE > 0.0) || !(L_low > 0.0)) return 0.0;
  return L_LTE * std::pow(1.0 + std::pow(L_LTE / L_low, kHdTransitionBeta),
                          -1.0 / kHdTransitionBeta);
}
}  // namespace detail

// hd_ncr_coeff_eval keeping its last results per thread, defined out of line in
// cooling/cooling_memo.cc as h2_cooling_coeffs is.
double hd_ncr_coeff(double nH, double T_K);

inline double hd_cooling_coeff(double nH, double T_K,
                               HdCooling form = HdCooling::ncr) {
  if (form == HdCooling::lipovka2005) return hd_lipovka2005_coeff(nH, T_K);
  return hd_ncr_coeff(nH, T_K);
}

// ─────────────────────────────────────────────────────────────────────────────
// hd_cooling — HD line cooling rate [erg g⁻¹ s⁻¹]
//   hd_cooling_coeff (form) times y_HD n_H f_esc,HD e^-tau_cnt / rho.
// ─────────────────────────────────────────────────────────────────────────────
inline double hd_cooling(double nH, double T_K, double rho, double y_HD,
                         double Nc_HD, double tau_cnt,
                         HdCooling form = HdCooling::ncr) {
  const double L0_HD = hd_cooling_coeff(nH, T_K, form);

  // Continuum attenuation; 0 when exp(-tau_cnt) underflows (an optically thick
  // continuum), so that no other factor can make the product 0 * inf.
  const double atten = exp_or_zero(-tau_cnt);
  if (atten == 0.0) return 0.0;

  // Line escape fraction
  double fesc = fesc_HD(Nc_HD, T_K);

  // Specific cooling rate [erg g⁻¹ s⁻¹]
  return L0_HD * y_HD * nH * fesc * atten / rho;
}

// ─────────────────────────────────────────────────────────────────────────────
// line_cool — combined line cooling
//   Subtracts CMB background contribution (evaluated at T_rad)
//
//   Species are addressed through the caller-supplied Sp enum (the model's own
//   index space): y[Sp::H], y[Sp::H2], y[Sp::e], y[Sp::Hp], y[Sp::He], y[Sp::HD].
//   This matters because the compact Nakauchi2019_Minimal lays HD at a different
//   local index (10) than the full/metal networks (12); using the model's Sp
//   keeps every model's HD/H2 cooling correct.
//   mH is m_H / m_p of the call (ChemParams::mass_factor_per_h_nucleus).
//   hd_form is the HD cooling coefficient of the call (ChemParams::hd_cooling).
// ─────────────────────────────────────────────────────────────────────────────
template <class Sp, int N_sp>
void line_cool(const std::array<double, N_sp>& y, double Nc_H2, double Nc_HD,
               double nH, double T_K, double T_rad, double tau_cnt, double mH,
               double& Lambda_line, double& Lambda_H2, double& Lambda_HD,
               double& Lambda_Lya, HdCooling hd_form = HdCooling::ncr) {
  constexpr double m_p = phys::m_p;

  double y_a = y[Sp::H];    // H
  double y_m = y[Sp::H2];   // H2
  double y_e = y[Sp::e];    // e-
  double y_Hp = y[Sp::Hp];  // H+
  double y_He = y[Sp::He];  // He
  double y_HD = y[Sp::HD];  // HD

  double rho = nH * (mH * m_p);

  // H2 cooling: net = T_K value − T_rad (CMB) value
  Lambda_H2 =
      h2_cooling(nH, T_K, rho, y_a, y_m, y_e, y_Hp, y_He, Nc_H2, tau_cnt) -
      h2_cooling(nH, T_rad, rho, y_a, y_m, y_e, y_Hp, y_He, Nc_H2, tau_cnt);

  // HD cooling: net = T_K value − T_rad (CMB) value
  Lambda_HD = hd_cooling(nH, T_K, rho, y_HD, Nc_HD, tau_cnt, hd_form) -
              hd_cooling(nH, T_rad, rho, y_HD, Nc_HD, tau_cnt, hd_form);

  // H I Lya cooling by electron-impact excitation (Cen 1992, modified from
  // Black 1981); set to zero above nH = 10^10 cm^-3
  if (nH <= 1.0e10) {
    double T_5 = 1.0e-5 * T_K;
    Lambda_Lya = y_e * y_a * 7.50e-19 / (1.0 + std::sqrt(T_5)) *
                 exp_or_zero(-1.18348e5 / T_K) * nH / (mH * m_p);
  } else {
    Lambda_Lya = 0.0;
  }

  Lambda_line = Lambda_H2 + Lambda_HD + Lambda_Lya;
}

// ─────────────────────────────────────────────────────────────────────────────
// cnt_cool — gas continuum cooling from the opacity table
//   Uses the gas mean opacity table k_prm (detail::eval_opacity): Planck mean
//   up to 7000 K, OPAL Rosseland mean from 8000 K, at rho = n_H mH m_p (mH as in
//   line_cool).  The table itself is for one fixed composition.  Used with
//   ContEmission::lte_table, and with abundances for the depth (the emission then
//   comes from the abundances); abundances_tau, the default of the models without
//   grains, takes both from the abundances instead (cooling/gas_opacity.h).
// ─────────────────────────────────────────────────────────────────────────────
inline void cnt_cool(double nH, double T_K, double T_rad, double esc_cnt,
                     double mH, double& k_gas, double& Lambda_gas,
                     double& Lambda_cnt) {
  constexpr double m_p = phys::m_p;
  constexpr double sigma_B =
      phys::sigma_B;  // Stefan-Boltzmann [erg cm^-2 s^-1 K^-4]

  double rho = nH * (mH * m_p);
  k_gas = detail::eval_opacity(T_K, rho);

  Lambda_gas = 4.0 * sigma_B *
               (T_K * T_K * T_K * T_K - T_rad * T_rad * T_rad * T_rad) * k_gas *
               esc_cnt;
  Lambda_cnt = Lambda_gas;
}

// ─────────────────────────────────────────────────────────────────────────────
// cnt_thin_abund — optically thin gas continuum emission at the cell's abundances
//   (ChemParams::cont_emission = ContEmission::abundances).
//
//   Matsukoba, Takahashi, Sugimura & Omukai (2019, MNRAS 484, 2605),
//   Appendix A1: every process is A + B -> C (+ D) + photon, and
//     Lambda_i,thin = (4 pi / rho) f_i(T) n(A) n(B)                        (eq. A3)
//     log10 f_i(T) = a0 + a1 lgT + a2 lgT^2 + a3 lgT^3 + a4 lgT^4,  lgT = log10(T/K)
//                                                                (eq. A4, Table A2)
//   [f_i] = erg cm^3 s^-1 sr^-1 (f_i = int eta_nu dnu / (n(A) n(B)), eta_nu per
//   steradian, eqs. A1-A2), so 4 pi f n n / rho is erg g^-1 s^-1.
//   Processes and pairs n(A) n(B) (Table A1, reverses of absorption 1-6):
//     H  free-bound   H+ + e -> H + ph          n(H+) n(e)
//     H- free-bound   H + e  -> H- + ph         n(H)  n(e)
//     H- free-free    H + e  -> H + e + ph      n(H)  n(e)
//     H  free-free    H+ + e -> H+ + e + ph     n(H+) n(e)
//     H2-H2 CIE       H2 + H2 -> H2 + H2 + ph   n(H2) n(H2)
//     H2-He CIE       H2 + He -> H2 + He + ph   n(H2) n(He)
//   H- free-free and the two CIE terms do not use eq. A4: their absorption coefficients
//   (John 1988; HITRAN CIA) are net of stimulated emission, so Kirchhoff's law gives
//     f_i(T) = int B_nu alpha_i dnu = (sigma T^4 / pi) <alpha_i>_Planck,
//   with the Planck means of cooling/gas_opacity.h, i.e. of the depth.
//   The other three fits hold for 500 K < T < 2e4 K, "generally
//   within a few percent". Outside that range log10 f is continued linearly in lgT
//   with the fit's slope at the nearer edge (a power law in T, continuous with its
//   first derivative), so that a solve crossing an edge sees no jump.
//   H free-bound below nH = kChemHeatNetNH (1e13 cm^-3): the chemistry heat
//   (solve/chemreact.h, the nH < 1e13 branches) charges 13.6 eV per ionization and
//   returns nothing on net case-B recombination, i.e. it already removes the binding energy
//   that the free-bound photons carry. There the term is replaced by the kinetic energy
//   of the recombining electrons alone, the case-B recombination cooling of Hui & Gnedin
//   (1997, MNRAS 292, 27, App. A):
//     Lambda_rec = 3.435e-30 T l^1.970 / [1 + (l / 2.250)^0.376]^3.720  erg cm^3 s^-1,
//     l = 2 * 157807 K / T,      Lambda = Lambda_rec n(H+) n(e) / rho.
//   At and above kChemHeatNetNH the chemistry heat counts net ionizations, the
//   recombination energy is returned to the gas, and the full M19 term is used.
// ─────────────────────────────────────────────────────────────────────────────
// Density [cm^-3] below which the chemistry heat (solve/chemreact.h) does not return the
// recombination energy; must match the nH < 1.0e13 branches there.
inline constexpr double kChemHeatNetNH = 1.0e13;

struct CntThinAbund {
  // Specific emission of each process [erg g^-1 s^-1]
  double H_fb = 0.0, Hm_fb = 0.0, Hm_ff = 0.0, H_ff = 0.0, H2H2 = 0.0,
         H2He = 0.0;
  double total() const { return H_fb + Hm_fb + Hm_ff + H_ff + H2H2 + H2He; }
};

namespace detail {
// log10 f(T) of Matsukoba et al. (2019) eq. (A4) with coefficients a[0..4], inside
// [lg_lo, lg_hi]; outside, the tangent of the fit at the nearer edge (in lgT).
inline double m19_log10_f(const std::array<double, 5>& a, double lgT,
                          double lg_lo, double lg_hi) {
  const double x = std::min(std::max(lgT, lg_lo), lg_hi);
  const double p = a[0] + x * (a[1] + x * (a[2] + x * (a[3] + x * a[4])));
  const double dp = a[1] + x * (2.0 * a[2] + x * (3.0 * a[3] + x * 4.0 * a[4]));
  return p + dp * (lgT - x);
}
}  // namespace detail

// The factors of cnt_thin_abund that depend on T alone: f_i(T) [erg cm^3 s^-1 sr^-1], and
// for H_fb below kChemHeatNetNH (rec) Lambda_rec(T) [erg cm^3 s^-1].
struct CntThinFactors {
  double H_fb, Hm_fb, Hm_ff, H_ff, H2H2, H2He;
};

namespace detail {
inline CntThinFactors cnt_thin_factors_eval(double T_K, bool rec) {
  // Table A2 of Matsukoba et al. (2019): a0..a4 of log10 f_i [erg cm^3 s^-1 sr^-1]
  static constexpr std::array<double, 5> a_H_fb = {-22.410, -0.51833, 2.3058e-3,
                                                   0.0, 0.0};
  static constexpr std::array<double, 5> a_Hm_fb = {-31.211, 1.1678, -3.0473e-2,
                                                    0.0, 0.0};
  static constexpr std::array<double, 5> a_H_ff = {-28.030, 0.54235, -5.3291e-3,
                                                   0.0, 0.0};
  // Fitted ranges: log10(500), log10(2e4)
  static const double lg500 = std::log10(500.0);
  static const double lg2e4 = std::log10(2.0e4);

  const double lgT = std::log10(T_K);
  auto f = [lgT](const std::array<double, 5>& a, double lo) {
    return std::pow(10.0, m19_log10_f(a, lgT, lo, lg2e4));
  };
  CntThinFactors r;
  if (rec) {
    const double l = 2.0 * 157807.0 / T_K;
    r.H_fb = 3.435e-30 * T_K * std::pow(l, 1.970) /
             std::pow(1.0 + std::pow(l / 2.250, 0.376), 3.720);
  } else {
    r.H_fb = f(a_H_fb, lg500);
  }
  r.Hm_fb = f(a_Hm_fb, lg500);
  // int B_nu dnu times the Planck means per pair [cm^5] of gas_planck_means, whose
  // coefficients already include stimulated emission.
  namespace d = gas_opacity_detail;
  const auto planck = d::eval_functions_of_T(T_K, d::kPHmff, d::kPHHe + 1);
  const double B = (phys::sigma_B / phys::pi) * T_K * T_K * T_K * T_K;
  r.Hm_ff = B * planck[d::kPHmff];
  r.H_ff = f(a_H_ff, lg500);
  r.H2H2 = B * planck[d::kPHH];
  r.H2He = B * planck[d::kPHHe];
  return r;
}
}  // namespace detail

// cnt_thin_factors_eval keeping its last results per thread, defined out of line in
// cooling/cooling_memo.cc as h2_cooling_coeffs is.
CntThinFactors cnt_thin_factors(double T_K, bool rec);

template <class Sp, int N_sp>
CntThinAbund cnt_thin_abund(const std::array<double, N_sp>& y, double nH,
                            double T_K, double mH) {
  constexpr double four_pi = 4.0 * phys::pi;
  const double rho = nH * (mH * phys::m_p);  // [g cm^-3]
  // Number densities [cm^-3]
  const double n_H = y[Sp::H] * nH, n_Hp = y[Sp::Hp] * nH, n_e = y[Sp::e] * nH;
  const double n_H2 = y[Sp::H2] * nH, n_He = y[Sp::He] * nH;
  // 4 pi / rho [sr cm^3 g^-1]: times f [erg cm^3 s^-1 sr^-1] n n [cm^-6]
  const double c = four_pi / rho;
  const bool rec = nH < kChemHeatNetNH;
  const CntThinFactors f = cnt_thin_factors(T_K, rec);
  CntThinAbund r;
  if (rec) {
    r.H_fb = f.H_fb * n_Hp * n_e / rho;  // [erg g^-1 s^-1]
  } else {
    r.H_fb = c * f.H_fb * n_Hp * n_e;
  }
  r.Hm_fb = c * f.Hm_fb * n_H * n_e;
  r.Hm_ff = c * f.Hm_ff * n_H * n_e;
  r.H_ff = c * f.H_ff * n_Hp * n_e;
  r.H2H2 = c * f.H2H2 * n_H2 * n_H2;
  r.H2He = c * f.H2He * n_H2 * n_He;
  return r;
}

// cnt_cool_abund — gas continuum cooling from cnt_thin_abund.
//   k_eff = Lambda_thin / (4 sigma_B T^4) [cm^2 g^-1] is the Planck-mean absorption
//   coefficient that gives the thin emission by Kirchhoff's law at the gas
//   temperature, and the CMB is subtracted with it as in cnt_cool:
//     Lambda_gas = 4 sigma_B (T^4 - T_rad^4) k_eff esc_cnt
//                = Lambda_thin (1 - T_rad^4 / T^4) esc_cnt      [erg g^-1 s^-1].
//   esc_cnt is the caller's escape fraction (the depth of the LTE table's kappa_gas).
template <class Sp, int N_sp>
void cnt_cool_abund(const std::array<double, N_sp>& y, double nH, double T_K,
                    double T_rad, double esc_cnt, double mH, double& k_eff,
                    double& Lambda_gas, double& Lambda_cnt) {
  constexpr double sigma_B = phys::sigma_B;  // [erg cm^-2 s^-1 K^-4]
  const double T4 = T_K * T_K * T_K * T_K;
  const double thin = cnt_thin_abund<Sp, N_sp>(y, nH, T_K, mH).total();
  k_eff = thin / (4.0 * sigma_B * T4);
  Lambda_gas = 4.0 * sigma_B * (T4 - T_rad * T_rad * T_rad * T_rad) * k_eff *
               esc_cnt;
  Lambda_cnt = Lambda_gas;
}

}  // namespace arche
