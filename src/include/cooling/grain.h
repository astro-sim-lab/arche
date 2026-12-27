// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// grain.h — Dust grain physics for metal_grain chemistry
//
// Provides grain temperature, Planck-mean opacity, grain volume, vaporisation
// temperature, and photoelectric heating (grtemp, kp_gr, vol_gr, vaptemp,
// phelectr).
//
// All functions operate in CGS.
// ---------------------------------------------------------------------------
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "core/exact_memo.h"
#include "core/exp_range.h"
#include "core/state.h"

namespace arche {

// ---------------------------------------------------------------------------
// GrainState — grain temperature passed between the continuum and the rate kernel.
// Kept outside ChemState to avoid mixing kernel-internal vs app-layer state.
// ---------------------------------------------------------------------------
struct GrainState {
  // NaN default to make missing caller initialization visible at runtime.
  double T_gr_K =
      std::numeric_limits<double>::quiet_NaN();  // grain temperature [K]
  double k_gr = 0.0;     // Z-weighted Planck opacity per gram of gas [cm^2/g]
  double vol_gr0 = 0.0;  // vol_gr at T_gr→0 (reference, set at init)
};

namespace detail {

// ---------------------------------------------------------------------------
// vaptemp — density-interpolated vaporization temperatures
// Pollack et al. 1994, ApJ 421, 615, Table 3 (p. 622); 8-point log-density
// table.
//
// Note on the two regimes of Table 3.  The table lists two rows for water ice
// and for each organic, one per regime:
//   water ice        c) molecular cloud cores, ice = 11 % of available O
//                    d) accretion disks,       ice = 52 % of available O
//   refractory org.  f) cloud cores (3e6 s):  575 K   g) disks (1e14 s): 425 K
//   volatile org.    f) cloud cores (3e6 s):  375 K   g) disks (1e14 s): 275 K
// This table takes the disk rows throughout (109..244 K, 425 K, 275 K), while
// the component coefficients of vol_gr come from the molecular-cloud column of
// Table 2 (p. 621).  For water ice this is not self-consistent: the
// temperature is the one derived for 52 % of the O in ice, the mass is the one
// for 11 %.  Switching rows would move the ice sublimation point and hence the
// trajectory, so it is a modelling choice and is not made here.
// ---------------------------------------------------------------------------
inline void vaptemp(double rho_in, double& T_ice, double& T_vo, double& T_ro,
                    double& T_tr, double& T_ir, double& T_pyr, double& T_ol) {
  // log-spaced density nodes [g/cm^3]
  static constexpr double ro[8] = {1.0e-18, 1.0e-16, 1.0e-14, 1.0e-12,
                                   1.0e-10, 1.0e-08, 1.0e-06, 1.0e-04};
  // tt[col][row]: 4 columns = (water ice, metallic iron, orthopyroxene,
  // olivine) 8 rows = density nodes
  static constexpr double tt[4][8] = {
      // Water ice evaporation temperature
      {1.090e2, 1.180e2, 1.290e2, 1.430e2, 1.590e2, 1.800e2, 2.070e2, 2.440e2},
      // Metallic iron
      {8.350e2, 9.080e2, 9.940e2, 1.100e3, 1.230e3, 1.395e3, 1.612e3, 1.908e3},
      // Orthopyroxene.  The first node is 920 K in Pollack et al. 1994,
      // Table 3 (p. 622); it was 902 K here (digits transposed).  The other
      // seven nodes match the table.
      // Check: T_opx / T_ol is a smooth monotone sequence in density with 920
      // K; 902 K breaks the monotonicity.
      {9.200e2, 9.800e2, 1.049e3, 1.129e3, 1.222e3, 1.331e3, 1.462e3, 1.621e3},
      // Olivine
      {9.290e2, 9.970e2, 1.076e3, 1.168e3, 1.277e3, 1.408e3, 1.570e3, 1.774e3}};

  // Interpolation in log10(rho) space (nodes are log-spaced: 1e-18..1e-4, step
  // 2 dex)
  auto interp = [&](const double* tab) -> double {
    if (rho_in <= ro[0]) return tab[0];
    if (rho_in >= ro[7]) return tab[7];
    double lr = std::log10(rho_in);
    for (int j = 0; j < 7; ++j) {
      double lr_j = -18.0 + 2.0 * j;
      double lr_j1 = lr_j + 2.0;
      if (lr >= lr_j && lr <= lr_j1) {
        double frac = (lr - lr_j) / 2.0;
        return tab[j] + frac * (tab[j + 1] - tab[j]);
      }
    }
    return tab[7];
  };

  // The last densities' results are kept per thread (core/exact_memo.h): the grain
  // temperature solve and the rate coefficients ask for the same density many times,
  // and a kept result is exactly what the interpolation returns.
  thread_local ExactMemo<1, 4, 2> memo;
  std::array<double, 4> v;
  if (!memo.find({rho_in}, v)) {
    v = {interp(tt[0]), interp(tt[1]), interp(tt[2]), interp(tt[3])};
    memo.insert({rho_in}, v);
  }
  T_ice = v[0];
  T_ir = v[1];
  T_pyr = v[2];
  T_ol = v[3];
  // Fixed values (Pollack et al. 1994)
  T_vo = 275.0;
  T_ro = 425.0;
  T_tr = 680.0;
}

// ---------------------------------------------------------------------------
// Evaporation steps of kp_gr and vol_gr.
//
// evap_step(T, T_v) = 0.5 (tanh(40 (1 - T/T_v)) + 1), written as
// 1 / (1 + exp(80 (T/T_v - 1))), which equals it and does not cancel where
// tanh -> -1 (T > 1.48 T_v): there 0.5 (tanh + 1) is a few multiples of 2^-55 or 0,
// set by the rounding of tanh, and a root solve on kp_gr or vol_gr meets those jumps.
// ---------------------------------------------------------------------------
// Above kExpInfAbove the exponential is +inf and the step 0 (core/exp_range.h).
inline double evap_step(double T, double Tv) {
  const double x = 80.0 * (T / Tv - 1.0);
  return x > kExpInfAbove ? 0.0 : 1.0 / (1.0 + std::exp(x));
}

// vol_gr at T -> 0 (every step is 1) [cm^3/g].
inline constexpr double kVolGr0 =
    (0.78e-4 - 0.46e-4) + 7.19e-4 + 2.16e-4 + 1.18e-4 + 23.53e-4 + 6.02e-4 +
    12.93e-4;
// Grain volume relative to kVolGr0 below which the dust has evaporated: kp_gr and
// vol_gr are 0 there, and the grain species are removed (solve/grain_evaporation.h).
// The tanh form reached 0 at a relative volume of 8.1e-19 (the last nonzero value of
// its steps), so this keeps the point of complete evaporation within ~20 K of it.
inline constexpr double kDustGone = 1.0e-18;

// The evaporation steps evap_step(T, T_v) at one temperature T [K], one for each
// vaporization temperature of vaptemp.
struct EvapSteps {
  double ice, vo, ro, tr, ir, pyr, ol;
};

// The evaporation steps at the density rho [g/cm^3] and the temperature T [K].  kp_gr
// and vol_gr take them at the same point (the grain temperature solve evaluates both
// at each trial temperature), so the last results are kept per thread, keyed by the
// bits of (rho, T); a kept result is exactly what the computation returns.
inline EvapSteps evap_steps(double rho, double T) {
  thread_local ExactMemo<2, 7, 4> memo;
  std::array<double, 7> s;
  if (!memo.find({rho, T}, s)) {
    double T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol;
    vaptemp(rho, T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol);
    s = {evap_step(T, T_ice), evap_step(T, T_vo),  evap_step(T, T_ro),
         evap_step(T, T_tr),  evap_step(T, T_ir),  evap_step(T, T_pyr),
         evap_step(T, T_ol)};
    memo.insert({rho, T}, s);
  }
  return {s[0], s[1], s[2], s[3], s[4], s[5], s[6]};
}

// The sum of the evaporation steps of vol_gr [cm^3/g], without the cut at kDustGone.
inline double vol_gr_steps(const EvapSteps& s) {
  return (0.78e-4 - 0.46e-4 * s.tr) * s.ir + 7.19e-4 * s.ol + 2.16e-4 * s.pyr +
         1.18e-4 * s.tr + 23.53e-4 * s.ro + 6.02e-4 * s.vo + 12.93e-4 * s.ice;
}

// Mean bulk density of the dust [g/cm^3]: its mass over its volume, with the terms
// of vol_gr_steps weighted by the bulk densities of Semenov et al. (2003, A&A 410,
// 611, Table 1, after Pollack et al. 1994): metallic iron 7.87, olivine 3.49,
// orthopyroxene 3.40, troilite 4.83, refractory organics 1.50, volatile organics
// 1.00 and water ice 0.92.  With every component the dust mass is 9.39e-3 per gram
// of gas (Nakauchi et al. 2021, Sect. 2: 9.4e-3) and the density 1.76; it rises to
// 2.03 without the ice and to 3.75 and 3.81 without the organics and the troilite.
// The iron that troilite leaves (the 0.46e-4 of the iron term) is the iron of the
// troilite: 1.18e-4 x 4.83 x 55.85 / 87.91 / 7.87 = 0.46e-4.
// The volume must be positive (vol_gr_steps(s) > 0).
inline double grain_bulk_density(const EvapSteps& s) {
  const double v_ir = (0.78e-4 - 0.46e-4 * s.tr) * s.ir;
  const double mass = 7.87 * v_ir + 3.49 * (7.19e-4 * s.ol) +
                      3.40 * (2.16e-4 * s.pyr) + 4.83 * (1.18e-4 * s.tr) +
                      1.50 * (23.53e-4 * s.ro) + 1.00 * (6.02e-4 * s.vo) +
                      0.92 * (12.93e-4 * s.ice);
  return mass / vol_gr_steps(s);
}

// Lower end of the temperatures of Semenov et al. (2003, A&A 410, 611: 5 K to 1e4 K) [K].
inline constexpr double kKpGrTmin = 5.0;

// ---------------------------------------------------------------------------
// kp_gr — Planck mean mass absorption coefficient [cm^2/g] for solar-Z dust
// Semenov et al. 2003; 5 polynomial segments joined by the evaporation steps.
//
// Below kKpGrTmin: kp_gr(rho, 5 K) (T / 5 K)^2.  An absorption coefficient
// kappa_nu proportional to nu^beta has a Planck mean proportional to T^beta; for
// grains small against the wavelength the absorption cross section is
// proportional to nu Im[(eps - 1) / (eps + 2)], and Im eps proportional to nu at
// low frequency gives beta = 2.  The lowest polynomial, continued below 5 K, lies
// 0.148 dex below this at 2.725 K and is negative below 1.21 K.  kp_gr is
// continuous at 5 K; its d ln kp / d ln T falls there from 2.34 to 2.
// ---------------------------------------------------------------------------
inline double kp_gr(double rho, double T_in) {
  if (T_in < kKpGrTmin) {
    const double r = T_in / kKpGrTmin;
    return kp_gr(rho, kKpGrTmin) * (r * r);
  }
  // eP[seg][coeff] — 5 temperature segments, degree-5 polynomial
  // Coefficients ordered eP[seg][0..5] = a0..a5 (ascending T power)
  static constexpr double eP[5][6] = {
      // Region 1 (lowest T — below water-ice evap)
      {-0.664969066656727e-10, 0.427373694560880e-07, -0.108371821805323e-04,
       0.130732588474620e-02, -0.191556936842122e-02, 0.423062838413742e-03},
      // Region 2
      {-0.371134628305626e-11, 0.472321713029246e-08, -0.210704968520099e-05,
       0.311604311624702e-03, 0.302186734201724e-01, -0.173587657890234e+01},
      // Region 3
      {0.233228177925061e-12, -0.681138400996940e-09, 0.784339065020565e-06,
       -0.436299138970822e-03, 0.120954274022502e+00, -0.638046050114383e+01},
      // Region 4
      {0.115933380913977e-12, -0.349467552126090e-09, 0.417313950448598e-06,
       -0.240971082612604e-03, 0.664915248499724e-01, -0.345042341508906e+01},
      // Region 5 (highest T)
      {-0.503398974713655e-15, 0.417753047583439e-11, -0.140583908595144e-07,
       0.238329845360675e-04, -0.166789974601131e-01, 0.667823366719512e+01}};

  double T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol;
  vaptemp(rho, T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol);

  double Tv[5];
  Tv[0] = T_ice;
  Tv[1] = T_vo;
  Tv[2] = T_ro;
  Tv[3] = T_tr;
  double tmax1 = std::max(T_ir, T_pyr);
  double tmax2 = std::max(T_pyr, T_ol);
  Tv[4] = std::min(tmax1, tmax2);

  // Evaluate each polynomial at T_in
  double k_rxn[5];
  for (int s = 0; s < 5; ++s) {
    k_rxn[s] =
        ((((eP[s][0] * T_in + eP[s][1]) * T_in + eP[s][2]) * T_in + eP[s][3]) *
             T_in +
         eP[s][4]) *
            T_in +
        eP[s][5];
  }

  // The dust has evaporated: no opacity.
  const EvapSteps st = evap_steps(rho, T_in);
  if (vol_gr_steps(st) < kDustGone * kVolGr0) return 0.0;
  // Blend with the evaporation steps at the vaporization temperatures Tv (Tv[4] is
  // one of T_ir, T_pyr and T_ol).
  const double step4 = Tv[4] == T_ir ? st.ir : Tv[4] == T_pyr ? st.pyr : st.ol;

  return (k_rxn[0] - k_rxn[1]) * st.ice + (k_rxn[1] - k_rxn[2]) * st.vo +
         (k_rxn[2] - k_rxn[3]) * st.ro + (k_rxn[3] - k_rxn[4]) * st.tr +
         k_rxn[4] * step4;
}

// ---------------------------------------------------------------------------
// vol_gr — grain volume per unit mass of gas [cm^3/g] at solar metallicity
// ---------------------------------------------------------------------------
inline double vol_gr(double rho, double T_K) {
  const double v = vol_gr_steps(evap_steps(rho, T_K));
  return v < kDustGone * kVolGr0 ? 0.0 : v;  // 0: the dust has evaporated
}

// ---------------------------------------------------------------------------
// gas_grain_transfer — collisional energy transfer from the gas at T_gas to grains at
// Td, divided by 4 sigma_SB n_H, at solar metallicity (Hollenbach & McKee 1979 in the
// form of Omukai 2000, eq. 19):
//   H_gr / (4 sigma_SB n_H) = 4.9e-2 vol_gr(rho, Td) sqrt(T_gas / 1e3 K)
//                             * (1 - 0.8 exp(-75 K / T_gas)) * (T_gas - Td),
// with 4 sigma_SB * 4.9e-2 = 1.11e-5.  Positive when the gas heats the grains.  The
// grain balance of grtemp / grtemp_consistent and the gas heating where their upper
// bound applies (cooling/cooling_grain.h) both use it.  vol_gr is per gram of gas of
// the reference composition: the balance needs no conversion (the dust amount
// cancels), the gas heating per gram of the cell's gas takes dust_per_gram_factor
// (grain_term).
// ---------------------------------------------------------------------------
inline double gas_grain_transfer(double rho, double T_gas, double Td) {
  return 4.9e-2 * vol_gr(rho, Td) * std::sqrt(T_gas * 1.0e-3) *
         (1.0 - 0.8 * std::exp(-75.0 / T_gas)) * (T_gas - Td);
}

}  // namespace detail

// ---------------------------------------------------------------------------
// dust_per_gram_factor — from the per-gram dust tables to the cell's gas
//
// kp_gr and vol_gr (and the application's MRN normalisation, mrn_norm_zsun) are
// per gram of gas of the reference composition, whose mass per H nucleus is
// kMassPerHConstant m_p.  Z_metal fixes the dust per H nucleus (the same basis as
// the metals, Z_metal times the solar X/H), so the amount per gram of a gas with
// m_H = mH m_p is the table's times kMassPerHConstant / mH.  With
// MassPerH::Constant, mH is kMassPerHConstant itself and the factor is exactly 1.0.
// Where the dust amount cancels (the grain-temperature balance between emission
// and gas-dust exchange, the evaporation ratios vol_gr(rho, T) / vol_gr(rho, 0))
// no factor is needed.
// ---------------------------------------------------------------------------
inline double dust_per_gram_factor(double mH) { return kMassPerHConstant / mH; }

// ---------------------------------------------------------------------------
// grtemp — solve for grain temperature by bisection
//
// Solves func(T_gr) = 0 where:
//   func(Td) = kp_gr(rho,Td)*Td^4*esc_cnt
//            - nH * funcL(Td)
//            - kp_gr(rho,Td)*(T_gas^4*esc_fact + T_rad^4*exp(-tau))
//   funcL(Td) = 4.9e-2 * vol_gr(rho,Td) * sqrt(T_gas*1e-3)
//               * (1 - 0.8*exp(-75/T_gas)) * (T_gas - Td)
//
// The dust amount cancels from func (every term is per gram of dust), so the
// table values need no dust_per_gram_factor here; tau_cnt carries it.  The gas
// side of the collisional term (grain_term, cooling/cooling_grain.h) is per gram
// of gas and takes the factor.
//
// 4.9e-2 is C / (4 sigma_SB) with C = 1.1e-5 erg s^-1 K^-1, the gas-grain
// exchange of Omukai (2000, eq. 19, p. 811; printed 1.1e5, the units give 1e-5)
// after Hollenbach & McKee (1979, eq. 3.25, p. 568): n_H n_gr sigma_gr v_p f
// (2kT - 2kT_gr).  The gas mixture enters only through f, the accommodation
// averaged over H, H2 and He (Burke & Hollenbach 1983, eq. 9, p. 230, with
// n_He = 0.1 n_H); [1 - 0.8 exp(-75/T)] follows its atomic-H values.  The
// sources give f for the mixture only, not per species, so the coefficient
// keeps that mixture with either MassPerH choice: it follows neither y_He nor
// the H2 fraction of the cell.
//
// On entry:  T_gr is the initial guess (updated in-place).  mH is m_H / m_p
//            (ChemParams::mass_factor_per_h_nucleus); rho = mH m_p nH.
// On exit:   T_gr = solution, clamped to T_gr <= max(T_gas, T_rad).  The bound is
//            T_gas when T_gas >= T_rad.  Where T_gas < T_rad the balance is
//            warmed by the radiation field (and cooled by the collisional
//            transfer); at small tau its root lies in (T_gas, T_rad], and a bound
//            at T_gas would cut it.  Where the balance has its root above the
//            bound (tau large), T_gr is the bound, which does not satisfy the
//            balance; for T_gas < T_rad the gas then takes its grain term from the
//            collisional transfer instead of the radiative form (cnt_cool_metal).
// ---------------------------------------------------------------------------
inline void grtemp(double nH, double T_gas, double tau_cnt, double esc_cnt,
                   double esc_fact, double T_rad, double mH, double& T_gr) {
  constexpr double m_p = phys::m_p;
  const double rho = mH * m_p * nH;
  const double T_hi = std::max(T_gas, T_rad);  // upper bound of T_gr [K]

  auto funcL = [&](double Td) {
    return detail::gas_grain_transfer(rho, T_gas, Td);
  };
  auto func = [&](double Td) {
    double kp = detail::kp_gr(rho, Td);
    return kp * std::pow(Td, 4.0) * esc_cnt - nH * funcL(Td) -
           kp * (std::pow(T_gas, 4.0) * esc_fact +
                 std::pow(T_rad, 4.0) * std::exp(-tau_cnt));
  };

  double f0 = func(T_gr);
  if (f0 == 0.0) {
    // func vanishes identically once the dust has evaporated (kp = vol_gr = 0):
    // T_gr = T_gas. Otherwise the guess is itself a root (a previous call's result
    // passed back in) and is kept.
    const bool evaporated =
        detail::kp_gr(rho, T_gr) == 0.0 && detail::vol_gr(rho, T_gr) == 0.0;
    T_gr = evaporated ? T_gas : std::min(T_gr, T_hi);
    return;
  }

  double x_l = T_gr, x_u = T_gr;
  if (f0 > 0.0) {
    for (int i = 0; i < 1000; ++i) {
      x_l *= 0.99;
      if (func(x_l) <= 0.0) break;
    }
  } else {
    // func = 0 where the dust has evaporated: the root is where it is gone.
    for (int i = 0; i < 1000; ++i) {
      x_u *= 1.01;
      if (func(x_u) >= 0.0) break;
    }
  }

  double fmid = func(x_l);
  double f = func(x_u);
  if (f == 0.0) {
    T_gr = std::min(x_u, T_hi);
    return;
  }
  if (fmid == 0.0) {
    T_gr = std::min(x_l, T_hi);
    return;
  }
  if (f * fmid >= 0.0) {
    // bracketing failed — return initial guess
    T_gr = std::min(T_gr, T_hi);
    return;
  }

  double dx;
  if (f < 0.0) {
    T_gr = x_u;
    dx = x_l - x_u;
  } else {
    T_gr = x_l;
    dx = x_u - x_l;
  }

  for (int j = 0; j < 100; ++j) {
    dx *= 0.5;
    double xmid = T_gr + dx;
    double fm = func(xmid);
    if (fm <= 0.0) T_gr = xmid;
    if (T_gr != 0.0) {
      if (std::abs(dx / T_gr) < 1.0e-12 || fm == 0.0) break;
    } else {
      if (fm == 0.0) break;
    }
  }
  T_gr = std::min(T_gr, T_hi);
}

// ---------------------------------------------------------------------------
// grtemp_consistent — grtemp with the continuum optical depth solved together
//
// grtemp takes tau_cnt (and the escape fractions derived from it) as given. When the
// caller builds tau from the PREVIOUS step's grain opacity, the grain temperature and
// tau form a one-step lagged loop; where kp_gr(Td) is steep (Td ~ 400-430 K) its gain
// can exceed one in magnitude, and the pair then oscillates with period two. The
// fixed point of that loop is the root of ONE equation with tau written as a function
// of Td,
//   tau(Td) = (k_gas + Z_metal * kp_gr(rho, Td) * f) * column,
//   f = dust_per_gram_factor(mH),
//   esc_cnt = tau > 1 ? 1/tau^2 : 1,  esc_fact = 1 - exp(-tau),
// which this function brackets by the same multiplicative search as grtemp and then
// solves by Illinois false position to the bracket width grtemp's bisection stops at
// (1e-12 relative), returning the end of the bracket on the same side (func <= 0). It
// is a separate copy (not grtemp with a callable tau), so grtemp itself and every result
// of the lagged path are unchanged.
//
// For T_gas > T_rad, func(T_gas) = kp [T_gas^4 (beta - esc_fact) - T_rad^4 exp(-tau)];
// where beta < esc_fact (tau > 1.197 with beta = min(1, tau^-2)) it is negative, the
// root lies above T_gas and T_gr is the bound T_gas.  For
// T_gas < T_rad, func(T_rad) >= 0 where beta T_rad^4 >= exp(-tau) T_rad^4 +
// (1 - exp(-tau)) T_gas^4 (always for tau <= 1, where beta = 1), and the root is
// <= T_rad (above T_gas where the field warms the grains).  For tau > 1 (beta < 1) the
// root lies above T_rad once T_gas is close enough to T_rad (as T_gas -> T_rad,
// func(T_rad) -> kp T_rad^4 (beta - 1) < 0); further from T_rad it needs a larger tau
// (in the tests with T_rad = 57.2 K: tau >= 3 for T_gas = 30, 50 K and n_H <= 1e8
// cm^-3, tau = 100 for T_gas = 10 K).  There T_gr is the bound T_rad, which does not
// satisfy the balance, and the gas takes its grain term from the collisional transfer
// (cnt_cool_metal_consistent_solve).
//
// `balance` selects the root function (GrainBalance, core/state.h), with kp =
// kp_gr(rho, Td), beta = esc_cnt(tau(Td)), L the collisional transfer of grtemp:
//   TgasField    — func = kp Td^4 beta - nH L
//                         - kp (T_gas^4 esc_fact + T_rad^4 exp(-tau))
//                  (the function above);
//   Omukai2005   — func = kp Td^4 beta - nH L - kp T_rad^4 exp(-tau);
//   EmitterField — func = kp beta (Td^4 - T_rad^4) - nH L
//                         - kp (1 - beta) w_gas (T_gas^4 - Td^4),
//                  w_gas = k_gas / (k_gas + Z_metal kp f) (1 when both vanish): the
//                  field (1 - beta) S4 + beta T_rad^4 with S4 = w_gas T_gas^4 +
//                  (1 - w_gas) Td^4, written without the cancellation of the Td^4
//                  terms.
// The search, the bound and the returned depth are the same for the three.
// For T_gas > T_rad, func(T_gas) > 0 for Omukai2005 (tau^2 exp(-tau) < 1 where
// beta < 1) and for EmitterField, so their root lies below T_gas where the search
// starts below it; TgasField has none below T_gas where beta < esc_fact (above).
// For T_gas < T_rad, func(T_rad) >= 0 for Omukai2005 and EmitterField (beta >
// exp(-tau) where beta < 1), so they return a root <= T_rad; the bound T_rad
// without a root is the TgasField case described above.
//
// On entry:  T_gr is the initial guess.  k_gas is the gas opacity at T_gas [cm^2/g].
//            mH as in grtemp.
// On exit:   T_gr = solution bounded by max(T_gas, T_rad, upper_temperature);
//            tau_cnt/esc_cnt/esc_fact at that temperature.
// ---------------------------------------------------------------------------
struct GrainDepth {
  double tau, esc, fact;
};

namespace detail {

// The search of grtemp_consistent.  root(Td, kp, depth, nH_L) is the balance's root
// function, given kp_gr(rho, Td), the depth at it and nH * L(Td).
template <class Root>
inline void grtemp_consistent_search(double nH, double T_gas, double T_rad,
                                     double column, double k_gas,
                                     double Z_metal, double mH, double& T_gr,
                                     double& tau_cnt, double& esc_cnt,
                                     double& esc_fact, const Root& root,
                                     double upper_temperature = 0.0,
                                     double lower_temperature = 0.0) {
  constexpr double m_p = phys::m_p;
  const double rho = mH * m_p * nH;
  const double f_dust = dust_per_gram_factor(mH);
  const double T_hi = std::max(std::max(T_gas, T_rad), upper_temperature);

  auto depth_kp = [&](double kp) {
    GrainDepth d;
    d.tau = (k_gas + Z_metal * kp * f_dust) * column;
    d.esc = d.tau > 1.0 ? 1.0 / (d.tau * d.tau) : 1.0;
    d.fact =
        d.tau <= 1.0e-3 ? d.tau - 0.5 * d.tau * d.tau : 1.0 - exp_or_zero(-d.tau);
    return d;
  };
  auto funcL = [&](double Td) {
    return detail::gas_grain_transfer(rho, T_gas, Td);
  };
  auto func = [&](double Td) {
    const double kp = detail::kp_gr(rho, Td);
    return root(Td, kp, depth_kp(kp), nH * funcL(Td));
  };
  auto finish = [&]() {
    const GrainDepth d = depth_kp(detail::kp_gr(rho, T_gr));
    tau_cnt = d.tau;
    esc_cnt = d.esc;
    esc_fact = d.fact;
  };

  const double f0 = func(T_gr);
  if (f0 == 0.0) {
    // As in grtemp: T_gr = T_gas only when the dust has evaporated; otherwise the
    // guess is a root and is kept.
    const bool evaporated =
        detail::kp_gr(rho, T_gr) == 0.0 && detail::vol_gr(rho, T_gr) == 0.0;
    T_gr = evaporated ? T_gas : std::min(T_gr, T_hi);
    finish();
    return;
  }

  // Bracket by 1% steps away from the guess; the guess is the other end.
  double x_l = T_gr, x_u = T_gr, f_l = f0, f_u = f0;
  if (f0 > 0.0) {
    for (int i = 0; i < 1000; ++i) {
      x_l = std::max(x_l * 0.99, lower_temperature);
      f_l = func(x_l);
      if (f_l <= 0.0 || x_l <= lower_temperature) break;
    }
  } else {
    // func = 0 where the dust has evaporated: the root is where it is gone.
    for (int i = 0; i < 1000; ++i) {
      x_u *= 1.01;
      f_u = func(x_u);
      if (f_u >= 0.0) break;
    }
  }

  if (f_u == 0.0) {
    T_gr = std::min(x_u, T_hi);
    finish();
    return;
  }
  if (f_l == 0.0) {
    T_gr = std::min(x_l, T_hi);
    finish();
    return;
  }
  if (f_u * f_l >= 0.0) {
    // bracketing failed — return initial guess (as grtemp does)
    T_gr = std::min(T_gr, T_hi);
    finish();
    return;
  }
  // The root is above the bound: T_gr is the bound (as the clamp below would give).
  if (x_l >= T_hi) {
    T_gr = T_hi;
    finish();
    return;
  }

  // Illinois false position on [x_l, x_u]: func changes sign across it.
  double a = x_l, fa = f_l, b = x_u, fb = f_u;
  int side = 0;
  for (int j = 0; j < 200; ++j) {
    if (std::abs(b - a) < 1.0e-12 * std::max(std::abs(a), std::abs(b))) break;
    // The bracket lies above the bound: the clamp below gives T_hi whatever root
    // is left in it.
    if (std::min(a, b) >= T_hi) break;
    double c = (a * fb - b * fa) / (fb - fa);
    if (!(c > std::min(a, b) && c < std::max(a, b))) c = 0.5 * (a + b);
    const double fc = func(c);
    if (fc == 0.0) {
      a = b = c;
      fa = fb = 0.0;
      break;
    }
    if ((fc > 0.0) == (fb > 0.0)) {
      b = c;
      fb = fc;
      if (side == -1) fa *= 0.5;
      side = -1;
    } else {
      a = c;
      fa = fc;
      if (side == +1) fb *= 0.5;
      side = +1;
    }
  }
  T_gr = std::min(fa <= 0.0 ? a : b, T_hi);
  finish();
}

}  // namespace detail

inline void grtemp_consistent(double nH, double T_gas, double column,
                              double k_gas, double Z_metal, double T_rad,
                              double mH, GrainBalance balance, double& T_gr,
                              double& tau_cnt, double& esc_cnt,
                              double& esc_fact) {
  const double T_gas4 = std::pow(T_gas, 4.0);
  const double T_rad4 = std::pow(T_rad, 4.0);
  if (balance == GrainBalance::Omukai2005) {
    detail::grtemp_consistent_search(
        nH, T_gas, T_rad, column, k_gas, Z_metal, mH, T_gr, tau_cnt, esc_cnt,
        esc_fact,
        [&](double Td, double kp, const GrainDepth& d, double nH_L) {
          return kp * std::pow(Td, 4.0) * d.esc - nH_L -
                 kp * T_rad4 * std::exp(-d.tau);
        });
  } else if (balance == GrainBalance::EmitterField) {
    const double f_dust = dust_per_gram_factor(mH);
    detail::grtemp_consistent_search(
        nH, T_gas, T_rad, column, k_gas, Z_metal, mH, T_gr, tau_cnt, esc_cnt,
        esc_fact,
        [&](double Td, double kp, const GrainDepth& d, double nH_L) {
          const double k_d = kp * Z_metal * f_dust;
          const double k_sum = k_gas + k_d;
          const double w_gas = k_sum > 0.0 ? k_gas / k_sum : 1.0;
          const double Td4 = std::pow(Td, 4.0);
          return kp * d.esc * (Td4 - T_rad4) - nH_L -
                 kp * (1.0 - d.esc) * w_gas * (T_gas4 - Td4);
        });
  } else {
    detail::grtemp_consistent_search(
        nH, T_gas, T_rad, column, k_gas, Z_metal, mH, T_gr, tau_cnt, esc_cnt,
        esc_fact,
        [&](double Td, double kp, const GrainDepth& d, double nH_L) {
          return kp * std::pow(Td, 4.0) * d.esc - nH_L -
                 kp * (T_gas4 * d.fact + T_rad4 * std::exp(-d.tau));
        });
  }
}

// ---------------------------------------------------------------------------
// phelectr — photoelectric heating / cooling [erg/g/s]
// Bakes & Tielens 1994 fitting formula
//
// D   = vol_gr(rho,T_K) / vol_gr(rho,0) * Z_metal  (grain volume fraction)
// x   = G_0 * sqrt(T_K) / (y_e * nH)
// eps = epsilon efficiency
// mH  = m_H / m_p (rho = mH m_p nH; the rates per unit mass divide by mH)
// D is per H nucleus (the heating per H nucleus divided by m_H), so no
// dust_per_gram_factor.
// ---------------------------------------------------------------------------
inline void phelectr(double nH, double T_K, double y_e, double Z_metal,
                     double G_0, double A_v, double mH, double& Gam_pe,
                     double& Lambda_pe) {
  constexpr double m_p = phys::m_p;
  const double rho = mH * m_p * nH;

  // Grain volume fraction (relative to T→0 reference)
  double vol0 = detail::vol_gr(rho, 0.0);
  double D = (vol0 > 0.0) ? detail::vol_gr(rho, T_K) / vol0 * Z_metal : 0.0;

  double x = G_0 * std::sqrt(T_K) / (y_e * nH + 1.0e-30);
  double eps = 4.87e-2 / (1.0 + 4.0e-3 * std::pow(x, 0.73)) +
               3.65e-2 * std::pow(T_K * 1.0e-4, 0.7) / (1.0 + 2.0e-4 * x);

  double norm = 1.0 / mH;
  Gam_pe = 0.60 * eps * G_0 * std::exp(-1.8 * A_v) * D * norm;
  double beta = 0.735 / std::pow(T_K, 0.068);
  Lambda_pe = 2.78e-6 * std::pow(T_K, 0.944) * std::pow(x, beta) * (y_e * nH) *
              D * norm;
}

}  // namespace arche
