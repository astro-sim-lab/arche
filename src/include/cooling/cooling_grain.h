// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// cooling_grain.h — grain + gas continuum cooling for the metal_grain network
//
// Provides cnt_cool_metal(), extracted from CntCoolMetal() in
// src/apps/collapse_metal_grain/main.cc so that it can be called from
// chemistry.h's chem_full_step(), and the run-time names of GrainBalance
// (core/state.h), the choice of the grain energy balance.
//
// Energy bookkeeping of the two balances.  With kappa the grain Planck
// opacity per unit Z, beta = esc_cnt, tau = tau_cnt, L the collisional
// gas-to-grain transfer (grtemp, cooling/grain.h) and Z the grain amount
// (Z_metal dust_per_gram_factor(mH), per gram of the cell's gas),
// substituting the balance into the grain cooling
//     Lambda_gr = 4 sigma kappa Z (T_gr^4 - T_rad^4) beta
// gives, where the solve converged to a root without clamping it at its upper
// bound max(T_gas, T_rad) (= T_gas for T_gas >= T_rad; the clamps below are at T_gas),
//   TgasField  — Lambda_gr = 4 sigma Z [n_H L(T_gr)
//                  + kappa T_gas^4 (1 - exp(-tau))
//                  + kappa T_rad^4 (exp(-tau) - beta)];
//   Omukai2005 — Lambda_gr = 4 sigma Z [n_H L(T_gr)
//                  + kappa T_rad^4 (exp(-tau) - beta)].
// TgasField is the grain energy balance of Nakauchi, Omukai & Susa 2021
// (MNRAS 502, 3394, eq. 10).
// The first term is the heat the gas gives the grains by collisions.  The
// second term of TgasField is the radiation the grains absorb from a field at
// the gas temperature, and Lambda_gr removes it from the gas as well.  No
// term of the model supplies that field: the gas continuum emission is
// Lambda_gas, counted on its own, and the grains emit at T_gr.  TgasField
// therefore takes from the gas heat that nothing else in the model gives up.
// Omukai2005 drops the term, so that Lambda_gr is the collisional transfer
// plus the CMB remainder (the last term; it is not zero because the CMB
// heating carries exp(-tau) and the emission carries beta).
//
// Where beta < 1 - exp(-tau) (tau > 1.197 with beta = min(1, tau^-2), as
// grtemp_consistent sets it), TgasField has no root below T_gas and
// grtemp_consistent clamps T_gr at T_gas.  The decomposition above does not hold there:
// Lambda_gr = 4 sigma kappa Z (T_gas^4 - T_rad^4) beta, with kappa at T_gas.
// At T_gr = T_gas the Omukai2005 balance is kappa (T_gas^4 beta -
// T_rad^4 exp(-tau)), since L vanishes there; when T_gas > T_rad
// (exp(-tau) / beta)^(1/4), the usual case, that is positive and Omukai2005
// keeps T_gr below T_gas, approaching it as the collisional coupling grows
// (the two then differ only where that coupling is weak).  Otherwise
// grtemp_consistent clamps the Omukai2005 T_gr at T_gas too.  At small tau the absorbed
// term is small in absolute terms but can still exceed the collisional one.
//
// EmitterField, the balance whose field is made by what emits in the model
// (grtemp_consistent, cooling/grain.h).  kappa_d = kappa Z and kappa_g (the gas
// Planck opacity, at T_gas) are the absorption coefficients per unit gas
// mass, w_g = kappa_g / (kappa_g + kappa_d) = 1 - w_d and S4 = w_g T_gas^4 +
// w_d T_gr^4.  The field is (1 - beta) S4 + beta T_rad^4: gas and grains are
// treated as one grey radiating medium with source S4 and escape fraction
// beta.  Within that grey single-field approximation the gas loses, per unit
// gas mass and divided by 4 sigma, G_c = Z n_H L(T_gr) by collisions, the net
// radiative exchange with the grains (1 - beta) kappa_g kappa_d / (kappa_g +
// kappa_d) (T_gas^4 - T_gr^4), and its own net emission kappa_g [T_gas^4 -
// (1 - beta) S4 - beta T_rad^4] minus that exchange.  Substituting the
// balance, the two parts are exactly
//     Lambda_gr  = 4 sigma kappa_d (T_gr^4 - T_rad^4) beta,
//     Lambda_gas = 4 sigma kappa_g (T_gas^4 - T_rad^4) beta,
// the expressions below, at any tau (no CMB remainder): the escape fraction
// beta of the cooling and the reabsorbed fraction 1 - beta of the field are
// the same probability.  Conservation: the grains absorb kappa_d (1 - beta)
// w_g T_gas^4 <= (1 - beta) kappa_g T_gas^4 of the gas emission, never more
// than the gas emits; with TgasField they absorb kappa_d (1 - exp(-tau))
// T_gas^4, which exceeds the gas emission kappa_g T_gas^4 wherever
// kappa_d (1 - exp(-tau)) > kappa_g.  Omukai 2000 (eqs. 19-21) and Omukai et
// al. 2005 (eq. 5) are the limit w_g -> 0, T_rad -> 0 of EmitterField (the
// root functions differ by kappa (1 - beta) w_g (T_gas^4 - T_gr^4), zero at
// tau <= 1, and by the CMB weight, beta here against exp(-tau)).
// ---------------------------------------------------------------------------
#include <cmath>
#include <string>
#include <string_view>

#include "cooling/gas_opacity.h"
#include "cooling/grain.h"   // grtemp, detail::kp_gr
#include "core/species_index.h"  // abundance::to_lower_ascii
#include "kinetics/rates.h"  // detail::eval_opacity

namespace arche {

// Omukai2005 is implemented but disabled as a choice: its CMB remainder (above) heats
// the gas at T_gas = T_rad and at z >~ 10 can exceed the cooling of low-density gas.  To
// enable it, restore the lines commented out with "omukai2005 disabled" here, in
// api/arche_capi.h, lib/arche_capi.cc and run_collapse.sh.

// True for the enumerators that can be chosen; false for a value made by a cast.
inline constexpr bool grain_balance_valid(GrainBalance b) {
  switch (b) {
    case GrainBalance::TgasField:
    // case GrainBalance::Omukai2005:  // omukai2005 disabled
    case GrainBalance::EmitterField:
      return true;
    case GrainBalance::Omukai2005:  // remove when enabled
      break;
  }
  return false;
}

// Run-time name: tgas_field, omukai2005, emitter_field.
inline constexpr const char* grain_balance_name(GrainBalance b) {
  switch (b) {
    case GrainBalance::TgasField:
      return "tgas_field";
    case GrainBalance::Omukai2005:
      return "omukai2005";
    case GrainBalance::EmitterField:
      return "emitter_field";
  }
  return "invalid";
}

// All values that can be chosen, for parsing and messages.
inline constexpr GrainBalance kGrainBalanceAll[] = {
    GrainBalance::TgasField,
    // GrainBalance::Omukai2005,  // omukai2005 disabled
    GrainBalance::EmitterField};
inline constexpr const char* kGrainBalanceNames =
    // "tgas_field, omukai2005, emitter_field";  // omukai2005 disabled
    "tgas_field, emitter_field";

// One-line description with the sources (written to the HDF5 output).
inline constexpr const char* grain_balance_description(GrainBalance b) {
  switch (b) {
    case GrainBalance::TgasField:
      return "kappa T_gr^4 beta = n_H L(T_gr) + kappa [T_gas^4 (1 - "
             "exp(-tau)) + T_rad^4 exp(-tau)]: the grains also absorb a "
             "radiation field at the gas temperature";
    case GrainBalance::Omukai2005:
      return "kappa T_gr^4 beta = n_H L(T_gr) + kappa T_rad^4 exp(-tau): no "
             "radiation field at the gas temperature, as in Omukai 2000, ApJ "
             "534, 809, eqs. 19-21 and Omukai et al. 2005, ApJ 626, 627, "
             "eq. 5; unlike eq. 5, beta on the emission and exp(-tau) on the "
             "CMB heating are kept; grain cooling 4 sigma kappa Z (T_gr^4 - "
             "T_rad^4) beta unchanged";
    case GrainBalance::EmitterField:
      return "kappa T_gr^4 = n_H L(T_gr) + kappa [S4 (1 - beta) + T_rad^4 "
             "beta], S4 = (kappa_gas T_gas^4 + kappa_gr T_gr^4) / (kappa_gas "
             "+ kappa_gr): the field is made by the gas and the grains and "
             "diluted by the escape fraction beta of the cooling (grey "
             "opacities); grain cooling 4 sigma kappa Z (T_gr^4 - T_rad^4) "
             "beta unchanged";
  }
  return "invalid";
}

// Parse a run-time name (case-insensitive).  Returns false, leaving `out`
// unchanged, for anything else (the caller stops the run).
inline bool parse_grain_balance(std::string_view s, GrainBalance& out) {
  const std::string v = abundance::to_lower_ascii(s);
  for (const GrainBalance b : kGrainBalanceAll) {
    if (v == grain_balance_name(b)) {
      out = b;
      return true;
    }
  }
  return false;
}


// ---------------------------------------------------------------------------
// grain_term — the grain part of the gas energy equation [erg g^-1 s^-1], positive
// when it cools the gas.
//
// Where T_gr is the root of the grain balance, the grains radiate what they receive,
// and the term is the radiative form
//   Lambda_gr = 4 sigma_SB (T_gr^4 - T_rad^4) k_gr beta.
// Where T_gas < T_rad and the balance has its root above the bound T_gr <= T_rad
// (grtemp / grtemp_consistent return T_gr = T_rad), T_gr is not a root, and the
// radiative form (= 0 at T_gr = T_rad) is not what the gas exchanges with the grains.
// The gas then receives the collisional transfer from grains at T_gr = T_rad,
//   Lambda_gr = Z_metal H_gr(T_gas, T_gr) = 4 sigma_SB Z_metal n_H
//               * gas_grain_transfer(rho, T_gas, T_gr) * dust_per_gram_factor(mH)
//               (< 0: heats the gas),
// the gas side of the balance's collisional term (detail::gas_grain_transfer).  Its
// vol_gr is per gram of gas of the reference composition, so, like k_gr, the term per
// gram of the cell's gas takes dust_per_gram_factor(mH) (exactly 1.0 with
// MassPerH::Constant).  rho = n_H mH m_p.  For T_gas >= T_rad (bound T_gas) the
// radiative form is kept: there H_gr(T_gas, T_gas) = 0 would drop the optically thick
// grain cooling.  k_gr is per gram of the cell's gas (it carries the factor already).
// ---------------------------------------------------------------------------
inline double grain_term(double nH, double rho, double T_K, double T_rad,
                         double Z_metal, double mH, double T_gr_K, double k_gr,
                         double esc_cnt) {
  if (T_K < T_rad && T_gr_K >= T_rad)  // the bound T_rad applies
    return 4.0 * phys::sigma_B * Z_metal * nH *
           detail::gas_grain_transfer(rho, T_K, T_gr_K) *
           dust_per_gram_factor(mH);
  const double T_gr4 = T_gr_K * T_gr_K * T_gr_K * T_gr_K;
  const double T_r4 = T_rad * T_rad * T_rad * T_rad;
  return 4.0 * phys::sigma_B * (T_gr4 - T_r4) * k_gr * esc_cnt;
}

// ---------------------------------------------------------------------------
// cnt_cool_metal — bisection-solve for grain temperature, then compute
//                  grain + gas continuum cooling rates.
//
// On entry:
//   nH     — H number density [cm^-3]
//   T_K     — gas temperature [K]
//   T_rad   — CMB radiation temperature [K]
//   tau_cnt — continuum optical depth
//   esc_cnt — continuum escape fraction
//   Z_metal — metallicity [Z_sun]
//   T_gr_K  — grain temperature [K]  (initial guess / previous value)
//   mH      — m_H / m_p (ChemParams::mass_factor_per_h_nucleus): the tables are
//             read at rho = n_H mH m_p
//
// On exit (all output parameters):
//   T_gr_K    — updated grain temperature [K]
//   k_gr     — grain opacity per gram of the cell's gas [cm^2/g]:
//              kp_gr × Z_metal × dust_per_gram_factor(mH)
//   k_gas    — gas mean opacity of the table (detail::eval_opacity) [cm^2/g]
//   Lambda_gr  — grain cooling [erg g^-1 s^-1] (grain_term)
//   Lambda_gas — gas cooling   [erg g^-1 s^-1]
//   Lambda_cnt — total = grain + gas [erg g^-1 s^-1]
// ---------------------------------------------------------------------------
inline void cnt_cool_metal(double nH, double T_K, double T_rad, double tau_cnt,
                           double esc_cnt, double Z_metal, double mH,
                           double& T_gr_K, double& k_gr, double& k_gas,
                           double& Lambda_gr, double& Lambda_gas,
                           double& Lambda_cnt) {

  double esc_fact;
  if (tau_cnt <= 1.0e-3)
    esc_fact = tau_cnt - 0.5 * tau_cnt * tau_cnt;
  else
    esc_fact = 1.0 - std::exp(-tau_cnt);

  grtemp(nH, T_K, tau_cnt, esc_cnt, esc_fact, T_rad, mH, T_gr_K);

  double rho = nH * (mH * phys::m_p);
  k_gr = detail::kp_gr(rho, T_gr_K) * Z_metal * dust_per_gram_factor(mH);
  k_gas = detail::eval_opacity(T_K, rho);

  double T_r4 = T_rad * T_rad * T_rad * T_rad;
  double T_K4 = T_K * T_K * T_K * T_K;

  Lambda_gr =
      grain_term(nH, rho, T_K, T_rad, Z_metal, mH, T_gr_K, k_gr, esc_cnt);
  Lambda_gas = 4.0 * phys::sigma_B * (T_K4 - T_r4) * k_gas * esc_cnt;
  Lambda_cnt = Lambda_gr + Lambda_gas;
}

// ---------------------------------------------------------------------------
// cnt_cool_metal_consistent — cnt_cool_metal with tau_cnt/esc_cnt solved in-step
//
// Same outputs as cnt_cool_metal, but instead of taking tau_cnt/esc_cnt from the caller
// it takes the column mass rho*L [g cm^-2] and solves the grain temperature and the
// optical depth together (grtemp_consistent, with the energy balance `balance`; see the
// file header), returning the tau/esc it used.  The grain cooling has the same
// expression for every balance.
// ---------------------------------------------------------------------------
inline void cnt_cool_metal_consistent_solve(
    double nH, double T_K, double T_rad, double column, double Z_metal,
    double mH, GrainBalance balance, double& T_gr_K, double& k_gr,
    double& k_gas, double& Lambda_gr, double& Lambda_gas, double& Lambda_cnt,
    double& tau_cnt, double& esc_cnt) {
  double rho = nH * (mH * phys::m_p);
  k_gas = detail::eval_opacity(T_K, rho);
  double esc_fact = 0.0;
  grtemp_consistent(nH, T_K, column, k_gas, Z_metal, T_rad, mH, balance,
                    T_gr_K, tau_cnt, esc_cnt, esc_fact);
  k_gr = detail::kp_gr(rho, T_gr_K) * Z_metal * dust_per_gram_factor(mH);

  double T_r4 = T_rad * T_rad * T_rad * T_rad;
  double T_K4 = T_K * T_K * T_K * T_K;

  Lambda_gr =
      grain_term(nH, rho, T_K, T_rad, Z_metal, mH, T_gr_K, k_gr, esc_cnt);
  Lambda_gas = 4.0 * phys::sigma_B * (T_K4 - T_r4) * k_gas * esc_cnt;
  Lambda_cnt = Lambda_gr + Lambda_gas;
}

// The continuum channel: cnt_cool_metal_consistent_solve keeping its last results per
// thread.  It is a pure function of its arguments and the grain-temperature guess
// T_gr_K, and the integrator repeats it at identical inputs (the start of a call and of
// its first attempt, and the full and first half steps of one attempt).  Defined out of
// line in cooling/cooling_memo.cc, so every caller shares one compiled evaluation and a
// kept result is exactly what that evaluation returns (core/exact_memo.h).
void cnt_cool_metal_consistent(double nH, double T_K, double T_rad,
                               double column, double Z_metal, double mH,
                               GrainBalance balance, double& T_gr_K,
                               double& k_gr, double& k_gas, double& Lambda_gr,
                               double& Lambda_gas, double& Lambda_cnt,
                               double& tau_cnt, double& esc_cnt);

struct GrainContinuum {
  double T_gr, k_gr, k_gas, gas, gr, tau, escape;
  ContinuumPhotons photons;
  double dust_absorbed;  // Fraction of dust emission absorbed by gas.
  bool at_upper_bound;
};

// Densities [cm^-3] in H, H+, e, H-, H2, He order; thin is the specific
// energy emission [erg g^-1 s^-1] of cnt_thin_abund (cooling/cooling.h).
GrainContinuum grain_continuum(double nH, double T, double T_rad, double column,
                               double metallicity, double mH, double T_seed,
                               const std::array<double, 6>& densities,
                               double thin, ContEscape escape);

}  // namespace arche
