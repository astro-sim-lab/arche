// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// rate_laws.h
//
// Forward rate laws for the GA08 H/He/D primordial network plus the
// cosmic-ray reactions.
//
// Provides:
//   ratelaw::prim::*           — per-reaction forward rate laws, each a pure
//                                function of the PrimRateContext (free of any
//                                global k_rxn slot).  A model composes its
//                                network by binding reaction slots to laws.
//   compute_HHeD_rates(...)    — binds the H/He/D forward laws to k_rxn[0..99].
//   compute_CR_rates_prim(...) — CR rates for the primordial network
//                                (k_rxn[130..138]).
//
// The species-independent PrimRateContext, the LTE/low-density blends, and the
// detailed-balance reverse loop are shared primitives in kinetics/rates.h.
//
// Index convention: 0-based k_rxn[N] = 1-based reaction id N+1.
// All rate coefficients in CGS (cm³/s or cm⁶/s for 3-body).
// ---------------------------------------------------------------------------
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "kinetics/reaction_index.h"
#include "core/exp_range.h"
#include "core/state.h"
#include "kinetics/rates.h"

namespace arche {

// ---------------------------------------------------------------------------
// ratelaw::prim — forward rate laws for the GA08 H/He/D network.
//
// Each function returns one reaction's forward rate coefficient as a pure
// function of the PrimRateContext, free of any global k_rxn[] slot.  This is
// the "small call unit" a model composes from: a reaction binds to a law by
// name, and several reactions may bind to the same law (e.g. the D+ radiative
// recombination r50 reuses the H+ case-B law r1).  The names carry the 0-based
// k_rxn index for traceability; the laws themselves are index-independent.
//
// The Form template parameter selects between the two models' expression forms
// where they differ at ULP level (r3, r14, r21, r53).  Laws that reuse a
// Form-dependent law are Form-templated in turn (r63, r64, r81 reuse r14).
// ---------------------------------------------------------------------------
namespace ratelaw {
namespace prim {

// Endothermic fits held at their threshold below a temperature T_h.
//
// An endothermic reaction needs a collision energy of at least its |dE|, so the
// effective activation temperature E_eff = -d ln k / d(1/T) of its rate satisfies
// E_eff >= |dE|/k_B - 1.5 T for reactants without internal energy (Tolman 1920).
// Below the temperature T_h where a fit's E_eff reaches this bound, the Arrhenius
// prefactor p(T) = k(T) exp(|dE|/kT) is held at p(T_h):
//   k(T) = k(T_h) exp(-|dE|/k_B (1/T - 1/T_h)),   T < T_h,
// and at and above T_h the fit is evaluated unchanged.  dE is the reaction's delE
// in the reaction table (reactions.h), so the detailed-balance reverse varies below
// T_h only through the partition functions and the translational factor.  A fit
// used for a second reaction (D for H) keeps its T_h and is held with the second
// reaction's own |dE|.
// - Collisional ionisation of H and D (r0, r68; GA08 No. 12), He (r2; No. 17) and He+
//   (r4; No. 18): T_h = 7496.5, 9354.9 and 32914.8 K (|dE|/k_B = 157803, 285325 and
//   631485 K).
// - Collisional detachment of H- and D- by e (r13, r78; GA08 No. 14) and by H (r37,
//   r79; GA08 No. 15, the fit for T_e >= 0.1 eV): T_h = 112.2 K and 2816.3 K
//   (|dE|/k_B = 8754.36 K).
// (Same construction as the LiH radiative association fit, k_H_Li_to_LiH.)
namespace prefhold {
constexpr double kTh_H = 7496.5;     // r0, r68: H, D + e -> H+, D+ + 2e
constexpr double kTh_He = 9354.9;    // r2, He + e -> He+ + 2e
constexpr double kTh_Hep = 32914.8;  // r4, He+ + e -> He++ + 2e
constexpr double kEoverK_H = 2.17871e-11 / phys::k_B;
constexpr double kEoverK_D = 2.1793e-11 / phys::k_B;  // reaction 69
constexpr double kEoverK_He = 3.93933e-11 / phys::k_B;
constexpr double kEoverK_Hep = 8.71859e-11 / phys::k_B;
constexpr double kTh_Xm_e = 112.2;   // r13, r78: X- + e -> X + 2e (X = H, D)
constexpr double kTh_Xm_H = 2816.3;  // r37, r79: X- + H -> X + H + e
constexpr double kEoverK_Hm = 1.20867e-12 / phys::k_B;  // reactions 14, 38
constexpr double kEoverK_Dm = 1.20909e-12 / phys::k_B;  // reactions 79, 80
// ln T_eV at which a fit is evaluated: the cell's own above T_h, T_h's below it.
inline double ln_T_eV(const PrimRateContext& c, double T_star) {
  return c.T_K >= T_star ? c.lnT_eV : std::log(phys::k_B_eV * T_star);
}
// Factor carrying k(T_h) down to T along exp(-|dE|/kT); 1 at and above T_h.
inline double below(const PrimRateContext& c, double T_star, double E_over_k) {
  return c.T_K >= T_star ? 1.0
                         : exp_or_zero(-E_over_k * (1.0 / c.T_K - 1.0 / T_star));
}
}  // namespace prefhold

// X + e -> X+ + 2e for X = H, D (GA08 12): the fit held at its threshold below
// prefhold::kTh_H, with the reaction's own |dE|.
inline double ionise_X_e(const PrimRateContext& c, double E_over_k) {
  const double lnT_eV = prefhold::ln_T_eV(c, prefhold::kTh_H);
  return prefhold::below(c, prefhold::kTh_H, E_over_k) *
         std::exp(
             -32.71396786 +
             lnT_eV *
                 (13.536556 +
                  lnT_eV *
                      (-5.73932875 +
                       lnT_eV *
                           (1.56315498 +
                            lnT_eV *
                                (-0.2877056 +
                                 lnT_eV *
                                     (3.48255977e-2 +
                                      lnT_eV *
                                          (-2.63197617e-3 +
                                           lnT_eV *
                                               (1.11954395e-4 +
                                                lnT_eV *
                                                    (-2.03914985e-6)))))))));
}

// k_rxn[0] H + e -> H+ + 2e
inline double r0_H_e_to_Hp_2e(const PrimRateContext& c) {
  return ionise_X_e(c, prefhold::kEoverK_H);
}

// k_rxn[1] H+ + e -> H + ph.  (case B)
inline double r1_Hp_rec_caseB(const PrimRateContext& c) {
  return 2.753e-14 * std::pow(315614.0 / c.T_K, 1.500) *
         std::pow(1.0 + std::pow(115188.0 / c.T_K, 0.407), -2.242);
}

// k_rxn[2] He + e -> He+ + 2e
inline double r2_He_e_to_Hep_2e(const PrimRateContext& c) {
  const double lnT_eV = prefhold::ln_T_eV(c, prefhold::kTh_He);
  return prefhold::below(c, prefhold::kTh_He, prefhold::kEoverK_He) *
         std::exp(
             -44.09864886 +
             lnT_eV *
                 (23.91596563 +
                  lnT_eV *
                      (-10.7532302 +
                       lnT_eV *
                           (3.05803875 +
                            lnT_eV *
                                (-0.56851189 +
                                 lnT_eV *
                                     (6.79539123e-2 +
                                      lnT_eV *
                                          (-5.00905610e-3 +
                                           lnT_eV *
                                               (2.06723616e-4 +
                                                lnT_eV *
                                                    (-3.64916141e-6)))))))));
}

// k_rxn[3] He+ + e -> He + ph.  (optically thick)
template <RateForm Form>
inline double r3_Hep_rec(const PrimRateContext& c) {
  const double T_K = c.T_K, lgT = c.lgT, lgT2 = c.lgT2, lgT3 = c.lgT3;
  double sqrt_factor;
  if constexpr (Form == RateForm::Primordial)
    sqrt_factor = 1.0e-11 / std::sqrt(T_K);
  else
    sqrt_factor = 1.0e-11 * std::pow(T_K, -0.5);
  double krrA =
      sqrt_factor * (12.72 - 1.615 * lgT - 0.3162 * lgT2 + 0.0493 * lgT3);
  double krrB =
      sqrt_factor * (11.19 - 1.676 * lgT - 0.2852 * lgT2 + 0.04433 * lgT3);
  double kdi = 1.9e-3 * std::pow(T_K, -1.5) * exp_or_zero(-473421.0 / T_K) *
               (1.0 + 0.3 * exp_or_zero(-94684.0 / T_K));
  return 0.68 * krrA + 0.32 * krrB + kdi;
}

// k_rxn[4] He+ + e -> He++ + 2e
inline double r4_Hep_e_to_Hepp_2e(const PrimRateContext& c) {
  const double lnT_eV = prefhold::ln_T_eV(c, prefhold::kTh_Hep);
  return prefhold::below(c, prefhold::kTh_Hep, prefhold::kEoverK_Hep) *
         std::exp(
             -68.71040990 +
             lnT_eV *
                 (43.93347633 +
                  lnT_eV *
                      (-18.4806699 +
                       lnT_eV *
                           (4.70162649 +
                            lnT_eV *
                                (-0.76924663 +
                                 lnT_eV *
                                     (8.113042e-2 +
                                      lnT_eV *
                                          (-5.32402063e-3 +
                                           lnT_eV *
                                               (1.97570531e-4 +
                                                lnT_eV *
                                                    (-3.16558106e-6)))))))));
}

// k_rxn[5] He++ + e -> He+ + ph.  (case B)
inline double r5_Hepp_rec_caseB(const PrimRateContext& c) {
  return 5.506e-14 * std::pow(1262456.0 / c.T_K, 1.500) *
         std::pow(1.0 + std::pow(460752.0 / c.T_K, 0.407), -2.242);
}

// k_rxn[6] H + e -> H- + ph.
inline double r6_H_e_to_Hm(const PrimRateContext& c) {
  const double lgT = c.lgT, lgT2 = c.lgT2, lgT3 = c.lgT3, lgT4 = c.lgT4,
               lgT6 = c.lgT6;
  if (c.T_K < 6000.0)
    return std::pow(10.0,
                    -17.845 + 0.762 * lgT + 0.1523 * lgT2 - 0.03274 * lgT3);
  return std::pow(
      10.0, -16.4199 + 0.1998 * lgT2 - 5.447e-3 * lgT4 + 4.0415e-5 * lgT6);
}

// k_rxn[7] H- + H -> H2 + e  (Kreckel+2010)
inline double r7_Hm_H_to_H2_e(const PrimRateContext& c) {
  const double T_K = c.T_K;
  return 1.35e-9 *
         (std::pow(T_K, 9.8493e-2) + 3.2852e-1 * std::pow(T_K, 5.561e-1) +
          2.771e-7 * std::pow(T_K, 2.1826)) /
         (1.0 + 6.191e-3 * std::pow(T_K, 1.0461) +
          8.9712e-11 * std::pow(T_K, 3.0424) +
          3.2576e-14 * std::pow(T_K, 3.7741));
}

// k_rxn[8] H + H+ -> H2+ + ph.  (Coppola+2011, Glover+2015)
inline double r8_H_Hp_to_H2p(const PrimRateContext& c) {
  return std::pow(10.0,
                  -18.2 - 3.194 * c.lgT + 1.786 * c.lgT2 - 0.2072 * c.lgT3);
}

// k_rxn[9] H2+ + H -> H2 + H+
inline double r9_H2p_H_to_H2_Hp(const PrimRateContext&) { return 6.4e-10; }

// k_rxn[10] H2 + H+ -> H2+ + H  (GA08 7)
inline double r10_H2_Hp_to_H2p_H(const PrimRateContext& c) {
  const double T_K = c.T_K, lnT = c.lnT;
  if (T_K < 100.0) return 0.0;
  return (-3.3232183e-7 + 3.3735382e-7 * lnT - 1.4491368e-7 * lnT * lnT +
          3.4172805e-8 * std::pow(lnT, 3) - 4.7813720e-9 * std::pow(lnT, 4) +
          3.9731542e-10 * std::pow(lnT, 5) - 1.8171411e-11 * std::pow(lnT, 6) +
          3.5311932e-13 * std::pow(lnT, 7)) *
         std::exp(-21237.15 / T_K);
}

// k_rxn[11] H2 + e -> 2H + e  (GA08 8, LTE/low-density blend)
inline double r11_H2_e_to_2H_e(const PrimRateContext& c) {
  return lte_blend(c.k12v0, c.k12LTE, c.crit_ratio);
}

// k_rxn[12] H2 + H -> 3H  (GA08 9, LTE/low-density blend; inputs never 0)
inline double r12_H2_H_to_3H(const PrimRateContext& c) {
  return lte_blend_noguard(c.k13v0, c.k13LTE, c.crit_ratio);
}

// X- + e -> X + 2e for X = H, D (GA08 14): the fit held at its threshold below
// prefhold::kTh_Xm_e, with the reaction's own |dE|.
inline double detach_Xm_e(const PrimRateContext& c, double E_over_k) {
  const double lnT_eV = prefhold::ln_T_eV(c, prefhold::kTh_Xm_e);
  return prefhold::below(c, prefhold::kTh_Xm_e, E_over_k) *
         std::exp(
             -18.01849334 +
             lnT_eV *
                 (2.3608522 +
                  lnT_eV *
                      (-0.28274430 +
                       lnT_eV *
                           (1.62331664e-2 +
                            lnT_eV *
                                (-3.36501203e-2 +
                                 lnT_eV *
                                     (1.17832978e-2 +
                                      lnT_eV *
                                          (-1.65619470e-3 +
                                           lnT_eV *
                                               (1.06827520e-4 +
                                                lnT_eV *
                                                    (-2.63128581e-6)))))))));
}

// k_rxn[13] H- + e -> H + 2e  (GA08 14)
inline double r13_Hm_e_to_H_2e(const PrimRateContext& c) {
  return detach_Xm_e(c, prefhold::kEoverK_Hm);
}

// k_rxn[14] H- + H+ -> 2H  (GA08 5)
template <RateForm Form>
inline double r14_Hm_Hp_to_2H(const PrimRateContext& c) {
  const double T_K = c.T_K;
  if constexpr (Form == RateForm::Primordial)
    return 2.4e-6 / std::sqrt(T_K) * (1.0 + T_K / 20000.0);
  else
    return 2.4e-6 * std::pow(T_K, -0.5) * (1.0 + T_K / 20000.0);
}

// k_rxn[15] H- + H+ -> H2+ + e  (GA08 16)
inline double r15_Hm_Hp_to_H2p_e(const PrimRateContext& c) {
  return (c.T_K <= 8000.0) ? 6.9e-9 * std::pow(c.T_K, -0.35)
                           : 9.6e-7 * std::pow(c.T_K, -0.90);
}

// k_rxn[16] H2+ + e -> 2H  (GA08 6)
inline double r16_H2p_e_to_2H(const PrimRateContext& c) {
  return (c.T_K < 617.0) ? 1.0e-8 : 1.32e-6 * std::pow(c.T_K, -0.76);
}

// k_rxn[17] H2+ + H- -> H2 + H  (GA08 21)
inline double r17_H2p_Hm_to_H2_H(const PrimRateContext& c) {
  return 1.4e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[18] 3H -> H2 + H  (Forrey+2013, Glover+2015)
inline double r18_three_H(const PrimRateContext& c) {
  return 6.0e-32 * std::pow(c.T_K, -0.25) + 2.0e-31 * std::pow(c.T_K, -0.5);
}

// k_rxn[19] 2H + H2 -> 2H2  (GA08 31)  = r18 / 8
inline double r19_2H_H2_to_2H2(const PrimRateContext& c) {
  return r18_three_H(c) / 8.0;
}

// k_rxn[20] 2H2 -> 2H + H2  (GA08 10, LTE/low-density blend)
inline double r20_2H2_to_2H_H2(const PrimRateContext& c) {
  return lte_blend(c.k21v0, c.k21LTE, c.crit_ratio);
}

// k_rxn[21] H + H -> H + e + H+  (Lenzuni+1991)
template <RateForm Form>
inline double r21_H_H_to_H_e_Hp(const PrimRateContext& c) {
  constexpr double k_B = phys::k_B;
  const double T_K = c.T_K, delE_22 = c.delE_22;
  if constexpr (Form == RateForm::Primordial)
    return 1.2e-17 * std::pow(T_K, 1.2) *
           std::exp(-std::abs(delE_22) / k_B / T_K);
  else
    return 1.2e-17 * std::pow(T_K, 1.2) *
           exp_or_zero(-std::abs(delE_22) / (k_B * T_K));
}

// k_rxn[22] 2H + grain -> H2  (grain surface; set by grain_coef_rates)
inline double r22_2H_grain(const PrimRateContext&) { return 0.0; }

// k_rxn[23] He+ + H2 -> H+ + H + He  (GA08 24)
inline double r23_Hep_H2_to_Hp_H_He(const PrimRateContext& c) {
  return 3.70e-14 * std::exp(-35.0 / c.T_K);
}

// k_rxn[24] H2+ + He -> HeH+ + H  (GS09 TR33)
inline double r24_H2p_He_to_HeHp_H(const PrimRateContext& c) {
  return 3.0e-10 * std::exp(-6717.0 / c.T_K);
}

// k_rxn[25] H2+ + H2 -> H3+ + H  (GS09 TR1)
inline double r25_H2p_H2_to_H3p_H(const PrimRateContext& c) {
  return 2.24e-9 * std::pow(c.T300, 0.042) * std::exp(-c.T_K / 4.66e4);
}

// k_rxn[26] H3+ + H- -> 2H2
inline double r26_H3p_Hm_to_2H2(const PrimRateContext& c) {
  return 2.30e-7 * std::pow(c.T300, -0.50);
}

// k_rxn[27] He+ + H -> H+ + He  (GA08 26)
inline double r27_Hep_H_to_Hp_He(const PrimRateContext& c) {
  return 1.2e-15 * std::pow(c.T300, 0.25);
}

// GA08 Table A1 Nos. 28 and 79 cite Stancil et al. (1998). The primary-source
// entries (Table 1, Nos. 20 and 22) and their temperature ranges are unverified.
// Holding at the fit minimum (0.52 * 22400 = 11648 K) bounds each rate at high T
// and preserves slope continuity. The hold likely overestimates hot neutralization.
inline constexpr double kHeNeutralizationHoldK = 11648.0;

// k_rxn[28] He+ + H- -> H + He  (GA08 28)
inline double r28_Hep_Hm_to_H_He(const PrimRateContext& c) {
  const double T = std::min(c.T_K, kHeNeutralizationHoldK);
  return 2.32e-7 * std::pow(T / 300.0, -0.52) * std::exp(T / 22400.0);
}

// k_rxn[29] He+ + H2 -> H2+ + He  (GA08 25)
inline double r29_Hep_H2_to_H2p_He(const PrimRateContext&) { return 7.20e-15; }

// k_rxn[30] HeH+ + H -> H2+ + He  (GS09 TR37)
inline double r30_HeHp_H_to_H2p_He(const PrimRateContext& c) {
  return 1.04e-9 * std::pow(c.T300, 0.13) * std::exp(-c.T_K / 3.31e4);
}

// k_rxn[31] HeH+ + H2 -> H3+ + He  (GS09 TR39)
inline double r31_HeHp_H2_to_H3p_He(const PrimRateContext& c) {
  return 1.53e-9 * std::pow(c.T300, 0.24) * std::exp(-c.T_K / 1.48e4);
}

// k_rxn[32] H2+ + H- -> H3+ + e  (GS09 Table A6, AD13).
// The primary-source entry and its temperature range are unverified.
// Holding at the fit minimum (0.485 * 31200 = 15132 K) bounds the hot rate
// and preserves slope continuity.
inline constexpr double kH2pHmDetachmentHoldK = 15132.0;

inline double r32_H2p_Hm_to_H3p_e(const PrimRateContext& c) {
  const double T = std::min(c.T_K, kH2pHmDetachmentHoldK);
  return 2.7e-10 * std::pow(T / 300.0, -0.485) * std::exp(T / 3.12e4);
}

// k_rxn[33] H3+ + e -> H2 + H
inline double r33_H3p_e_to_H2_H(const PrimRateContext& c) {
  return 2.34e-8 * std::pow(c.T300, -0.52);
}

// k_rxn[34] H3+ + e -> 3H
inline double r34_H3p_e_to_3H(const PrimRateContext& c) {
  return 4.36e-8 * std::pow(c.T300, -0.52);
}

// k_rxn[35] HeH+ + e -> H + He  (GS09 DR14)
inline double r35_HeHp_e_to_H_He(const PrimRateContext& c) {
  return 3.0e-8 * std::pow(c.T300, -0.47);
}

// k_rxn[36] H2 + He -> 2H + He  (GA08 11, LTE/low-density blend)
inline double r36_H2_He_to_2H_He(const PrimRateContext& c) {
  return lte_blend(c.k37v0, c.k37LTE, c.crit_ratio);
}

// X- + H -> X + H + e for X = H, D (GA08 15): the fit for T_e >= 0.1 eV, held at
// its threshold below prefhold::kTh_Xm_H, with the reaction's own |dE|.
inline double detach_Xm_H(const PrimRateContext& c, double E_over_k) {
  const double lnT_eV = prefhold::ln_T_eV(c, prefhold::kTh_Xm_H);
  return prefhold::below(c, prefhold::kTh_Xm_H, E_over_k) *
         std::exp(
             -20.372609 +
             lnT_eV *
                 (1.13944933 +
                  lnT_eV *
                      (-1.4210135e-1 +
                       lnT_eV *
                           (8.4644554e-3 +
                            lnT_eV *
                                (-1.4327641e-3 +
                                 lnT_eV *
                                     (2.0122503e-4 +
                                      lnT_eV *
                                          (8.6639632e-5 +
                                           lnT_eV *
                                               (-2.5850097e-5 +
                                                lnT_eV *
                                                    (2.4555012e-6 +
                                                     lnT_eV *
                                                         (-8.0683825e-8))))))))));
}

// k_rxn[37] H- + H -> 2H + e  (GA08 15)
inline double r37_Hm_H_to_2H_e(const PrimRateContext& c) {
  return detach_Xm_H(c, prefhold::kEoverK_Hm);
}

// k_rxn[38] H- + H2+ -> 3H  (GA08 22)
inline double r38_Hm_H2p_to_3H(const PrimRateContext& c) {
  return 1.4e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[39] H2 + e -> H- + H  (GA08 23)
inline double r39_H2_e_to_Hm_H(const PrimRateContext& c) { return c.k40v0; }

// k_rxn[40] He + H+ -> He+ + H  (GA08 27)
inline double r40_He_Hp_to_Hep_H(const PrimRateContext& c) {
  return (c.T_K < 1.0e4)
             ? 1.26e-9 * std::pow(c.T_K, -0.75) * exp_or_zero(-127500.0 / c.T_K)
             : 4.0e-37 * std::pow(c.T_K, 4.74);
}

// k_rxn[41] He + H- -> He + H + e  (GA08 29)
inline double r41_He_Hm_to_He_H_e(const PrimRateContext& c) {
  return 4.1e-17 * c.T_K * c.T_K * std::exp(-19870.0 / c.T_K);
}

// k_rxn[42] 2H + He -> H2 + He  (GA08 32)
inline double r42_2H_He_to_H2_He(const PrimRateContext& c) {
  return 6.9e-32 * std::pow(c.T_K, -0.4);
}

// k_rxn[43] H + H2+ -> H3+ + ph.  (GS09 RA6)
inline double r43_H_H2p_to_H3p(const PrimRateContext& c) {
  return 1.5e-17 * std::pow(c.T300, 1.8) * std::exp(20.0 / c.T_K);
}

// k_rxn[44] H2 + H+ -> H3+ + ph.  (Stancil+98)
inline double r44_H2_Hp_to_H3p(const PrimRateContext&) { return 1.0e-20; }

// k_rxn[45] He + H+ -> HeH+ + ph.  (GS09 RA25)
inline double r45_He_Hp_to_HeHp(const PrimRateContext& c) {
  return 8.0e-20 * std::pow(c.T300, -0.24) * std::exp(-c.T_K / 4.0e3);
}

// k_rxn[46] HD + e -> H + D + e  (GA08 111, LTE/low blend with crit_ratio_HD)
inline double r46_HD_e_to_H_D_e(const PrimRateContext& c) {
  return lte_blend(c.k47v0, c.k47LTE, c.crit_ratio_HD);
}

// k_rxn[47] HD + He -> H + D + He  (GA08 110, uses k37 branches)
inline double r47_HD_He_to_H_D_He(const PrimRateContext& c) {
  return lte_blend(c.k37v0, c.k37LTE, c.crit_ratio_HD);
}

// k_rxn[48] HD + H2 -> H + D + H2  (GA08 109, uses k21 branches)
inline double r48_HD_H2_to_H_D_H2(const PrimRateContext& c) {
  return lte_blend(c.k21v0, c.k21LTE, c.crit_ratio_HD);
}

// k_rxn[49] HD + H -> 2H + D  (GA08 108, uses k13 branches)
//   Not the rate the networks use: after the reverse loop both kernels
//   (models/rate_kernel.h, metal_base_rates and compute_base_rates) overwrite
//   k_rxn[49] with the blend of k13v0 and k19 / Keq,50 (the LTE value from
//   detailed balance with the three-body HD formation 2H + D -> HD + H, taken
//   equal to row 19), which needs the equilibrium constant the reverse loop
//   computes.  The value here (with the GA08 LTE fit c.k13LTE)
//   is not read (apply_photo_reverse_mix evaluates it too, but reads only the
//   photon-emitting rows).
inline double r49_HD_H_to_2H_D(const PrimRateContext& c) {
  return lte_blend(c.k13v0, c.k13LTE, c.crit_ratio_HD);
}

// k_rxn[50] D+ + e -> D + ph.  = r1
inline double r50_Dp_rec(const PrimRateContext& c) {
  return r1_Hp_rec_caseB(c);
}

// k_rxn[51] D + H+ -> D+ + H  (GA08 34)
inline double r51_D_Hp_to_Dp_H(const PrimRateContext& c) {
  if (c.T_K < 2.0e5)
    return 2.0e-10 * std::pow(c.T_K, 0.402) * std::exp(-37.1 / c.T_K) -
           3.31e-17 * std::pow(c.T_K, 1.48);
  return 3.44e-10 * std::pow(c.T_K, 0.35);
}

// k_rxn[52] D+ + H -> D + H+  (GA08 35)
inline double r52_Dp_H_to_D_Hp(const PrimRateContext& c) {
  return 2.06e-10 * std::pow(c.T_K, 0.396) * std::exp(-33.0 / c.T_K) +
         2.03e-9 * std::pow(c.T_K, -0.332);
}

// k_rxn[53] D + H -> HD + ph.  (GA08 36)
template <RateForm Form>
inline double r53_D_H_to_HD(const PrimRateContext& c) {
  const double T_K = c.T_K, lnT = c.lnT;
  if constexpr (Form == RateForm::Primordial) {
    if (T_K < 200.0)
      return 1.0e-25 *
             (2.80202 - 6.63697 * lnT + 4.75619 * lnT * lnT -
              1.39325 * std::pow(lnT, 3) + 0.178259 * std::pow(lnT, 4) -
              0.00817097 * std::pow(lnT, 5));
    return 1.0e-25 *
           std::exp(507.207 - 370.889 * lnT + 104.854 * lnT * lnT -
                    14.4192 * std::pow(lnT, 3) + 0.971469 * std::pow(lnT, 4) -
                    0.0258076 * std::pow(lnT, 5));
  } else {
    if (T_K > 10.0 && T_K <= 200.0)
      return 1.0e-25 *
             (2.80202 - 6.63697 * lnT + 4.75619 * lnT * lnT -
              1.39325 * std::pow(lnT, 3) + 0.178259 * std::pow(lnT, 4) -
              0.00817097 * std::pow(lnT, 5));
    else if (T_K > 200.0)
      return 1.0e-25 *
             std::exp(507.207 - 370.889 * lnT + 104.854 * lnT * lnT -
                      14.4192 * std::pow(lnT, 3) + 0.971469 * std::pow(lnT, 4) -
                      0.0258076 * std::pow(lnT, 5));
    else
      return 0.0;
  }
}

// k_rxn[54] D + H2 -> H + HD  (GA08 37)
inline double r54_D_H2_to_H_HD(const PrimRateContext& c) {
  if (c.T_K < 2000.0)
    return std::pow(10.0, -56.4737 + 5.88886 * c.lgT + 7.19692 * c.lgT2 +
                              2.25069 * c.lgT3 - 2.16903 * c.lgT4 +
                              0.317887 * c.lgT5);
  return 3.17e-10 * std::exp(-5207.0 / c.T_K);
}

// k_rxn[55] HD+ + H -> H+ + HD  = r9
inline double r55_HDp_H_to_Hp_HD(const PrimRateContext& c) {
  return r9_H2p_H_to_H2_Hp(c);
}

// k_rxn[56] D+ + H2 -> H+ + HD  (GA08 39; DplusH2Rate::ga08, the default)
// Galli & Palla (2002), Table 1 and Fig. 3, fit Gerlich's points at about
// 30–600 K. Above 600 K through 10000 K the fit extrapolates beyond the
// source range. Hold at 10000 K to retain that extrapolation on collapse
// tracks. The held value, 1.609e-9 cm^3 s^-1, is 0.77 times the Langevin rate
// 2.1e-9 cm^3 s^-1 of DplusH2Rate::langevin. The value is continuous at the
// hold and the slope jumps to zero.
inline double r56_Dp_H2_to_Hp_HD(const PrimRateContext& c) {
  const double lgT = std::min(c.lgT, 4.0);
  const double rate = (0.417 + 0.846 * lgT - 0.137 * (lgT * lgT)) * 1.0e-9;
  return std::max(rate, 0.0);
}

// dplus_h2_constant — k of D+ + H2 -> H+ + HD [cm^3 s^-1] for the constant choices of
//   DplusH2Rate: 1.6e-9 (constant), 2.1e-9 (langevin), 1.5e-9 (faure2024); NaN for ga08
//   and for a value outside the enumeration, so that a call for them shows in the
//   result.  The callers keep r56_Dp_H2_to_Hp_HD above for every choice and overwrite
//   the slot with this value after the forward rates when the choice is not ga08.
inline double dplus_h2_constant(DplusH2Rate r) {
  switch (r) {
    case DplusH2Rate::constant: return 1.6e-9;
    case DplusH2Rate::langevin: return 2.1e-9;
    case DplusH2Rate::faure2024: return 1.5e-9;
    case DplusH2Rate::ga08: break;
  }
  return std::numeric_limits<double>::quiet_NaN();
}

// k_rxn[57] HD + H -> H2 + D  (GA08 40)
inline double r57_HD_H_to_H2_D(const PrimRateContext& c) {
  const double T_K = c.T_K;
  return (T_K < 200.0)
             ? 5.25e-11 * std::exp(-4430.0 / T_K)
             : 5.25e-11 * std::exp(-4430.0 / T_K + 173900.0 / (T_K * T_K));
}

// k_rxn[58] HD + H+ -> H2 + D+  (GA08 41)
inline double r58_HD_Hp_to_H2_Dp(const PrimRateContext& c) {
  return 1.1e-9 * std::exp(-488.0 / c.T_K);
}

// k_rxn[59] D + H+ -> HD+ + ph.  (GA08 42)
inline double r59_D_Hp_to_HDp(const PrimRateContext& c) {
  return 3.9e-19 * std::pow(c.T300, 1.8) * std::exp(20.0 / c.T_K);
}

// k_rxn[60] D+ + H -> HD+ + ph.  (GA08 43)
inline double r60_Dp_H_to_HDp(const PrimRateContext& c) {
  return 3.9e-19 * std::pow(c.T300, 1.8) * std::exp(20.0 / c.T_K);
}

// k_rxn[61] HD+ + e -> H + D  (GA08 44)
inline double r61_HDp_e_to_H_D(const PrimRateContext& c) {
  return 7.2e-8 * std::pow(c.T_K, -0.5);
}

// k_rxn[62] D + e -> D- + ph.  = r6
inline double r62_D_e_to_Dm(const PrimRateContext& c) {
  return r6_H_e_to_Hm(c);
}

// k_rxn[63] D+ + D- -> 2D  = r14
template <RateForm Form>
inline double r63_Dp_Dm_to_2D(const PrimRateContext& c) {
  return r14_Hm_Hp_to_2H<Form>(c);
}

// k_rxn[64] H+ + D- -> D + H  = r14
template <RateForm Form>
inline double r64_Hp_Dm_to_D_H(const PrimRateContext& c) {
  return r14_Hm_Hp_to_2H<Form>(c);
}

// k_rxn[65] H- + D -> H + D-  (GA08 53)
inline double r65_Hm_D_to_H_Dm(const PrimRateContext& c) {
  return 6.4e-9 * std::pow(c.T300, 0.41);
}

// k_rxn[66] D- + H -> D + H-  (GA08 52)
inline double r66_Dm_H_to_D_Hm(const PrimRateContext& c) {
  return 6.4e-9 * std::pow(c.T300, 0.41);
}

// k_rxn[67] D- + H -> HD + e  (GA08 55)  = 0.5 * r7
inline double r67_Dm_H_to_HD_e(const PrimRateContext& c) {
  return 0.5 * r7_Hm_H_to_H2_e(c);
}

// k_rxn[68] D + e -> D+ + 2e  (the r0 fit, held with the |dE| of reaction 69)
inline double r68_D_e_to_Dp_2e(const PrimRateContext& c) {
  return ionise_X_e(c, prefhold::kEoverK_D);
}

// k_rxn[69] He+ + D -> D+ + He  (GA08 46)
inline double r69_Hep_D_to_Dp_He(const PrimRateContext& c) {
  return 1.1e-15 * std::pow(c.T300, 0.25);
}

// k_rxn[70] He + D+ -> D + He+  (GA08 47)
inline double r70_He_Dp_to_D_Hep(const PrimRateContext& c) {
  return (c.T_K < 10000.0)
             ? 1.85e-9 * std::pow(c.T_K, -0.75) * exp_or_zero(-127500.0 / c.T_K)
             : 5.9e-37 * std::pow(c.T_K, 4.74);
}

// k_rxn[71] H2+ + D -> HD+ + H  (GA08 48)
inline double r71_H2p_D_to_HDp_H(const PrimRateContext& c) {
  return 1.07e-9 * std::pow(c.T300, 0.062) * std::exp(-c.T_K / 41400.0);
}

// k_rxn[72] HD+ + D -> HD + D+  = r9
inline double r72_HDp_D_to_HD_Dp(const PrimRateContext& c) {
  return r9_H2p_H_to_H2_Hp(c);
}

// k_rxn[73] HD+ + H -> H2+ + D  (GA08 50)
inline double r73_HDp_H_to_H2p_D(const PrimRateContext& c) {
  return 1.0e-9 * std::exp(-154.0 / c.T_K);
}

// k_rxn[74] HD + e -> H + D-  (GA08 57)
inline double r74_HD_e_to_H_Dm(const PrimRateContext& c) { return c.k75v0; }

// k_rxn[75] HD + e -> D + H-  (GA08 58)
inline double r75_HD_e_to_D_Hm(const PrimRateContext& c) {
  return 1.35e-9 * std::pow(c.T_K, -1.27) * exp_or_zero(-43000.0 / c.T_K);
}

// k_rxn[76] H+ + D- -> HD+ + e  (GA08 60)
inline double r76_Hp_Dm_to_HDp_e(const PrimRateContext& c) {
  return 1.1e-9 * std::pow(c.T300, -0.4);
}

// k_rxn[77] D+ + H- -> HD+ + e  (GA08 61)
inline double r77_Dp_Hm_to_HDp_e(const PrimRateContext& c) {
  return 1.1e-9 * std::pow(c.T300, -0.4);
}

// k_rxn[78] D- + e -> D + 2e  (the r13 fit, held with the |dE| of reaction 79)
inline double r78_Dm_e_to_D_2e(const PrimRateContext& c) {
  return detach_Xm_e(c, prefhold::kEoverK_Dm);
}

// k_rxn[79] D- + H -> D + H + e  (the r37 fit, held with the |dE| of reaction 80)
inline double r79_Dm_H_to_D_H_e(const PrimRateContext& c) {
  return detach_Xm_H(c, prefhold::kEoverK_Dm);
}

// k_rxn[80] D- + He -> D + He + e  (GA08 65)
inline double r80_Dm_He_to_D_He_e(const PrimRateContext& c) {
  return 1.5e-17 * c.T_K * c.T_K * std::exp(-19870.0 / c.T_K);
}

// k_rxn[81] D+ + H- -> D + H  = r14
template <RateForm Form>
inline double r81_Dp_Hm_to_D_H(const PrimRateContext& c) {
  return r14_Hm_Hp_to_2H<Form>(c);
}

// k_rxn[82] H2+ + D- -> H2 + D  (GA08 69)
inline double r82_H2p_Dm_to_H2_D(const PrimRateContext& c) {
  return 1.7e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[83] H2+ + D- -> 2H + D  (GA08 70)
inline double r83_H2p_Dm_to_2H_D(const PrimRateContext& c) {
  return 1.7e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[84] HD+ + H- -> HD + H  (GA08 71)
inline double r84_HDp_Hm_to_HD_H(const PrimRateContext& c) {
  return 1.5e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[85] HD+ + H- -> D + 2H  (GA08 72)
inline double r85_HDp_Hm_to_D_2H(const PrimRateContext& c) {
  return 1.5e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[86] HD+ + D- -> HD + D  (GA08 73)
inline double r86_HDp_Dm_to_HD_D(const PrimRateContext& c) {
  return 1.9e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[87] HD+ + D- -> 2D + H  (GA08 74)
inline double r87_HDp_Dm_to_2D_H(const PrimRateContext& c) {
  return 1.9e-7 * std::pow(c.T300, -0.5);
}

// k_rxn[88] He+ + D- -> He + D  (GA08 79)
inline double r88_Hep_Dm_to_He_D(const PrimRateContext& c) {
  const double T = std::min(c.T_K, kHeNeutralizationHoldK);
  return 3.03e-7 * std::pow(T / 300.0, -0.52) * std::exp(T / 22400.0);
}

// k_rxn[89] D + H2+ -> H2 + D+  = r9
inline double r89_D_H2p_to_H2_Dp(const PrimRateContext& c) {
  return r9_H2p_H_to_H2_Hp(c);
}

// k_rxn[90] H2+ + D -> HD + H+  (GA08 82)
inline double r90_H2p_D_to_HD_Hp(const PrimRateContext&) { return 1.0e-9; }

// k_rxn[91] HD+ + H -> H2 + D+  (GA08 83)
inline double r91_HDp_H_to_H2_Dp(const PrimRateContext&) { return 1.0e-9; }

// k_rxn[92] H2 + D+ -> H2+ + D  = r10
inline double r92_H2_Dp_to_H2p_D(const PrimRateContext& c) {
  return r10_H2_Hp_to_H2p_H(c);
}

// k_rxn[93] H2 + D+ -> HD+ + H  (GA08 91)
inline double r93_H2_Dp_to_HDp_H(const PrimRateContext& c) {
  const double T_K = c.T_K;
  return (1.04e-9 + 9.52e-9 * (T_K / 10000.0) -
          1.81e-9 * std::pow(T_K / 10000.0, 2)) *
         std::exp(-21000.0 / T_K);
}

// k_rxn[94] HD + H+ -> HD+ + H  = r10
inline double r94_HD_Hp_to_HDp_H(const PrimRateContext& c) {
  return r10_H2_Hp_to_H2p_H(c);
}

// k_rxn[95] HD + H+ -> H2+ + D  (GA08 93)
inline double r95_HD_Hp_to_H2p_D(const PrimRateContext& c) {
  return 1.0e-9 * std::exp(-21600.0 / c.T_K);
}

// k_rxn[96] HD + D+ -> HD+ + D  = r10
inline double r96_HD_Dp_to_HDp_D(const PrimRateContext& c) {
  return r10_H2_Hp_to_H2p_H(c);
}

// k_rxn[97] HD + He+ -> HD+ + He  = r29
inline double r97_HD_Hep_to_HDp_He(const PrimRateContext& c) {
  return r29_Hep_H2_to_H2p_He(c);
}

// k_rxn[98] HD + He+ -> He + H+ + D  (GA08 102)
inline double r98_HD_Hep_to_He_Hp_D(const PrimRateContext& c) {
  return 1.85e-14 * std::exp(-35.0 / c.T_K);
}

// k_rxn[99] HD + He+ -> He + H + D+  (GA08 103)
inline double r99_HD_Hep_to_He_H_Dp(const PrimRateContext& c) {
  return 1.85e-14 * std::exp(-35.0 / c.T_K);
}

// ── Li reactions  k_rxn[100..129]  (1-based reaction nums 101..130) ─────────
// k_rxn[100] e- + Li+ -> Li + γ
inline double r100_e_Lip_to_Li(const PrimRateContext& c) {
  return 1.036e-11 / (std::sqrt(c.T_K / 107.7) *
                      std::pow(1.0 + std::sqrt(c.T_K / 107.7), 0.6612) *
                      std::pow(1.0 + std::sqrt(c.T_K / 1.177e7), 1.3388));
}

// k_rxn[101] H- + Li+ -> H + Li
inline double r101_Hm_Lip_to_H_Li(const PrimRateContext& c) {
  return 6.3e-9 / std::sqrt(c.T_K) * (1.0 + c.T_K / 14000.0);
}

// k_rxn[102] H+ + Li- -> H + Li
inline double r102_Hp_Lim_to_H_Li(const PrimRateContext& c) {
  return 2.3e-6 / std::sqrt(c.T_K);
}

// k_rxn[103] e- + Li -> Li- + γ
inline double r103_e_Li_to_Lim(const PrimRateContext& c) {
  return 6.1e-17 * std::pow(c.T_K, 0.58) * std::exp(-c.T_K / 1.72e4);
}

// k_rxn[104] H+ + Li -> H + Li+
inline double r104_Hp_Li_to_H_Lip(const PrimRateContext& c) {
  return 2.5e-40 * std::pow(c.T_K, 7.9) * std::exp(-c.T_K / 1210.0);
}

// k_rxn[105] H+ + Li -> H + Li+ + γ
inline double r105_Hp_Li_to_H_Lip_ph(const PrimRateContext& c) {
  return 1.7e-13 * std::pow(c.T_K, -0.051) * std::exp(-c.T_K / 282000.0);
}

// k_rxn[106] H- + Li -> e- + LiH
inline double r106_Hm_Li_to_e_LiH(const PrimRateContext&) { return 4.0e-10; }

// k_rxn[107] H + Li- -> e- + LiH
inline double r107_H_Lim_to_e_LiH(const PrimRateContext&) { return 4.0e-10; }

// k_rxn[108] H + LiH+ -> H+ + LiH
inline double r108_H_LiHp_to_Hp_LiH(const PrimRateContext& c) {
  return 1.0e-11 * std::exp(-67900.0 / c.T_K);
}

// k_rxn[109] H+ + LiH -> H + LiH+
inline double r109_Hp_LiH_to_H_LiHp(const PrimRateContext&) { return 1.0e-9; }

// k_rxn[110] H + LiH -> H2 + Li
inline double r110_H_LiH_to_H2_Li(const PrimRateContext& c) {
  return 2.0e-12 * c.T_K * std::exp(-c.T_K / 1200.0);
}

// k_rxn[111] H + Li+ -> LiH+ + γ
inline double r111_H_Lip_to_LiHp(const PrimRateContext& c) {
  return 1.4e-20 * std::pow(c.T_K, -0.9) * std::exp(-c.T_K / 7.0e3);
}

// k_rxn[112] H+ + Li -> LiH+ + γ
inline double r112_Hp_Li_to_LiHp(const PrimRateContext& c) {
  return 5.3e-14 * std::pow(c.T_K, -0.49);
}

// k_rxn[113] H+ + LiH -> H2 + Li+
inline double r113_Hp_LiH_to_H2_Lip(const PrimRateContext&) { return 1.0e-9; }

// k_rxn[114] e- + LiH+ -> H + Li
inline double r114_e_LiHp_to_H_Li(const PrimRateContext& c) {
  return 3.9e-6 * std::pow(c.T_K, -0.70) * std::exp(-c.T_K / 1200.0);
}

// k_rxn[115] H + LiH+ -> H2+ + Li
inline double r115_H_LiHp_to_H2p_Li(const PrimRateContext& c) {
  return 9.0e-10 * std::exp(-66400.0 / c.T_K);
}

// k_rxn[116] H + LiH+ -> H2 + Li+
inline double r116_H_LiHp_to_H2_Lip(const PrimRateContext& c) {
  return 8.7e-10 * std::pow(c.T_K, 0.040) * std::exp(c.T_K / 5.92e8);
}

// H + Li -> LiH + γ, as a function of T alone so the metal network
// (reaction_metal.h, k_rxn[817]) evaluates the same law.
//
// Fit: Bovino et al. (2011, ApJ 731, 107) Table 1 reaction (3), used by
// Nakauchi et al. (2019) as Li5. The cubic term makes it grow without bound
// above its minimum at T* = sqrt(13193^3 / (3 * 4065)) = 13722.2 K: 1e-8
// cm^3 s^-1 at 4.4e4 K and overflow near 1.2e5 K. Such values make the Li rows
// of the Newton system stiff enough (h k n ~ 1e15) that the solve fails at
// nH ~ 2e21 cm^-3, T ~ 4.7e4 K when the Saha branch is not taken. The paper
// states no validity range; the quantal rates it fits (Bennett et al. 2003)
// stop at 1e4 K and decline there. The fit is therefore held at T*, where its
// slope is zero: the rate is C1-continuous and unchanged below T*. The reverse
// rate follows by detailed balance, so equilibrium LiH/Li is unaffected.
inline double k_H_Li_to_LiH(double T_K) {
  constexpr double kTStar = 13722.222006600898;  // K, the fit's minimum
  const double T = std::min(T_K, kTStar);
  return 4.0e-20 * std::exp(-T / 4065.0 + std::pow(T / 13193.0, 3.0));
}

// k_rxn[117] H + Li -> LiH + γ
inline double r117_H_Li_to_LiH(const PrimRateContext& c) {
  return k_H_Li_to_LiH(c.T_K);
}

// k_rxn[118] H2+ + Li -> H+ + LiH
inline double r118_H2p_Li_to_Hp_LiH(const PrimRateContext& c) {
  if (c.T_K < 500.0) return 6.3e-10 * std::exp(-2553.0 / c.T_K);
  return 7.2e-14 * std::pow(c.T_K, 1.18) * std::exp(-1470.0 / c.T_K);
}

// k_rxn[119] H+ + LiH -> H2+ + Li
inline double r119_Hp_LiH_to_H2p_Li(const PrimRateContext& c) {
  return 2.9e-10 * std::pow(c.T_K, 0.59) -
         2.6e-10 * std::pow(c.T_K, 0.6) * std::exp(-400.0 / c.T_K);
}

// e- + Li++ -> Li+ + γ, as a function of T alone so the metal network
// (reaction_metal.h, k_rxn[820]) evaluates the same law.
//
// Radiative plus dielectronic recombination, Lepp et al. (2002, J. Phys. B 35,
// R57) Table 1 Nos. 11 and 12. No. 12 has the exp(-a3/T) form of note c of the
// table (its mark is misprinted as 3): the capture excites the 1s electron of the
// hydrogenic ion (1s-2p, 1.07e6 K), as in the fit of Badnell (2006, A&A 447, 389).
// It vanishes below ~1e5 K, where radiative recombination sets the rate.
inline double k_e_Lipp_to_Lip(double T_K) {
  const double T300 = T_K / 300.0;
  return 1.87e-11 * std::pow(T300, -0.641) * std::exp(-T_K / 1.76e6) +
         5.34e-8 * std::pow(T300, -1.23) * exp_or_zero(-9.23e5 / T_K);
}

// k_rxn[120] e- + Li++ -> Li+ + γ
inline double r120_e_Lipp_to_Lip(const PrimRateContext& c) {
  return k_e_Lipp_to_Lip(c.T_K);
}

// k_rxn[121] e- + Li+++ -> Li++ + γ
inline double r121_e_Lippp_to_Lipp(const PrimRateContext& c) {
  return 4.83e-11 * std::pow(c.T300, -0.621) * std::exp(-c.T_K / 1.67e6);
}

// Lepp et al. (2002), Table 1, Nos. 22 and 23. The primary-source entries
// and their temperature ranges are unverified. Holding at the fit minimum
// (0.51 * 44100 = 22491 K) bounds each hot rate and preserves slope continuity.
// The hold likely overestimates hot neutralization.
inline constexpr double kDLiNeutralizationHoldK = 22491.0;

inline double k_D_Li_neutralization(double T_K, double prefactor) {
  const double T = std::min(T_K, kDLiNeutralizationHoldK);
  return prefactor * std::pow(T / 300.0, -0.51) * std::exp(T / 4.41e4);
}

// k_rxn[122] D- + Li+ -> D + Li
inline double r122_Dm_Lip_to_D_Li(const PrimRateContext& c) {
  return k_D_Li_neutralization(c.T_K, 3.71e-7);
}

// k_rxn[123] D+ + Li- -> D + Li
inline double r123_Dp_Lim_to_D_Li(const PrimRateContext& c) {
  return k_D_Li_neutralization(c.T_K, 2.28e-7);
}

// k_rxn[124] e- + Li -> e- + e- + Li+
inline double r124_e_Li_to_2e_Lip(const PrimRateContext& c) {
  return 3.11e-8 * std::pow(c.T300, 0.163) * std::exp(-6.27e4 / c.T_K);
}

// k_rxn[125] e- + Li+ -> e- + e- + Li++
inline double r125_e_Lip_to_2e_Lipp(const PrimRateContext& c) {
  return 5.67e-12 * std::pow(c.T300, 0.715) * std::exp(-8.77e5 / c.T_K);
}

// k_rxn[126] e- + Li++ -> e- + e- + Li+++
inline double r126_e_Lipp_to_2e_Lippp(const PrimRateContext& c) {
  return 1.70e-12 * std::pow(c.T300, 0.709) * std::exp(-1.42e6 / c.T_K);
}

// k_rxn[127] H + H + Li -> H + LiH
inline double r127_2H_Li_to_H_LiH(const PrimRateContext& c) {
  return 2.5e-29 / c.T_K;
}

// k_rxn[128] H + H2 + Li -> H2 + LiH
inline double r128_H_H2_Li_to_H2_LiH(const PrimRateContext& c) {
  return 4.1e-30 / c.T_K;
}

// k_rxn[129] H2 + Li -> H2 + e- + Li+  (delE from the reaction table)
inline double r129_H2_Li_to_H2_e_Lip(const PrimRateContext& c, double delE) {
  constexpr double k_B = phys::k_B;
  return 9.9e-9 * std::sqrt(c.T_K) * std::exp(delE / k_B / c.T_K);
}

}  // namespace prim
}  // namespace ratelaw

// ---------------------------------------------------------------------------
// compute_HHeD_rates  — bind the GA08 H/He/D forward laws to k_rxn[0..99].
//
// This is the full network's reaction->law map: each slot is assigned the
// value of its ratelaw::prim law (a composed model would assign only the slots
// it carries, reusing the same laws).  All numeric content lives in the laws;
// this assembler only wires slot indices to law names.  The Form template
// parameter selects the per-model expression forms (r3, r14, r21, r53).
// ---------------------------------------------------------------------------
// Sink form (kinetics/rates.h): evaluates only the laws the sink keeps.
template <RateForm Form, class K>
inline void compute_HHeD_rates(K& k_rxn, const PrimRateContext& c) {
  namespace rl = ratelaw::prim;

  // ── H, He reactions  k_rxn[0..45] ──────────────────────────────────────
  if (k_rxn.want(rxn::H_e_to_Hp_2e))
    k_rxn[rxn::H_e_to_Hp_2e] = rl::r0_H_e_to_Hp_2e(c);
  if (k_rxn.want(rxn::Hp_rec_caseB))
    k_rxn[rxn::Hp_rec_caseB] = rl::r1_Hp_rec_caseB(c);
  if (k_rxn.want(2)) k_rxn[2] = rl::r2_He_e_to_Hep_2e(c);
  if (k_rxn.want(rxn::Hep_rec)) k_rxn[rxn::Hep_rec] = rl::r3_Hep_rec<Form>(c);
  if (k_rxn.want(4)) k_rxn[4] = rl::r4_Hep_e_to_Hepp_2e(c);
  if (k_rxn.want(rxn::Hepp_rec_caseB))
    k_rxn[rxn::Hepp_rec_caseB] = rl::r5_Hepp_rec_caseB(c);
  if (k_rxn.want(rxn::H_e_to_Hm)) k_rxn[rxn::H_e_to_Hm] = rl::r6_H_e_to_Hm(c);
  if (k_rxn.want(rxn::Hm_H_to_H2_e))
    k_rxn[rxn::Hm_H_to_H2_e] = rl::r7_Hm_H_to_H2_e(c);
  if (k_rxn.want(8)) k_rxn[8] = rl::r8_H_Hp_to_H2p(c);
  if (k_rxn.want(rxn::H2p_H_to_H2_Hp))
    k_rxn[rxn::H2p_H_to_H2_Hp] = rl::r9_H2p_H_to_H2_Hp(c);
  if (k_rxn.want(10)) k_rxn[10] = rl::r10_H2_Hp_to_H2p_H(c);
  if (k_rxn.want(11)) k_rxn[11] = rl::r11_H2_e_to_2H_e(c);
  if (k_rxn.want(12)) k_rxn[12] = rl::r12_H2_H_to_3H(c);
  if (k_rxn.want(rxn::Hm_e_to_H_2e))
    k_rxn[rxn::Hm_e_to_H_2e] = rl::r13_Hm_e_to_H_2e(c);
  if (k_rxn.want(rxn::Hm_Hp_to_2H))
    k_rxn[rxn::Hm_Hp_to_2H] = rl::r14_Hm_Hp_to_2H<Form>(c);
  if (k_rxn.want(15)) k_rxn[15] = rl::r15_Hm_Hp_to_H2p_e(c);
  if (k_rxn.want(16)) k_rxn[16] = rl::r16_H2p_e_to_2H(c);
  if (k_rxn.want(17)) k_rxn[17] = rl::r17_H2p_Hm_to_H2_H(c);
  if (k_rxn.want(rxn::three_H)) k_rxn[rxn::three_H] = rl::r18_three_H(c);
  if (k_rxn.want(19)) k_rxn[19] = rl::r19_2H_H2_to_2H2(c);
  if (k_rxn.want(rxn::H2H2_dis)) k_rxn[rxn::H2H2_dis] = rl::r20_2H2_to_2H_H2(c);
  if (k_rxn.want(21)) k_rxn[21] = rl::r21_H_H_to_H_e_Hp<Form>(c);
  if (k_rxn.want(22)) k_rxn[22] = rl::r22_2H_grain(c);
  if (k_rxn.want(23)) k_rxn[23] = rl::r23_Hep_H2_to_Hp_H_He(c);
  if (k_rxn.want(24)) k_rxn[24] = rl::r24_H2p_He_to_HeHp_H(c);
  if (k_rxn.want(25)) k_rxn[25] = rl::r25_H2p_H2_to_H3p_H(c);
  if (k_rxn.want(26)) k_rxn[26] = rl::r26_H3p_Hm_to_2H2(c);
  if (k_rxn.want(27)) k_rxn[27] = rl::r27_Hep_H_to_Hp_He(c);
  if (k_rxn.want(28)) k_rxn[28] = rl::r28_Hep_Hm_to_H_He(c);
  if (k_rxn.want(rxn::Hep_H2_to_H2p_He))
    k_rxn[rxn::Hep_H2_to_H2p_He] = rl::r29_Hep_H2_to_H2p_He(c);
  if (k_rxn.want(30)) k_rxn[30] = rl::r30_HeHp_H_to_H2p_He(c);
  if (k_rxn.want(31)) k_rxn[31] = rl::r31_HeHp_H2_to_H3p_He(c);
  if (k_rxn.want(32)) k_rxn[32] = rl::r32_H2p_Hm_to_H3p_e(c);
  if (k_rxn.want(33)) k_rxn[33] = rl::r33_H3p_e_to_H2_H(c);
  if (k_rxn.want(34)) k_rxn[34] = rl::r34_H3p_e_to_3H(c);
  if (k_rxn.want(35)) k_rxn[35] = rl::r35_HeHp_e_to_H_He(c);
  if (k_rxn.want(rxn::H2_He_dis))
    k_rxn[rxn::H2_He_dis] = rl::r36_H2_He_to_2H_He(c);
  if (k_rxn.want(rxn::Hm_H_to_2H_e))
    k_rxn[rxn::Hm_H_to_2H_e] = rl::r37_Hm_H_to_2H_e(c);
  if (k_rxn.want(38)) k_rxn[38] = rl::r38_Hm_H2p_to_3H(c);
  if (k_rxn.want(39)) k_rxn[39] = rl::r39_H2_e_to_Hm_H(c);
  if (k_rxn.want(40)) k_rxn[40] = rl::r40_He_Hp_to_Hep_H(c);
  if (k_rxn.want(41)) k_rxn[41] = rl::r41_He_Hm_to_He_H_e(c);
  if (k_rxn.want(42)) k_rxn[42] = rl::r42_2H_He_to_H2_He(c);
  if (k_rxn.want(43)) k_rxn[43] = rl::r43_H_H2p_to_H3p(c);
  if (k_rxn.want(44)) k_rxn[44] = rl::r44_H2_Hp_to_H3p(c);
  if (k_rxn.want(45)) k_rxn[45] = rl::r45_He_Hp_to_HeHp(c);

  // ── D reactions  k_rxn[46..99] ─────────────────────────────────────────
  if (k_rxn.want(46)) k_rxn[46] = rl::r46_HD_e_to_H_D_e(c);
  if (k_rxn.want(47)) k_rxn[47] = rl::r47_HD_He_to_H_D_He(c);
  if (k_rxn.want(48)) k_rxn[48] = rl::r48_HD_H2_to_H_D_H2(c);
  if (k_rxn.want(49)) k_rxn[49] = rl::r49_HD_H_to_2H_D(c);
  if (k_rxn.want(50)) k_rxn[50] = rl::r50_Dp_rec(c);
  if (k_rxn.want(51)) k_rxn[51] = rl::r51_D_Hp_to_Dp_H(c);
  if (k_rxn.want(52)) k_rxn[52] = rl::r52_Dp_H_to_D_Hp(c);
  if (k_rxn.want(53)) k_rxn[53] = rl::r53_D_H_to_HD<Form>(c);
  if (k_rxn.want(54)) k_rxn[54] = rl::r54_D_H2_to_H_HD(c);
  if (k_rxn.want(55)) k_rxn[55] = rl::r55_HDp_H_to_Hp_HD(c);
  if (k_rxn.want(56)) k_rxn[56] = rl::r56_Dp_H2_to_Hp_HD(c);
  if (k_rxn.want(57)) k_rxn[57] = rl::r57_HD_H_to_H2_D(c);
  if (k_rxn.want(58)) k_rxn[58] = rl::r58_HD_Hp_to_H2_Dp(c);
  if (k_rxn.want(59)) k_rxn[59] = rl::r59_D_Hp_to_HDp(c);
  if (k_rxn.want(60)) k_rxn[60] = rl::r60_Dp_H_to_HDp(c);
  if (k_rxn.want(61)) k_rxn[61] = rl::r61_HDp_e_to_H_D(c);
  if (k_rxn.want(62)) k_rxn[62] = rl::r62_D_e_to_Dm(c);
  if (k_rxn.want(63)) k_rxn[63] = rl::r63_Dp_Dm_to_2D<Form>(c);
  if (k_rxn.want(64)) k_rxn[64] = rl::r64_Hp_Dm_to_D_H<Form>(c);
  if (k_rxn.want(65)) k_rxn[65] = rl::r65_Hm_D_to_H_Dm(c);
  if (k_rxn.want(66)) k_rxn[66] = rl::r66_Dm_H_to_D_Hm(c);
  if (k_rxn.want(67)) k_rxn[67] = rl::r67_Dm_H_to_HD_e(c);
  if (k_rxn.want(68)) k_rxn[68] = rl::r68_D_e_to_Dp_2e(c);
  if (k_rxn.want(69)) k_rxn[69] = rl::r69_Hep_D_to_Dp_He(c);
  if (k_rxn.want(70)) k_rxn[70] = rl::r70_He_Dp_to_D_Hep(c);
  if (k_rxn.want(71)) k_rxn[71] = rl::r71_H2p_D_to_HDp_H(c);
  if (k_rxn.want(72)) k_rxn[72] = rl::r72_HDp_D_to_HD_Dp(c);
  if (k_rxn.want(73)) k_rxn[73] = rl::r73_HDp_H_to_H2p_D(c);
  if (k_rxn.want(74)) k_rxn[74] = rl::r74_HD_e_to_H_Dm(c);
  if (k_rxn.want(75)) k_rxn[75] = rl::r75_HD_e_to_D_Hm(c);
  if (k_rxn.want(76)) k_rxn[76] = rl::r76_Hp_Dm_to_HDp_e(c);
  if (k_rxn.want(77)) k_rxn[77] = rl::r77_Dp_Hm_to_HDp_e(c);
  if (k_rxn.want(78)) k_rxn[78] = rl::r78_Dm_e_to_D_2e(c);
  if (k_rxn.want(79)) k_rxn[79] = rl::r79_Dm_H_to_D_H_e(c);
  if (k_rxn.want(80)) k_rxn[80] = rl::r80_Dm_He_to_D_He_e(c);
  if (k_rxn.want(81)) k_rxn[81] = rl::r81_Dp_Hm_to_D_H<Form>(c);
  if (k_rxn.want(82)) k_rxn[82] = rl::r82_H2p_Dm_to_H2_D(c);
  if (k_rxn.want(83)) k_rxn[83] = rl::r83_H2p_Dm_to_2H_D(c);
  if (k_rxn.want(84)) k_rxn[84] = rl::r84_HDp_Hm_to_HD_H(c);
  if (k_rxn.want(85)) k_rxn[85] = rl::r85_HDp_Hm_to_D_2H(c);
  if (k_rxn.want(86)) k_rxn[86] = rl::r86_HDp_Dm_to_HD_D(c);
  if (k_rxn.want(87)) k_rxn[87] = rl::r87_HDp_Dm_to_2D_H(c);
  if (k_rxn.want(88)) k_rxn[88] = rl::r88_Hep_Dm_to_He_D(c);
  if (k_rxn.want(89)) k_rxn[89] = rl::r89_D_H2p_to_H2_Dp(c);
  if (k_rxn.want(90)) k_rxn[90] = rl::r90_H2p_D_to_HD_Hp(c);
  if (k_rxn.want(91)) k_rxn[91] = rl::r91_HDp_H_to_H2_Dp(c);
  if (k_rxn.want(92)) k_rxn[92] = rl::r92_H2_Dp_to_H2p_D(c);
  if (k_rxn.want(93)) k_rxn[93] = rl::r93_H2_Dp_to_HDp_H(c);
  if (k_rxn.want(94)) k_rxn[94] = rl::r94_HD_Hp_to_HDp_H(c);
  if (k_rxn.want(95)) k_rxn[95] = rl::r95_HD_Hp_to_H2p_D(c);
  if (k_rxn.want(96)) k_rxn[96] = rl::r96_HD_Dp_to_HDp_D(c);
  if (k_rxn.want(97)) k_rxn[97] = rl::r97_HD_Hep_to_HDp_He(c);
  if (k_rxn.want(98)) k_rxn[98] = rl::r98_HD_Hep_to_He_Hp_D(c);
  if (k_rxn.want(99)) k_rxn[99] = rl::r99_HD_Hep_to_He_H_Dp(c);

  // (No zero-forcing here — each caller applies its own set.)
}

template <RateForm Form, int N_react>
inline void compute_HHeD_rates(std::array<double, 2 * N_react>& k_rxn_array,
                               const PrimRateContext& c) {
  DirectRates<N_react> k{k_rxn_array};
  compute_HHeD_rates<Form>(k, c);
}

// ---------------------------------------------------------------------------
// compute_CR_rates_prim — CR + CR-photo reactions for the primordial network.
//
// Writes the 9 CR channel rates into k_rxn[cr_base + 0..8].  cr_base defaults to
// the full network's CR block head (k_rxn[130..138]); the compact
// Nakauchi2019_Minimal passes its own CR-block head so the same channel set is
// emitted at its compact slots.
// ---------------------------------------------------------------------------
template <int N_react>
inline void compute_CR_rates_prim(std::array<double, 2 * N_react>& k_rxn,
                                  double zeta,
                                  int cr_base = zero_metal::slot::cr_begin) {
  constexpr double zeta_ref = 1.36e-17;
  double zeta_ratio = zeta / zeta_ref;
  constexpr double omega = model::cr_photo_albedo;

  k_rxn[cr_base + 0] = 5.98e-18 * zeta_ratio;
  k_rxn[cr_base + 1] = 2.86e-19 * zeta_ratio;
  k_rxn[cr_base + 2] = 1.20e-17 * zeta_ratio;
  k_rxn[cr_base + 3] = 1.30e-18 * zeta_ratio;
  k_rxn[cr_base + 4] = 3.90e-21 * zeta_ratio;
  k_rxn[cr_base + 5] = 6.50e-18 * zeta_ratio;
  k_rxn[cr_base + 6] = 1.3e-17 * zeta_ratio * 0.2 / (1.0 - omega);
  k_rxn[cr_base + 7] = 1.3e-17 * zeta_ratio * 250.0 / (1.0 - omega);
  k_rxn[cr_base + 8] = 1.3e-17 * zeta_ratio * 0.2 / (1.0 - omega);
}

}  // namespace arche
