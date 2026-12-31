// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "kinetics/hydrogen_excitation.h"
#include "kinetics/reaction_index.h"
#include "core/exp_range.h"
#include "core/state.h"
#include "kinetics/partition_function.h"
#include "cooling/gas_opacity.h"  // gas_planck_means (ContEmission::abundances_tau)
#include "kinetics/rates.h"
#include "kinetics/topology.h"
#include "model_traits.h"
#include "models/metal_grain/partition_function_metal.h"
#include "models/metal_grain/reaction_metal.h"
#include "models/primordial/minimal.h"  // zero_metal_minimal::loop, cr slots
#include "models/primordial/partition_function_prim.h"
#include "models/primordial/rate_laws.h"

// ---------------------------------------------------------------------------
// rate_kernel.h
//
// Model-parameterised reaction-rate kernel.  Assembles each model's forward
// and reverse rate coefficients from the shared rate primitives and the
// per-model forward laws, then turns k_rxn and the abundance vector into
// dy/dt and the Jacobian for the Newton solver.
//
// Provides:
//   compute_base_rates<Model>(...) — forward + reverse rate coefficients
//                                    k_rxn[0..2*N_react-1].
//   compute_rates<Model>(...)      — dy/dt (r_f) and Jacobian (dr_fdy) from
//                                    k_rxn and the abundance vector y.
//   compute_rhs<Model>(...)        — dy/dt (r_f) alone.
//   compute_jacobian<Model>(...)   — the Jacobian (dr_fdy) alone.
//
// All rate coefficients in CGS (cm³/s or cm⁶/s for 3-body). k_rxn indexing:
// k_rxn[num-1] = forward, k_rxn[num-1+N_react] = reverse (1-based num).
// ---------------------------------------------------------------------------

namespace arche {

// ---------------------------------------------------------------------------
// apply_photo_reverse_mix — PhotoReverseField::Mix (core/state.h) for the
// metal_grain reaction table, through the rate sink of metal_base_rates (so it
// acts on the reactions the sink keeps).  Called right after
// compute_reverse_loop_into, which has written the Tgas reverse of every
// photon-emitting reaction (p3 == IDX_PHOTON) of the standard block,
//     k_rev = e1 k_f(T) K(T),  e1 = field_dilution(tau_cnt),
// i.e. the photodestruction rate in a field e1 B(T).  Mix replaces the
// source B(T) by the source function of what emits,
//     [kappa_gas B(T) + kappa_gr B(T_gr)] / (kappa_gas + kappa_gr),
// kappa_gas = eval_opacity(T, rho) and kappa_gr = kp_gr(rho, T_gr) x grain
// amount (the two opacities of tau_cnt).  The photodestruction rate in a
// field B(T_r) is taken as k_f(T_r) K(T_r), the detailed-balance reverse at
// T_r; this assumes that the rate depends on the radiation temperature only
// (exact for a photodetachment or photoionisation cross-section that does
// not depend on the gas state; for a molecule it puts the internal levels at
// T_r instead of T).  Then
//     k_rev = (1 - w_gr) k_rev(Tgas) + w_gr e1 k_f(T_gr) K(T_gr),
//     w_gr = kappa_gr / (kappa_gas + kappa_gr).
// Only the photon reactions are evaluated at T_gr: the forward laws
// (compute_HHeD_rates, compute_metal_rates, compute_Li_rates,
// compute_KNaMg_rates, i.e. the slots 0..829 that hold every photon-emitting
// reaction of the metal table) and the partition functions at T_gr, and
// the equilibrium constants of the photon rows; no grain-surface rates and no
// reverse of the other rows.
//   * Nothing changes (bit for bit) when T_gr == T (the field is then B(T)),
//     tau_cnt = 0 (the reverse is 0), kappa_gr = 0, or a row's forward
//     coefficient at T is 0 (its reverse stays 0, e.g. a reaction switched
//     off).  T_gr > T (grains heated above the gas, e.g. by the CMB at high
//     redshift or by an external field) takes the same formula.
//   * The forward laws are fits for the gas temperature range; at T_gr they
//     may leave their range.  A term k_f(T_gr) K(T_gr) that is not finite and
//     positive is taken as 0 (K(T_gr) contains exp(-dE / k_B T_gr), which is
//     already 0 in double precision for dE / k_B T_gr > 745).  Where T_gr <
//     T the term is also bounded by the Tgas reverse k_f(T) K(T): B_nu(T_gr)
//     < B_nu(T) at every frequency, so a photodestruction rate whose
//     cross-section does not depend on the gas state cannot be larger in the
//     cooler field.  This bound removes a finite but extrapolated value of a
//     fit below its range.
//   * Approximations: the weights w_gr, w_gas and tau use grey (Planck-mean)
//     opacities, not the opacities at the frequencies of a given
//     cross-section (e.g. above the 0.75 eV threshold of H- photodetachment).
//     T_gr is the grain temperature of the evaluation (params.T_gr_K, set by
//     integ::base_rates from the continuum solve at this T), and kappa_gr and
//     tau_cnt are the values metal_base_rates computes from it.
//   * The source function is that of GrainBalance::EmitterField, but the
//     dilution is not: the photon reverses keep 1 - exp(-tau) (accurate in
//     the optically thin limit, where the field is proportional to tau), the
//     grain balance uses 1 - beta, the reabsorbed fraction implied by the
//     escape fraction of the cooling.  The two are different approximations
//     of the internal field, not one field.
// ---------------------------------------------------------------------------
template <class K, class WantSp>
inline void apply_photo_reverse_mix(
    K& k_rxn, double nH, double T_K, double tau_cnt, double kappa_gas,
    double kappa_gr, const ChemParams& params, const MetalGrainTable& tbl,
    WantSp want_sp,
    const hydrogen_excitation::AtomicFractions* h_levels = nullptr,
    bool emissivity_mix = false) {
  constexpr int N_sp = metal_grain::N_sp;
  constexpr int N_react = metal_grain::N_react;
  constexpr int IDX_PH = MetalGrainTable::IDX_PHOTON;
  if (!emissivity_mix && params.photo_reverse_field != PhotoReverseField::Mix) return;
  const double T_r = params.T_gr_K;
  if (T_r == T_K || tau_cnt <= 0.0) return;
  const double kappa_sum = kappa_gas + kappa_gr;
  if (!(kappa_gr > 0.0) || !(kappa_sum > 0.0)) return;
  const double w_gr = kappa_gr / kappa_sum;
  const double ln_e1 = std::log(field_dilution(tau_cnt));

  // The photon rows the loop below takes (kept by the sink, forward coefficient
  // at T nonzero): only their forward coefficients at T_r and the partition
  // functions of their species are needed.  The forward laws read no other slot,
  // so each of those coefficients is the value of the law however many others
  // are evaluated.
  static thread_local std::array<int, 2 * N_react> map_r = [] {
    std::array<int, 2 * N_react> m;
    m.fill(-1);
    return m;
  }();
  static thread_local std::array<double, 2 * N_react> k_r;
  std::array<int, 830> rows;
  int n_rows = 0;
  std::array<bool, N_sp + 3> used{};
  const int* const kept = k_rxn.kept_rows();
  const int n_iter = kept ? k_rxn.n_kept_rows() : metal_grain::loop::n_std;
  for (int it = 0; it < n_iter; ++it) {
    const int ire = kept ? kept[it] : it;
    const auto& rx = tbl.reactions[ire];
    if (rx.products[2] != IDX_PH) continue;
    const int num = rx.num;
    if (num < 1 || num > 830) continue;
    const int n = num - 1;
    if (!k_rxn.want(n) || !k_rxn.want(n + N_react)) continue;
    if (k_rxn[n] == 0.0) continue;
    rows[n_rows++] = n;
    map_r[n] = n;
    for (int s : rx.reactants) used[s] = true;
    for (int s : rx.products) used[s] = true;
  }
  if (n_rows == 0) return;

  // Forward coefficients at T_r into a scratch array (the gas state nH and
  // the H, H2, He abundances of params enter the LTE blends of the context
  // as in metal_base_rates).
  // Slots no law writes (a reaction with no forward law) read
  // as 0; such a row has k_f(T) = 0 too and is skipped below.
  for (int i = 0; i < n_rows; ++i) k_r[rows[i]] = 0.0;
  MappedRates k_at_r{k_r.data(), map_r.data()};
  const PrimRateContext c = build_prim_context(
      T_r, nH, params.H, params.H2, params.He, tbl.reactions[21].delE);
  compute_HHeD_rates<Nakauchi2021::rate_form>(k_at_r, c);
  compute_metal_rates(k_at_r, T_r, c.T300);
  compute_Li_rates(k_at_r, T_r, c.T300, tbl.reactions[634].delE);
  compute_KNaMg_rates(k_at_r, T_r, c.T300, tbl.reactions[576].delE,
                      tbl.reactions[591].delE);
  for (int i = 0; i < n_rows; ++i) map_r[rows[i]] = -1;

  std::array<double, N_sp + 3> pf_r;
  eval_metal_partition_functions<N_sp, N_react>(
      T_r, tbl, pf_r, [&](int i) { return used[i] && want_sp(i); });
  const double lnC1_base_r = std::log(2.0 * phys::pi * phys::k_B * T_r /
                                      (phys::h_P * phys::h_P));
  // ln pf_r of a species, taken once per call on first use.
  std::array<double, N_sp + 3> lnpf_r;
  lnpf_r.fill(std::numeric_limits<double>::quiet_NaN());
  auto ln_pf_r = [&](int i) {
    if (arche::is_nan(lnpf_r[i])) lnpf_r[i] = std::log(pf_r[i]);
    return lnpf_r[i];
  };

  for (int it = 0; it < n_iter; ++it) {
    const int ire = kept ? kept[it] : it;
    const auto& rx = tbl.reactions[ire];
    if (rx.products[2] != IDX_PH) continue;
    const int num = rx.num;
    if (num < 1 || num > 830) continue;
    const int n = num - 1;
    if (!k_rxn.want(n) || !k_rxn.want(n + N_react)) continue;
    if (k_rxn[n] == 0.0) continue;
    const double kf_r = k_r[n];
    double k_gr_term = 0.0;
    if (arche::is_finite(kf_r) && kf_r > 0.0) {
      // ln K(T_r), the expression of compute_reverse_loop_into (MetalGrain).
      const double lnK_r =
          1.5 * (rx.n_reactants - rx.n_products) * lnC1_base_r +
          ln_cmass<N_react>(ire, rx.Cmass) + ln_pf_r(rx.reactants[0]) +
          ln_pf_r(rx.reactants[1]) + ln_pf_r(rx.reactants[2]) -
          ln_pf_r(rx.products[0]) - ln_pf_r(rx.products[1]) -
          ln_pf_r(rx.products[2]) - rx.delE / (phys::k_B * T_r);
      k_gr_term = exp_or_zero(std::log(kf_r) + lnK_r + ln_e1);
      if (!arche::is_finite(k_gr_term)) k_gr_term = 0.0;
      // PhotoReverseLevels::populations: the case-B reverse by level, b_n
      // against LTE at T_r (the gas part was weighted at T before this call).
      if (h_levels && n == rxn::Hp_rec_caseB &&
          params.photo_reverse_levels == PhotoReverseLevels::populations)
        k_gr_term =
            hydrogen_excitation::weigh_recombination_reverse(k_gr_term, *h_levels, T_r);
      // Monotone bound in the radiation temperature (see above).
      if (!emissivity_mix && T_r < T_K) k_gr_term = std::min(k_gr_term, k_rxn[n + N_react]);
    }
    k_rxn[n + N_react] = (1.0 - w_gr) * k_rxn[n + N_react] + w_gr * k_gr_term;
  }
}

// Rows (1-based) whose forward and reverse metal_endothermic_rates sets as pairs.
inline constexpr int kRowHmCO = 230;    // H- + CO <-> HCO + e-
inline constexpr int kRowHpH2CO = 540;  // H+ + H2CO <-> H + H2 + CO+

template <class K>
void metal_endothermic_rates(K& k_rxn, double T_K, double T300,
                            const MetalGrainTable& tbl,
                            const std::array<double, metal_grain::N_sp + 3>& pf) {
  constexpr int N_react = metal_grain::N_react;
  using namespace phys;
  for (const int row : {kRowHmCO, kRowHpH2CO}) {
    const int slot = row - 1;
    const int reverse = slot + N_react;
    if (!k_rxn.want(slot) && !k_rxn.want(reverse)) continue;

    const auto& reaction = tbl.reactions[slot];
    // ln B is the expression of compute_reverse_loop_into without -delE/(k_B T).
    const double theta_over_T = -reaction.delE / (k_B * T_K);
    const double lnC1 = 1.5 * (reaction.n_reactants - reaction.n_products) *
                        std::log(2.0 * pi * k_B * T_K / (h_P * h_P));
    const auto& r = reaction.reactants;
    const auto& p = reaction.products;
    const double lnCpf = std::log(pf[r[0]]) + std::log(pf[r[1]]) + std::log(pf[r[2]]) -
                         std::log(pf[p[0]]) - std::log(pf[p[1]]) - std::log(pf[p[2]]);
    const double lnB = lnC1 + ln_cmass<N_react>(slot, reaction.Cmass) + lnCpf;

    double ln_forward, ln_reverse;
    if (row == kRowHmCO) {
      // The 300 K detachment rate (Martinez et al. 2010, Table 1) implies
      // a reverse above the Maxwell-averaged s-wave limit. Only the singlet
      // of e- + HCO(2A') correlates with H-(1S) + CO(1Sigma+).
      const double cap = 0.25 * hbar * hbar *
                         std::sqrt(2.0 * pi / (m_e * m_e * m_e * k_B * T_K));
      const double lnKb = lnB + theta_over_T;
      ln_reverse = std::min(std::log(2.00e-11) + lnKb, std::log(cap));
      ln_forward = ln_reverse - lnKb;
    } else {
      // The endothermic CO+ branch of D+ + H2CO (Sen et al. 1992, Table 1)
      // supplies the prefactor. The thermal forward rate pays the Boltzmann
      // cost, which cancels in the three-body reverse by detailed balance.
      const double lnF = std::log(1.06e-9) - 0.5 * std::log(T300);
      ln_forward = lnF - theta_over_T;
      ln_reverse = lnF + lnB;
    }
    if (k_rxn.want(slot)) k_rxn[slot] = exp_or_zero(ln_forward);
    if (k_rxn.want(reverse)) k_rxn[reverse] = exp_or_zero(ln_reverse);
  }
}

// ---------------------------------------------------------------------------
// metal_base_rates
//
// Forward + reverse rate coefficients of the metal_grain network (full table
// `tbl`), written through a rate sink (kinetics/rates.h) and addressed by the full
// network's indices.  Every law, reverse rate and correction is evaluated only for
// an index the sink keeps, and the partition functions only for the species
// want_sp(i) asks for.  The full network (Nakauchi2021) passes DirectRates and every
// species; the compact Nakauchi2021_Minimal passes its full->compact slot map and its
// own species, so it evaluates exactly its kept reactions with the full network's
// laws (the same expressions, in the same order).
// ---------------------------------------------------------------------------
template <class K, class WantSp>
void metal_base_rates(double nH, double T_K, double mu,
                      const ChemParams& params, const MetalGrainTable& tbl,
                      K& k_rxn, WantSp want_sp, double cnt_column,
                      const ContinuumPhotons* photons = nullptr) {
  constexpr int N_sp = metal_grain::N_sp;
  constexpr int N_react = metal_grain::N_react;
  constexpr double k_B = phys::k_B;
  constexpr double h_P = phys::h_P;
  constexpr double pi = phys::pi;
  constexpr double G = phys::G;
  constexpr double m_p = phys::m_p;
  auto zero = [&](int i) {
    if (k_rxn.want(i)) k_rxn[i] = 0.0;
  };

  // Species-independent intermediates (temperature powers, LTE critical
  // densities, LTE/low-density blend sub-rates) built once and shared by the
  // forward rate laws and the reverse / LTE-correction step below.
  PrimRateContext c = build_prim_context(T_K, nH, params.H, params.H2,
                                         params.He, tbl.reactions[21].delE);
  double T300 = c.T300;
  double crit_ratio = c.crit_ratio;
  double crit_ratio_HD = c.crit_ratio_HD;

  // rho — parenthesization preserved per model for FP bit identity
  double rho = nH * params.mass_factor_per_h_nucleus * m_p;

  // The Jeans length sets the line escape of the H level populations only.
  double lmbd_J = std::sqrt(pi * k_B * T_K / (G * mu * m_p * rho));
  double kap, k_gr, tau_cnt;
  if (photons) {
    kap = photons->gas;
    k_gr = photons->dust;
    tau_cnt = photons->tau;
  } else {
    kap = detail::eval_opacity(T_K, rho);
    k_gr = detail::kp_gr(rho, params.T_gr_K) * params.Z_metal *
           dust_per_gram_factor(params.mass_factor_per_h_nucleus);
    tau_cnt = (kap + k_gr) * cnt_column;
  }

  std::array<double, N_sp + 3> pf;
  eval_metal_partition_functions<N_sp, N_react>(T_K, tbl, pf, want_sp);

  // -----------------------------------------------------------------------
  // H/He/D forward rates (k_rxn[0..99], shared GA08 network)
  // -----------------------------------------------------------------------
  compute_HHeD_rates<Nakauchi2021::rate_form>(k_rxn, c);
  if (params.dplus_h2_rate != DplusH2Rate::ga08)  // after the forward laws, see dplus_h2_constant
    k_rxn[56] = ratelaw::prim::dplus_h2_constant(params.dplus_h2_rate);

  // Zero-forcing (common H/He)
  zero(10);
  zero(12);
  zero(19);
  // H2+ + He <-> H + HeH+ is evaluated in the exothermic direction, row 31 (GS09
  // TR37); row 25 follows from it by detailed balance.  The fit of row 25 (GS09
  // TR33) has an activation temperature below |dE|/k_B = 9749 K.
  zero(24);
  zero(39);
  zero(40);
  zero(42);

  // Zero-forcing (D)
  zero(52);
  zero(57);
  zero(58);
  zero(66);
  zero(70);
  zero(73);
  zero(74);
  zero(92);
  zero(93);
  zero(94);
  zero(95);
  zero(96);

  // Blend sub-rates shared with the reverse / LTE-correction step below.
  double k12LTE = c.k12LTE;
  double k13v0 = c.k13v0;
  double k21LTE = c.k21LTE;
  double k37LTE = c.k37LTE;
  double k40v0 = c.k40v0;
  double k75v0 = c.k75v0;

  // Metal reactions k_rxn[100..542] + k_rxn[600..644]
  compute_metal_rates(k_rxn, T_K, T300);
  // Before the reverse loop, so each reverse follows its forward.
  apply_water_chain_rate22(k_rxn, T300, params.water_chain_rate22);
  // Li reactions k_rxn[800..829]
  compute_Li_rates(k_rxn, T_K, T300, tbl.reactions[634].delE);
  // K, Na, Mg reactions k_rxn[700..729]
  compute_KNaMg_rates(k_rxn, T_K, T300, tbl.reactions[576].delE,
                      tbl.reactions[591].delE);

  // -----------------------------------------------------------------------
  // Reverse rates via detailed balance.  lnKeqb starts as NaN: the loop fills the
  // ordinary kept reactions, and a correction below that read any other would yield NaN.
  // -----------------------------------------------------------------------
  std::array<double, N_react> lnKeqb;
  lnKeqb.fill(std::numeric_limits<double>::quiet_NaN());
  compute_reverse_loop_into<RateForm::MetalGrain, N_sp, N_react, kRowHmCO, kRowHpH2CO>(
      k_rxn, T_K, tau_cnt, metal_grain::loop::n_std, tbl, pf, lnKeqb);
  metal_endothermic_rates(k_rxn, T_K, T300, tbl, pf);
  const auto h_levels = hydrogen_excitation::correct<N_react>(
      k_rxn, lnKeqb, T_K, nH, rho, lmbd_J, params, rxn::mutual_neutralization,
      rxn::dissociative_recombination, rxn::HeHp_e_to_H_He);
  // Entrance levels of the case-B photon reverse (PhotoReverseLevels).
  hydrogen_excitation::weight_photo_reverses<N_react>(k_rxn, h_levels, T_K,
                                                      params, rxn::Hp_rec_caseB);
  // Radiation field of the photon reverses (PhotoReverseField); a no-op for
  // Tgas (the default before Mix).  With Mix the grain term of the case-B reverse
  // is weighted at T_gr.
  apply_photo_reverse_mix(k_rxn, nH, T_K, tau_cnt, kap, k_gr, params, tbl,
                          want_sp, &h_levels, photons != nullptr);

  // -----------------------------------------------------------------------
  // Post-reverse LTE/low-density corrections
  // -----------------------------------------------------------------------
  const double lnC1_base = std::log(2.0 * pi * k_B * T_K / (h_P * h_P));

  // Reaction 273 special case (4-body)
  if (k_rxn.want(272 + N_react)) {
    constexpr double Cm273 = 1.01e71;
    constexpr double dE273 = 7.80e-12;
    double lnC1_273 = -3.0 * lnC1_base;
    double lnCpf_273 = std::log(pf[8]) + std::log(pf[21]) - std::log(pf[0]) -
                       std::log(pf[1]) - std::log(pf[7]) - std::log(pf[24]);
    double lnK273 =
        lnC1_273 + std::log(Cm273) + lnCpf_273 - dE273 / (k_B * T_K);
    k_rxn[272 + N_react] = exp_or_zero(std::log(k_rxn[272]) + lnK273);
  }

  // k_rxn(8+N_react): H- + H -> H2 + e reverse
  if (k_rxn.want(rxn::Hm_H_to_H2_e + N_react)) {
    double k40LTE = exp_or_zero(std::log(k_rxn[rxn::Hm_H_to_H2_e]) +
                             lnKeqb[rxn::Hm_H_to_H2_e]);
    k_rxn[rxn::Hm_H_to_H2_e + N_react] = lte_blend(k40v0, k40LTE, crit_ratio);
  }

  // k_rxn(12+N_react)
  if (k_rxn.want(11 + N_react)) {
    double lnk12rev = std::log(k12LTE) + lnKeqb[11];
    k_rxn[11 + N_react] = exp_or_zero(lnk12rev);
  }

  // k_rxn(19+N_react)
  if (k_rxn.want(rxn::three_H + N_react)) {
    double k13LTE_rev =
        exp_or_zero(std::log(k_rxn[rxn::three_H]) + lnKeqb[rxn::three_H]);
    k_rxn[rxn::three_H + N_react] = lte_blend(k13v0, k13LTE_rev, crit_ratio);
  }

  // k_rxn(21+N_react)
  if (k_rxn.want(rxn::H2H2_dis + N_react)) {
    double lnk21rev = std::log(k21LTE) + lnKeqb[rxn::H2H2_dis];
    k_rxn[rxn::H2H2_dis + N_react] = exp_or_zero(lnk21rev);
  }

  // k_rxn(37+N_react)
  if (k_rxn.want(rxn::H2_He_dis + N_react)) {
    double lnk37rev = std::log(k37LTE) + lnKeqb[rxn::H2_He_dis];
    k_rxn[rxn::H2_He_dis + N_react] = exp_or_zero(lnk37rev);
  }

  // k_rxn(47+N_react)
  if (k_rxn.want(46 + N_react)) {
    double k47LTE_val = exp_or_zero(std::log(k_rxn[46]) + lnKeqb[46]);
    double k47v0_val =
        5.09e-9 * std::pow(T_K, 0.128) * exp_or_zero(-103258.0 / T_K);
    k_rxn[46 + N_react] = lte_blend(k47v0_val, k47LTE_val, crit_ratio_HD);
  }

  // k_rxn(48+N_react)
  if (k_rxn.want(47 + N_react)) {
    double lnk48rev = std::log(k37LTE) + lnKeqb[47];
    k_rxn[47 + N_react] = exp_or_zero(lnk48rev);
  }

  // k_rxn(49+N_react)
  if (k_rxn.want(48 + N_react)) {
    double lnk49rev = std::log(k21LTE) + lnKeqb[48];
    k_rxn[48 + N_react] = exp_or_zero(lnk49rev);
  }

  // k_rxn(50): HD + H -> 2H + D and its reverse 2H + D -> HD + H.  The
  // three-body formation (reverse) is taken equal to 3H -> H2 + H (row 19); the
  // LTE value of the forward rate follows from it by detailed balance, so the
  // pair is in detailed balance in the LTE limit.  (Taking the H2 LTE
  // dissociation rate for HD instead, k19 K_eq(19) K_eq(50), made the formation
  // K_eq(19) K_eq(50) = 94 times k19 at 106 K through the larger HD binding
  // energy; the GA08 LTE fit c.k13LTE gave k_fwd/(k_rev K_eq) = 472 at 1000 K.)
  if (k_rxn.want(49) || k_rxn.want(49 + N_react)) {
    const double kHD_form = k_rxn[rxn::three_H];
    const double kHD_LTE = exp_or_zero(std::log(kHD_form) - lnKeqb[49]);
    if (k_rxn.want(49)) k_rxn[49] = lte_blend(k13v0, kHD_LTE, crit_ratio_HD);
    if (k_rxn.want(49 + N_react)) k_rxn[49 + N_react] = kHD_form;
  }

  // k_rxn(68+N_react)
  if (k_rxn.want(67 + N_react)) {
    double k75LTE_val = exp_or_zero(std::log(k_rxn[67]) + lnKeqb[67]);
    k_rxn[67 + N_react] = lte_blend(k75v0, k75LTE_val, crit_ratio_HD);
  }

  // Suppress He ionization reversal at low crit_ratio
  if (crit_ratio < 1.0) {
    zero(0 + N_react);
    zero(2 + N_react);
  }

  // Grain rates
  compute_grain_rates(k_rxn, T_K, params.T_gr_K, rho, nH, params.Z_metal,
                      params.J_H2, params.J_H2O, params.J_tot, params.zeta,
                      params.T_cr_desorp, params.mass_factor_per_h_nucleus);

  // CR rates
  compute_CR_rates_metal(k_rxn, params.zeta, T300);
}

// ---------------------------------------------------------------------------
// compute_base_rates<Model>
//
// Computes all rate coefficients k_rxn[0..2*N_react-1].
//   k_rxn[num-1]            = forward rate for reaction num (1-based)
//   k_rxn[num-1 + N_react]  = reverse rate (computed from detailed balance)
// cnt_column is ChemShielding::cnt_column [g cm^-2], the column of the photo reverses'
// depth; it has no default, so that no caller leaves it out. With `photons` (the grain
// mixture, whose depth is already on that column) it is not read.
// ---------------------------------------------------------------------------
// Photon depth tau_cnt of the photo reverses of the models without grains, whose
// coefficient is k_f K (1 - e^-tau_cnt) (kinetics/rates.h field_dilution), on the
// column of the continuum cooling, ChemShielding::cnt_column [g cm^-2] (0: no internal
// field, every photo reverse is 0):
//   lte_table, abundances: kappa_gas (detail::eval_opacity) x column, the local field
//     taken as (1 - e^-tau) B_nu(T).
//   abundances_tau (and model_default): the field J = (1 - e^-tau_P) S with the grey
//     source function S = B kappa_P,em / kappa_P (gas_planck_means: kappa_P the Planck
//     mean absorption at the abundances, kappa_P,em the Planck mean of the emission
//     at the abundances from the same cross sections), tau_P = kappa_P x column:
//     1 - e^-tau_cnt = min(1, (1 - e^-tau_P) kappa_P,em / kappa_P). Thin, the factor
//     is kappa_P,em x column (the photons the gas emits, whatever the absorbers'
//     abundances); at LTE abundances kappa_P,em = kappa_P and it is 1 - e^-tau_P. The
//     cap at 1 keeps the field at most B(T). The source function is grey: one S / B
//     for every photo reverse, not the departure of each reaction. The abundances are
//     those the integrator copied into params (H, H2 = 2 y[H2], He,
//     electron_fraction, Hm, Hp).
inline double prim_photon_tau(double nH, double T_K, double rho, double column,
                              const ChemParams& params) {
  const GasPlanckMeans k = gas_planck_means(
      T_K, rho, params.H * nH, params.Hp * nH, params.electron_fraction * nH,
      params.Hm * nH, 0.5 * params.H2 * nH, params.He * nH);
  const double tP = k.kP * column;
  // (1 - e^-tau_P) / kappa_P, with its limit column at kappa_P -> 0
  const double g = tP > 1.0e-8 ? -std::expm1(-tP) / k.kP : column * (1.0 - 0.5 * tP);
  const double f = std::fmin(1.0, k.kP_em * g);
  return f < 1.0 ? -std::log1p(-f) : 700.0;
}

template <class Model>
void compute_base_rates(double nH, double T_K, double mu,
                        const ChemParams& params,
                        const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                        std::array<double, 2 * Model::N_react>& k_rxn,
                        double cnt_column,
                        const ContinuumPhotons* photons = nullptr) {
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;

  k_rxn.fill(0.0);

  constexpr double k_B = phys::k_B;
  constexpr double pi = phys::pi;
  constexpr double G = phys::G;
  constexpr double m_p = phys::m_p;

  // ── Compact primordial model (Nakauchi2019_Minimal): a first-class composed
  //    model with its own 15-species / 24-reaction table.  Each kept reaction
  //    binds to the shared ratelaw::prim law; the generic detailed-balance
  //    reverse loop and the three retained LTE/low-density reverse blends
  //    complete k_rxn.  Returns before the full-network path, whose preamble
  //    indexes reaction slots that do not exist in the compact table. ──
  if constexpr (Model::is_compact_prim) {
    namespace rl = ratelaw::prim;
    PrimRateContext cc =
        build_prim_context(T_K, nH, params.H, params.H2, params.He, 0.0);
    double rho = nH * (params.mass_factor_per_h_nucleus * m_p);
    double lmbd_J = std::sqrt(pi * k_B * T_K / (G * mu * m_p * rho));
    double tau_cnt =
        cont_tau_at_abundances(params.cont_emission, false)
            ? prim_photon_tau(nH, T_K, rho, cnt_column, params)
            : detail::eval_opacity(T_K, rho) * cnt_column;

    std::array<double, N_sp + 3> pf;
    pf_prim::eval_pf_set<typename Model::Species, N_react>(T_K, tbl, pf);

    // clang-format off
    // Forward: compact slot -> canonical law (slot order = network keep-set).
    k_rxn[0] = rl::r1_Hp_rec_caseB(cc);       // num 2:   e- + H+  -> H + γ
    k_rxn[1] = rl::r6_H_e_to_Hm(cc);          // num 7:   H + e-   -> H- + γ
    k_rxn[2] = rl::r7_Hm_H_to_H2_e(cc);       // num 8:   H- + H   -> H2 + e-
    k_rxn[3] = rl::r8_H_Hp_to_H2p(cc);        // num 9:   H + H+   -> H2+ + γ
    k_rxn[4] = rl::r9_H2p_H_to_H2_Hp(cc);     // num 10:  H2+ + H  -> H2 + H+
    k_rxn[5] = rl::r18_three_H(cc);           // num 19:  3H       -> H2 + H
    k_rxn[6] = rl::r20_2H2_to_2H_H2(cc);      // num 21:  2H2      -> 2H + H2
    k_rxn[7] = rl::r25_H2p_H2_to_H3p_H(cc);   // num 26:  H2+ + H2 -> H3+ + H
    k_rxn[8] = rl::r33_H3p_e_to_H2_H(cc);     // num 34:  e- + H3+ -> H2 + H
    k_rxn[9] = rl::r34_H3p_e_to_3H(cc);       // num 35:  e- + H3+ -> 3H
    k_rxn[10] = rl::r51_D_Hp_to_Dp_H(cc);     // num 52:  D + H+   -> D+ + H
    k_rxn[11] = rl::r54_D_H2_to_H_HD(cc);     // num 55:  D + H2   -> H + HD
    k_rxn[12] = rl::r56_Dp_H2_to_Hp_HD(cc);   // num 57:  D+ + H2  -> H+ + HD
    if (params.dplus_h2_rate != DplusH2Rate::ga08)  // see rl::dplus_h2_constant
      k_rxn[12] = rl::dplus_h2_constant(params.dplus_h2_rate);
    k_rxn[13] = rl::r100_e_Lip_to_Li(cc);     // num 101: e- + Li+ -> Li + γ
    k_rxn[14] = rl::r101_Hm_Lip_to_H_Li(cc);  // num 102: H- + Li+ -> H + Li
    k_rxn[15] =
        rl::r105_Hp_Li_to_H_Lip_ph(cc);  // num 106: H+ + Li  -> H + Li+ + γ
    k_rxn[16] = rl::r110_H_LiH_to_H2_Li(cc);  // num 111: H + LiH  -> H2 + Li
    k_rxn[17] = rl::r117_H_Li_to_LiH(cc);     // num 118: H + Li   -> LiH + γ
    k_rxn[18] =
        rl::r129_H2_Li_to_H2_e_Lip(cc, tbl.reactions[18].delE);  // num 130
    // He+ / ion-processing reactions (appended; thermal He+ via id 4 reverse).
    k_rxn[19] = rl::r3_Hep_rec<RateForm::Primordial>(cc);  // num 4:  He+ + e- -> He + γ
    k_rxn[20] =
        rl::r14_Hm_Hp_to_2H<RateForm::Primordial>(cc);  // num 15: H+ + H-  -> 2H
    k_rxn[21] = rl::r16_H2p_e_to_2H(cc);          // num 17: e- + H2+ -> 2H
    k_rxn[22] = rl::r23_Hep_H2_to_Hp_H_He(cc);    // num 24: He+ + H2 -> H+ + H + He
    k_rxn[23] = rl::r37_Hm_H_to_2H_e(cc);         // num 38: H- + H   -> 2H + e-

    // Cosmic-ray channels (compact slots 24..32 = full ids 131..139), emitted
    // at the compact CR-block head; zero when params.zeta == 0.
    // clang-format on
    compute_CR_rates_prim<N_react>(k_rxn, params.zeta,
                                   zero_metal_minimal::loop::n_std);

    // Reverse rates via detailed balance for the standard reactions only (the
    // CR channels are first-order and carry no detailed-balance reverse).
    std::array<double, N_react> lnKeqb{};
    compute_reverse_loop<RateForm::Primordial, N_sp, N_react>(
        k_rxn, T_K, tau_cnt, zero_metal_minimal::loop::n_std, tbl, pf, lnKeqb);
    DirectRates<N_react> sink{k_rxn};
    const auto h_levels = hydrogen_excitation::correct<N_react>(
        sink, lnKeqb, T_K, nH, rho, lmbd_J, params, std::array{20},
        std::array{21}, -1);
    // Slot 0: num 2, case B.
    hydrogen_excitation::weight_photo_reverses<N_react>(sink, h_levels, T_K,
                                                        params, 0);

    // Retained LTE/low-density reverse blends (mirror the full primordial
    // post-reverse corrections, at the compact slots of the blended reactions).
    {  // slot 2: H- + H -> H2 + e  (reverse blended with k40 low-density form)
      double k40LTE = std::exp(std::log(k_rxn[2]) + lnKeqb[2]);
      k_rxn[2 + N_react] = lte_blend_noguard(cc.k40v0, k40LTE, cc.crit_ratio);
    }
    {  // slot 5: 3H -> H2 + H  (reverse blended with k13 low-density form)
      double k13LTE = std::exp(std::log(k_rxn[5]) + lnKeqb[5]);
      k_rxn[5 + N_react] = lte_blend_noguard(cc.k13v0, k13LTE, cc.crit_ratio);
    }
    {  // slot 6: 2H2 -> 2H + H2  (reverse uses the LTE coefficient directly)
      k_rxn[6 + N_react] = std::exp(std::log(cc.k21LTE) + lnKeqb[6]);
    }
    return;
  }

  // ── Compact metal Minimal model (Nakauchi2021_Minimal): its kept reactions are
  //    evaluated with the full network's laws (metal_base_rates on the full
  //    PF-loaded table the runtime owns alongside the compact table), each written
  //    straight into its compact slot through the full->compact slot map; nothing
  //    outside the keep-set is evaluated. ──
  if constexpr (Model::is_compact_metal) {
    MappedRates k{k_rxn.data(), metal_grain_minimal::kFullToCompact.data()};
    k.rows = metal_grain_minimal::kKeptStdRows.data();
    k.n_rows = static_cast<int>(metal_grain_minimal::kKeptStdRows.size());
    metal_base_rates(nH, T_K, mu, params, *tbl.aux_full_metal, k, [](int i) {
      return metal_grain_minimal::kKeptFullSpecies[i];
    }, cnt_column, photons);
    return;
  }

  // ── Full metal_grain network: every reaction. ──
  if constexpr (Model::has_grain && !Model::is_compact_metal) {
    DirectRates<N_react> k{k_rxn};
    metal_base_rates(nH, T_K, mu, params, tbl, k, [](int) { return true; },
                     cnt_column, photons);
    return;
  }

  // Full primordial network (both metal models returned above).
  if constexpr (!Model::has_grain) {
    // Species-independent intermediates (temperature powers, LTE critical
    // densities, LTE/low-density blend sub-rates) built once and shared by the
    // forward rate laws and the reverse / LTE-correction step below.
    PrimRateContext c = build_prim_context(T_K, nH, params.H, params.H2,
                                           params.He, tbl.reactions[21].delE);
    double crit_ratio = c.crit_ratio;
    double crit_ratio_HD = c.crit_ratio_HD;

    // rho — parenthesization preserved per model for FP bit identity
    double rho;
    rho = nH * (params.mass_factor_per_h_nucleus * m_p);
    double lmbd_J = std::sqrt(pi * k_B * T_K / (G * mu * m_p * rho));
    double tau_cnt;
    tau_cnt = cont_tau_at_abundances(params.cont_emission, false)
                  ? prim_photon_tau(nH, T_K, rho, cnt_column, params)
                  : detail::eval_opacity(T_K, rho) * cnt_column;
    std::array<double, N_sp + 3> pf;
    pf_prim::eval_pf_set<typename Model::Species, N_react>(T_K, tbl, pf);
    // -----------------------------------------------------------------------
    // H/He/D forward rates (k_rxn[0..99], shared GA08 network)
    // -----------------------------------------------------------------------
    compute_HHeD_rates<Model::rate_form, N_react>(k_rxn, c);
    if (params.dplus_h2_rate != DplusH2Rate::ga08)  // after the forward laws, see dplus_h2_constant
      k_rxn[56] = ratelaw::prim::dplus_h2_constant(params.dplus_h2_rate);

    // Zero-forcing (common H/He)
    k_rxn[10] = 0.0;
    k_rxn[12] = 0.0;
    k_rxn[19] = 0.0;
    // H2+ + He <-> H + HeH+ is evaluated in the exothermic direction, row 31 (GS09
    // TR37); row 25 follows from it by detailed balance.  The fit of row 25 (GS09
    // TR33) has an activation temperature below |dE|/k_B = 9749 K.
    k_rxn[24] = 0.0;
    k_rxn[39] = 0.0;
    k_rxn[40] = 0.0;
    k_rxn[42] = 0.0;

    // Zero-forcing (D)
    k_rxn[52] = 0.0;
    k_rxn[57] = 0.0;
    k_rxn[58] = 0.0;
    k_rxn[66] = 0.0;
    k_rxn[70] = 0.0;
    k_rxn[73] = 0.0;
    k_rxn[74] = 0.0;
    k_rxn[92] = 0.0;
    k_rxn[93] = 0.0;
    k_rxn[94] = 0.0;
    k_rxn[95] = 0.0;
    k_rxn[96] = 0.0;

    // Blend sub-rates shared with the reverse / LTE-correction step below.
    double k12LTE = c.k12LTE;
    double k13v0 = c.k13v0;
    double k21LTE = c.k21LTE;
    double k37LTE = c.k37LTE;
    double k40v0 = c.k40v0;
    double k75v0 = c.k75v0;

    // -----------------------------------------------------------------------
    // Model-specific forward rates beyond H/He/D
    // -----------------------------------------------------------------------
    // Primordial Li reactions k_rxn[100..129] (bind reaction slots to laws)
    namespace rl = ratelaw::prim;
    k_rxn[100] = rl::r100_e_Lip_to_Li(c);
    k_rxn[101] = rl::r101_Hm_Lip_to_H_Li(c);
    k_rxn[102] = rl::r102_Hp_Lim_to_H_Li(c);
    k_rxn[103] = rl::r103_e_Li_to_Lim(c);
    k_rxn[104] = rl::r104_Hp_Li_to_H_Lip(c);
    k_rxn[105] = rl::r105_Hp_Li_to_H_Lip_ph(c);
    k_rxn[106] = rl::r106_Hm_Li_to_e_LiH(c);
    k_rxn[107] = rl::r107_H_Lim_to_e_LiH(c);
    k_rxn[108] = rl::r108_H_LiHp_to_Hp_LiH(c);
    k_rxn[109] = rl::r109_Hp_LiH_to_H_LiHp(c);
    k_rxn[110] = rl::r110_H_LiH_to_H2_Li(c);
    k_rxn[111] = rl::r111_H_Lip_to_LiHp(c);
    k_rxn[112] = rl::r112_Hp_Li_to_LiHp(c);
    k_rxn[113] = rl::r113_Hp_LiH_to_H2_Lip(c);
    k_rxn[114] = rl::r114_e_LiHp_to_H_Li(c);
    k_rxn[115] = rl::r115_H_LiHp_to_H2p_Li(c);
    k_rxn[116] = rl::r116_H_LiHp_to_H2_Lip(c);
    k_rxn[117] = rl::r117_H_Li_to_LiH(c);
    k_rxn[118] = rl::r118_H2p_Li_to_Hp_LiH(c);
    k_rxn[119] = rl::r119_Hp_LiH_to_H2p_Li(c);
    k_rxn[120] = rl::r120_e_Lipp_to_Lip(c);
    k_rxn[121] = rl::r121_e_Lippp_to_Lipp(c);
    k_rxn[122] = rl::r122_Dm_Lip_to_D_Li(c);
    k_rxn[123] = rl::r123_Dp_Lim_to_D_Li(c);
    k_rxn[124] = rl::r124_e_Li_to_2e_Lip(c);
    k_rxn[125] = rl::r125_e_Lip_to_2e_Lipp(c);
    k_rxn[126] = rl::r126_e_Lipp_to_2e_Lippp(c);
    k_rxn[127] = rl::r127_2H_Li_to_H_LiH(c);
    k_rxn[128] = rl::r128_H_H2_Li_to_H2_LiH(c);
    k_rxn[129] = rl::r129_H2_Li_to_H2_e_Lip(c, tbl.reactions[129].delE);

    // Zero out disabled Li reactions
    k_rxn[108] = 0.0;
    k_rxn[119] = 0.0;
    // -----------------------------------------------------------------------
    // Reverse rates via detailed balance
    // -----------------------------------------------------------------------
    std::array<double, N_react> lnKeqb{};
    compute_reverse_loop<RateForm::Primordial, N_sp, N_react>(
        k_rxn, T_K, tau_cnt, zero_metal::loop::n_std, tbl, pf, lnKeqb);
    DirectRates<N_react> sink{k_rxn};
    const auto h_levels = hydrogen_excitation::correct<N_react>(
        sink, lnKeqb, T_K, nH, rho, lmbd_J, params, rxn::mutual_neutralization,
        rxn::dissociative_recombination, rxn::HeHp_e_to_H_He);
    hydrogen_excitation::weight_photo_reverses<N_react>(
        sink, h_levels, T_K, params, rxn::Hp_rec_caseB);
    // -----------------------------------------------------------------------
    // Post-reverse LTE/low-density corrections
    // -----------------------------------------------------------------------
    // ─── Primordial LTE corrections ──────────────────────────────────────
    // k_rxn(8+N_react)
    {
      double lnk40LTE =
          std::log(k_rxn[rxn::Hm_H_to_H2_e]) + lnKeqb[rxn::Hm_H_to_H2_e];
      double k40LTE = std::exp(lnk40LTE);
      k_rxn[rxn::Hm_H_to_H2_e + N_react] =
          lte_blend_noguard(k40v0, k40LTE, crit_ratio);
    }

    // k_rxn(12+N_react)
    {
      double lnk12rev = std::log(k12LTE) + lnKeqb[11];
      k_rxn[11 + N_react] = std::exp(lnk12rev);
    }

    // k_rxn[18+N_react] — k13LTE_db (H2 + H -> 3H LTE value from detailed
    // balance of 3H -> H2 + H)
    {
      double lnk13LTE = std::log(k_rxn[rxn::three_H]) + lnKeqb[rxn::three_H];
      const double k13LTE_db = std::exp(lnk13LTE);
      k_rxn[rxn::three_H + N_react] =
          lte_blend_noguard(k13v0, k13LTE_db, crit_ratio);
    }

    // k_rxn(21+N_react)
    {
      double lnk21rev = std::log(k21LTE) + lnKeqb[rxn::H2H2_dis];
      k_rxn[rxn::H2H2_dis + N_react] = std::exp(lnk21rev);
    }

    // k_rxn(37+N_react)
    {
      double lnk37rev = std::log(k37LTE) + lnKeqb[rxn::H2_He_dis];
      k_rxn[rxn::H2_He_dis + N_react] = std::exp(lnk37rev);
    }

    // k_rxn(47+N_react)
    {
      double k47LTE = c.k47LTE;
      double lnk47rev = std::log(k47LTE) + lnKeqb[46];
      k_rxn[46 + N_react] = std::exp(lnk47rev);
    }

    // k_rxn(48+N_react)
    {
      double lnk48rev = std::log(k37LTE) + lnKeqb[47];
      k_rxn[47 + N_react] = std::exp(lnk48rev);
    }

    // k_rxn(49+N_react)
    {
      double lnk49rev = std::log(k21LTE) + lnKeqb[48];
      k_rxn[48 + N_react] = std::exp(lnk49rev);
    }

    // k_rxn(50): HD + H -> 2H + D and its reverse 2H + D -> HD + H, in
    // detailed balance in the LTE limit, the formation equal to row 19 (same
    // construction and reasons as the metal_grain kernel above).
    {
      const double kHD_form = k_rxn[rxn::three_H];
      const double kHD_LTE = std::exp(std::log(kHD_form) - lnKeqb[49]);
      k_rxn[49] = lte_blend(k13v0, kHD_LTE, crit_ratio_HD);
      k_rxn[49 + N_react] = kHD_form;
    }

    // k_rxn(68+N_react)
    {
      double lnk75LTE = std::log(k_rxn[67]) + lnKeqb[67];
      double k75LTE = std::exp(lnk75LTE);
      k_rxn[67 + N_react] = lte_blend_noguard(k75v0, k75LTE, crit_ratio_HD);
    }

    // Suppress He ionization reversal at low crit_ratio
    if (crit_ratio < 1.0) {
      k_rxn[0 + N_react] = 0.0;
      k_rxn[2 + N_react] = 0.0;
    }

    // CR reactions k_rxn[130..138]
    compute_CR_rates_prim<N_react>(k_rxn, params.zeta);
  }  // if constexpr (!Model::has_grain)
}

// ---------------------------------------------------------------------------
// grain_h2_hd — H2 and HD formation on grains [s^-1 per H nucleus]
//
// a = 2 k_gr(H2) y_H nH and b = k_gr(HD) y_D nH are the rates at which H and D
// atoms stick to grains without desorbing again (Nakauchi et al. 2021, eqs.
// B20, B23-B25, B28-B29).  The steady state of the chemisorbed coverages
// (reactions H(p)->H(c), D(p)->D(c), H(p)+H(c)->H2, H(p)+D(c)->HD,
// D(p)+H(c)->HD), solved without assuming y_D << y_H, gives
//   theta_H = a^2 / Delta,  theta_D = b (a + b) / Delta,
//   Delta = 2a^2 + 2ab + b^2,
//   R_H2 = a theta_H = a^3 / Delta,
//   R_HD = a theta_D + b theta_H = a b (2a + b) / Delta.
// For b << a these reduce to k_gr(H2) y_H nH and k_gr(HD) y_D nH (eqs. B22,
// B27); R_HD never exceeds a or b, so HD formation stops when no H atoms are
// left; and 2 R_H2 + R_HD = a.  D2 formation is not part of the network.
// Both rates are homogeneous of degree one in (a, b): they are evaluated on
// (a, b) scaled by max(a, b), so the cubes neither underflow nor overflow.
// Negative inputs count as zero, which keeps the rates continuous.
// ---------------------------------------------------------------------------
struct GrainH2HD {
  double R_H2, R_HD;                      // rates
  double dH2_da, dH2_db, dHD_da, dHD_db;  // their partial derivatives
};

inline GrainH2HD grain_h2_hd(double a, double b) {
  a = std::max(a, 0.0);
  b = std::max(b, 0.0);
  const double m = std::max(a, b);
  // At a = b = 0 the derivatives are taken in the limit b/a -> 0.
  const double as = m > 0.0 ? a / m : 1.0;
  const double bs = m > 0.0 ? b / m : 0.0;
  const double D = 2.0 * as * as + 2.0 * as * bs + bs * bs;  // >= 1
  const double dD_da = 4.0 * as + 2.0 * bs;
  const double dD_db = 2.0 * as + 2.0 * bs;
  const double P = as * as * as;               // R_H2 numerator
  const double N = as * bs * (2.0 * as + bs);  // R_HD numerator
  const double D2 = D * D;
  GrainH2HD g;
  g.R_H2 = m * P / D;
  g.R_HD = m * N / D;
  g.dH2_da = (3.0 * as * as * D - P * dD_da) / D2;
  g.dH2_db = -P * dD_db / D2;
  g.dHD_da = ((4.0 * as * bs + bs * bs) * D - N * dD_da) / D2;
  g.dHD_db = ((2.0 * as * as + 2.0 * as * bs) * D - N * dD_db) / D2;
  return g;
}

// ---------------------------------------------------------------------------
// compute_rates<Model>
//
// Computes dy/dt = r_f[i] and Jacobian dr_fdy[i][j] for the NR solver.
// compute_rhs<Model> computes r_f and the reaction-rate cache var alone, and
// compute_jacobian<Model> dr_fdy alone; each is what compute_rates writes to the
// same arrays (the same expressions, in the same order).
// ---------------------------------------------------------------------------
namespace detail {
template <class Model, bool kRates, bool kJacobian>
void compute_rates_impl(const std::array<double, 2 * Model::N_react>& k_rxn,
                        double nH, const std::array<double, Model::N_sp>& y,
                        const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                        double* r_f, double* dr_fdy, double* var) {
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;
  using Sp = typename Model::Sp;

  // Special-form grain reaction ids and the grain solver-block sizes, selected
  // per model: the compact metal Minimal network renumbers these reactions and
  // carries smaller blocks than the full metal_grain network.  The ternaries
  // resolve at compile time; for non-grain models the metal branch is unused.
  constexpr int sp_2H_grain = Model::is_compact_metal
                                  ? metal_grain_minimal::special::rxn_2H_grain
                                  : metal_grain::special::rxn_2H_grain;
  constexpr int sp_2D_grain = Model::is_compact_metal
                                  ? metal_grain_minimal::special::rxn_2D_grain
                                  : metal_grain::special::rxn_2D_grain;
  constexpr int sp_4body_H = Model::is_compact_metal
                                 ? metal_grain_minimal::special::rxn_4body_H
                                 : metal_grain::special::rxn_4body_H;
  // D index for the 2D+grain special (full layout 11, compact 9).  Guarded so
  // Sp::D is only required of grain models.
  constexpr int idx_D_grain = [] {
    if constexpr (Model::has_grain)
      return static_cast<int>(Sp::D);
    else
      return 11;
  }();

  // H2 and HD formation on grains (grain_h2_hd).  k_gr(H2) is the closed-form
  // coefficient (grain surface slot 128); the compact network stores it as the
  // coefficient of its 2H+grain row.  Where H2 forms through the surface
  // species (has_surface) the 2H+grain row keeps its own coefficient (zero) and
  // the closed form enters the HD row only.
  constexpr bool kClosedH2 = [] {
    if constexpr (Model::has_grain)
      return !Model::cooling::grain_H2::has_surface;
    else
      return false;
  }();
  constexpr int idx_kgr_H2 = Model::is_compact_metal
                                 ? sp_2H_grain - 1
                                 : metal_grain::slot::grain_surface_begin + 127;
  GrainH2HD g_HD{};
  double da_dyH = 0.0, db_dyD = 0.0;
  if constexpr (Model::has_grain) {
    da_dyH = 2.0 * k_rxn[idx_kgr_H2] * nH;
    db_dyD = k_rxn[sp_2D_grain - 1] * nH;
    g_HD = grain_h2_hd(da_dyH * y[0], db_dyD * y[idx_D_grain]);
  }

  if constexpr (kRates) {
    std::fill_n(r_f, N_sp, 0.0);
    std::fill_n(var, 2 * N_react, 0.0);
  }

  constexpr int N_ext = N_sp + 3;
  // Extended species vector with vacant/photon/CR sentinels at N_sp..N_sp+2
  // (see make_y_ext); sentinels are 1.0 so absent reactants/products factor
  // out.
  std::array<double, N_ext> y_ext = make_y_ext<N_sp>(y);

  std::array<double, N_ext> r_f_dum;
  if constexpr (kRates) r_f_dum.fill(0.0);
  std::array<double, N_ext * N_ext> dr_fdy_dum;
  if constexpr (kJacobian) dr_fdy_dum.fill(0.0);

  auto dJ = [&](int i, int j) -> double& { return dr_fdy_dum[i * N_ext + j]; };

  // ─── Loop 1: standard reactions ──────────────────────────────────────────
  int n_std_loop;
  if constexpr (Model::is_compact_metal) {
    n_std_loop = metal_grain_minimal::loop::n_std;  // 66 compact standard
  } else if constexpr (Model::has_grain) {
    n_std_loop = metal_grain::loop::n_std;
  } else if constexpr (Model::is_compact_prim) {
    n_std_loop = zero_metal_minimal::loop::n_std;  // 24 standard; CR in loop 2
  } else {
    n_std_loop = zero_metal::loop::n_std;
  }

  for (int ire = 0; ire < n_std_loop; ++ire) {
    int num = tbl.reactions[ire].num;
    if (num < 1 || num > N_react) continue;
    int r1 = tbl.reactions[ire].reactants[0],
        r2 = tbl.reactions[ire].reactants[1],
        r3 = tbl.reactions[ire].reactants[2];
    int p1 = tbl.reactions[ire].products[0],
        p2 = tbl.reactions[ire].products[1],
        p3 = tbl.reactions[ire].products[2];
    int nr = tbl.reactions[ire].n_reactants, np = tbl.reactions[ire].n_products;

    double nHf = pow_int(nH, nr - 1);

    // Forward rate
    double rate_fwd;
    if constexpr (Model::has_grain) {
      if (num == sp_2H_grain) {
        if constexpr (kClosedH2)
          rate_fwd = g_HD.R_H2;
        else
          rate_fwd = k_rxn[sp_2H_grain - 1] * y_ext[0] * nH;
      } else if (num == sp_2D_grain) {
        rate_fwd = g_HD.R_HD;
      } else {
        rate_fwd = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * y_ext[r3] * nHf;
      }
    } else {
      rate_fwd = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * y_ext[r3] * nHf;
    }

    // Reverse rate
    double rate_rev, nHr;
    if constexpr (Model::has_grain) {
      if (num == sp_4body_H) {
        nHr = pow_int(nH, np);
        rate_rev = k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] *
                   y_ext[p3] * y_ext[0] * nHr;
      } else {
        nHr = pow_int(nH, np - 1);
        rate_rev =
            k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] * y_ext[p3] * nHr;
      }
    } else {
      nHr = pow_int(nH, np - 1);
      rate_rev =
          k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] * y_ext[p3] * nHr;
    }

    double rate = rate_fwd - rate_rev;

    if constexpr (kRates) {
      r_f_dum[r1] -= rate;
      r_f_dum[r2] -= rate;
      r_f_dum[r3] -= rate;
      r_f_dum[p1] += rate;
      r_f_dum[p2] += rate;
      r_f_dum[p3] += rate;
      if constexpr (Model::has_grain) {
        if (num == sp_4body_H) r_f_dum[0] += rate;
      }

      var[num - 1] = rate_fwd;
      var[num - 1 + N_react] = rate_rev;
    }

    if constexpr (kJacobian) {
      // ── Jacobian: forward contributions ──────────────────────────────────
      if constexpr (Model::has_grain) {
        // Column j of a reaction whose forward rate has derivative d by y_j.
        auto add_col = [&](int j, double d) {
          dJ(r1, j) -= d;
          dJ(r2, j) -= d;
          dJ(r3, j) -= d;
          dJ(p1, j) += d;
          dJ(p2, j) += d;
          dJ(p3, j) += d;
        };
        if (num == sp_2H_grain) {
          if constexpr (kClosedH2) {
            add_col(0, g_HD.dH2_da * da_dyH);
            add_col(idx_D_grain, g_HD.dH2_db * db_dyD);
          } else {
            add_col(0, k_rxn[sp_2H_grain - 1] * nH);
          }
        } else if (num == sp_2D_grain) {
          add_col(0, g_HD.dHD_da * da_dyH);
          add_col(idx_D_grain, g_HD.dHD_db * db_dyD);
        } else {
          double fJ_r1 = k_rxn[num - 1] * y_ext[r2] * y_ext[r3] * nHf;
          dJ(r1, r1) -= fJ_r1;
          dJ(r2, r1) -= fJ_r1;
          dJ(r3, r1) -= fJ_r1;
          dJ(p1, r1) += fJ_r1;
          dJ(p2, r1) += fJ_r1;
          dJ(p3, r1) += fJ_r1;
          if (num == sp_4body_H) dJ(0, r1) += fJ_r1;

          double fJ_r2 = k_rxn[num - 1] * y_ext[r1] * y_ext[r3] * nHf;
          dJ(r1, r2) -= fJ_r2;
          dJ(r2, r2) -= fJ_r2;
          dJ(r3, r2) -= fJ_r2;
          dJ(p1, r2) += fJ_r2;
          dJ(p2, r2) += fJ_r2;
          dJ(p3, r2) += fJ_r2;
          if (num == sp_4body_H) dJ(0, r2) += fJ_r2;

          double fJ_r3 = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * nHf;
          dJ(r1, r3) -= fJ_r3;
          dJ(r2, r3) -= fJ_r3;
          dJ(r3, r3) -= fJ_r3;
          dJ(p1, r3) += fJ_r3;
          dJ(p2, r3) += fJ_r3;
          dJ(p3, r3) += fJ_r3;
          if (num == sp_4body_H) dJ(0, r3) += fJ_r3;
        }
      } else {
        double dr1v = k_rxn[num - 1] * y_ext[r2] * y_ext[r3] * nHf;
        dJ(r1, r1) -= dr1v;
        dJ(r2, r1) -= dr1v;
        dJ(r3, r1) -= dr1v;
        dJ(p1, r1) += dr1v;
        dJ(p2, r1) += dr1v;
        dJ(p3, r1) += dr1v;

        double dr2v = k_rxn[num - 1] * y_ext[r1] * y_ext[r3] * nHf;
        dJ(r1, r2) -= dr2v;
        dJ(r2, r2) -= dr2v;
        dJ(r3, r2) -= dr2v;
        dJ(p1, r2) += dr2v;
        dJ(p2, r2) += dr2v;
        dJ(p3, r2) += dr2v;

        double dr3v = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * nHf;
        dJ(r1, r3) -= dr3v;
        dJ(r2, r3) -= dr3v;
        dJ(r3, r3) -= dr3v;
        dJ(p1, r3) += dr3v;
        dJ(p2, r3) += dr3v;
        dJ(p3, r3) += dr3v;
      }

      // ── Jacobian: reverse contributions ──────────────────────────────────
      if constexpr (Model::has_grain) {
        if (num == sp_4body_H) {
          double rJ_p1 =
              k_rxn[num - 1 + N_react] * y_ext[p2] * y_ext[p3] * y_ext[0] * nHr;
          dJ(r1, p1) += rJ_p1;
          dJ(r2, p1) += rJ_p1;
          dJ(r3, p1) += rJ_p1;
          dJ(p1, p1) -= rJ_p1;
          dJ(p2, p1) -= rJ_p1;
          dJ(p3, p1) -= rJ_p1;
          dJ(0, p1) -= rJ_p1;

          double rJ_p2 =
              k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p3] * y_ext[0] * nHr;
          dJ(r1, p2) += rJ_p2;
          dJ(r2, p2) += rJ_p2;
          dJ(r3, p2) += rJ_p2;
          dJ(p1, p2) -= rJ_p2;
          dJ(p2, p2) -= rJ_p2;
          dJ(p3, p2) -= rJ_p2;
          dJ(0, p2) -= rJ_p2;

          double rJ_p3 =
              k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] * y_ext[0] * nHr;
          dJ(r1, p3) += rJ_p3;
          dJ(r2, p3) += rJ_p3;
          dJ(r3, p3) += rJ_p3;
          dJ(p1, p3) -= rJ_p3;
          dJ(p2, p3) -= rJ_p3;
          dJ(p3, p3) -= rJ_p3;
          dJ(0, p3) -= rJ_p3;

          double rJ_1 =
              k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] * y_ext[p3] * nHr;
          dJ(r1, 0) += rJ_1;
          dJ(r2, 0) += rJ_1;
          dJ(r3, 0) += rJ_1;
          dJ(p1, 0) -= rJ_1;
          dJ(p2, 0) -= rJ_1;
          dJ(p3, 0) -= rJ_1;
          dJ(0, 0) -= rJ_1;
        } else {
          double rJ_p1 = k_rxn[num - 1 + N_react] * y_ext[p2] * y_ext[p3] * nHr;
          dJ(r1, p1) += rJ_p1;
          dJ(r2, p1) += rJ_p1;
          dJ(r3, p1) += rJ_p1;
          dJ(p1, p1) -= rJ_p1;
          dJ(p2, p1) -= rJ_p1;
          dJ(p3, p1) -= rJ_p1;

          double rJ_p2 = k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p3] * nHr;
          dJ(r1, p2) += rJ_p2;
          dJ(r2, p2) += rJ_p2;
          dJ(r3, p2) += rJ_p2;
          dJ(p1, p2) -= rJ_p2;
          dJ(p2, p2) -= rJ_p2;
          dJ(p3, p2) -= rJ_p2;

          double rJ_p3 = k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] * nHr;
          dJ(r1, p3) += rJ_p3;
          dJ(r2, p3) += rJ_p3;
          dJ(r3, p3) += rJ_p3;
          dJ(p1, p3) -= rJ_p3;
          dJ(p2, p3) -= rJ_p3;
          dJ(p3, p3) -= rJ_p3;
        }
      } else {
        double dp1v = k_rxn[num - 1 + N_react] * y_ext[p2] * y_ext[p3] * nHr;
        dJ(r1, p1) += dp1v;
        dJ(r2, p1) += dp1v;
        dJ(r3, p1) += dp1v;
        dJ(p1, p1) -= dp1v;
        dJ(p2, p1) -= dp1v;
        dJ(p3, p1) -= dp1v;

        double dp2v = k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p3] * nHr;
        dJ(r1, p2) += dp2v;
        dJ(r2, p2) += dp2v;
        dJ(r3, p2) += dp2v;
        dJ(p1, p2) -= dp2v;
        dJ(p2, p2) -= dp2v;
        dJ(p3, p2) -= dp2v;

        double dp3v = k_rxn[num - 1 + N_react] * y_ext[p1] * y_ext[p2] * nHr;
        dJ(r1, p3) += dp3v;
        dJ(r2, p3) += dp3v;
        dJ(r3, p3) += dp3v;
        dJ(p1, p3) -= dp3v;
        dJ(p2, p3) -= dp3v;
        dJ(p3, p3) -= dp3v;
      }
    }
  }

  // ─── Loop 2: CR first-order reactions ────────────────────────────────────
  int cr_loop_begin, cr_loop_end;
  if constexpr (Model::is_compact_metal) {
    cr_loop_begin = metal_grain_minimal::loop::n_std;
    cr_loop_end = metal_grain_minimal::loop::n_std +
                  metal_grain_minimal::loop::n_cr_react;
  } else if constexpr (Model::has_grain) {
    cr_loop_begin = metal_grain::loop::n_std;
    cr_loop_end = metal_grain::loop::n_std + metal_grain::loop::n_cr_react;
  } else if constexpr (Model::is_compact_prim) {
    cr_loop_begin = zero_metal_minimal::loop::n_std;
    cr_loop_end =
        zero_metal_minimal::loop::n_std + zero_metal_minimal::loop::n_cr_react;
  } else {
    cr_loop_begin = zero_metal::loop::n_std;
    cr_loop_end = zero_metal::loop::n_std + zero_metal::loop::n_cr_react;
  }

  for (int ire = cr_loop_begin; ire < cr_loop_end; ++ire) {
    int num = tbl.reactions[ire].num;
    if (num < 1 || num > N_react) continue;
    int r2 = tbl.reactions[ire].reactants[1];
    int p1 = tbl.reactions[ire].products[0],
        p2 = tbl.reactions[ire].products[1],
        p3 = tbl.reactions[ire].products[2];

    double rate = k_rxn[num - 1] * y_ext[r2];

    if constexpr (kRates) {
      r_f_dum[r2] -= rate;
      r_f_dum[p1] += rate;
      r_f_dum[p2] += rate;
      r_f_dum[p3] += rate;

      var[num - 1] = rate;
    }

    if constexpr (kJacobian) {
      double d2 = k_rxn[num - 1];
      dJ(r2, r2) -= d2;
      dJ(p1, r2) += d2;
      dJ(p2, r2) += d2;
      dJ(p3, r2) += d2;
    }
  }

  // ─── Loop 3 & 4: metal-only (charge + grain surface) ─────────────────────
  if constexpr (Model::has_grain) {
    // Gas-phase solver-block sizes, compact-aware (the Minimal network carries
    // smaller standard / CR / charge blocks than the full metal_grain network).
    constexpr int g_n_std = Model::is_compact_metal
                                ? metal_grain_minimal::loop::n_std
                                : metal_grain::loop::n_std;
    constexpr int g_n_cr = Model::is_compact_metal
                               ? metal_grain_minimal::loop::n_cr_react
                               : metal_grain::loop::n_cr_react;
    constexpr int g_n_charge = Model::is_compact_metal
                                   ? metal_grain_minimal::loop::n_charge_react
                                   : metal_grain::loop::n_charge_react;
    // Fallback anchor for the grain-surface num run: the start of the grain
    // band (full network: 990; compact: the gas-phase block width N_gas).
    constexpr int g_surface_begin =
        Model::is_compact_metal ? metal_grain_minimal::N_gas
                                : metal_grain::slot::grain_surface_begin;

    // Loop 3: gas-grain charge transfer
    for (int ire = g_n_std + g_n_cr; ire < g_n_std + g_n_cr + g_n_charge;
         ++ire) {
      int num = tbl.reactions[ire].num;
      if (num < 1 || num > N_react) continue;
      int r1 = tbl.reactions[ire].reactants[0],
          r2 = tbl.reactions[ire].reactants[1],
          r3 = tbl.reactions[ire].reactants[2];
      int p1 = tbl.reactions[ire].products[0],
          p2 = tbl.reactions[ire].products[1],
          p3 = tbl.reactions[ire].products[2];
      int nr = tbl.reactions[ire].n_reactants;

      double nHf = pow_int(nH, nr - 1);
      double rate = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * y_ext[r3] * nHf;

      if constexpr (kRates) {
        r_f_dum[r1] -= rate;
        r_f_dum[r2] -= rate;
        r_f_dum[r3] -= rate;
        r_f_dum[p1] += rate;
        r_f_dum[p2] += rate;
        r_f_dum[p3] += rate;

        var[num - 1] = rate;
      }

      if constexpr (kJacobian) {
        double fJ_r1 = k_rxn[num - 1] * y_ext[r2] * y_ext[r3] * nHf;
        dJ(r1, r1) -= fJ_r1;
        dJ(r2, r1) -= fJ_r1;
        dJ(r3, r1) -= fJ_r1;
        dJ(p1, r1) += fJ_r1;
        dJ(p2, r1) += fJ_r1;
        dJ(p3, r1) += fJ_r1;

        double fJ_r2 = k_rxn[num - 1] * y_ext[r1] * y_ext[r3] * nHf;
        dJ(r1, r2) -= fJ_r2;
        dJ(r2, r2) -= fJ_r2;
        dJ(r3, r2) -= fJ_r2;
        dJ(p1, r2) += fJ_r2;
        dJ(p2, r2) += fJ_r2;
        dJ(p3, r2) += fJ_r2;

        double fJ_r3 = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * nHf;
        dJ(r1, r3) -= fJ_r3;
        dJ(r2, r3) -= fJ_r3;
        dJ(r3, r3) -= fJ_r3;
        dJ(p1, r3) += fJ_r3;
        dJ(p2, r3) += fJ_r3;
        dJ(p3, r3) += fJ_r3;
      }
    }

    // Loop 4: grain surface reactions.  Their forward rates live in the grain
    // band above the gas-phase block (compact: k_rxn[N_gas..N_gas+N_grain);
    // full: k_rxn[990..]), addressed by the ID of each row counted from the
    // last gas-phase reaction.
    {
      constexpr int n_pre_surface = g_n_std + g_n_cr + g_n_charge;
      const int num_start = (tbl.n_loaded >= n_pre_surface &&
                             tbl.reactions[n_pre_surface - 1].num > 0)
                                ? tbl.reactions[n_pre_surface - 1].num
                                : g_surface_begin;
      for (int ire = 0; ire < tbl.n_grain; ++ire) {
        // Slot by the row's grain reaction ID, not by its position: the table
        // has no rows for IDs 128-130 (closed-form H2/HD formation, unused), so
        // from ID 131 on the position lags the ID by 3.  The compact network
        // renumbers its rows 1..N, so there ID == position + 1.
        int num = num_start + tbl.grain_reactions[ire].num;
        if (num < 1 || num > N_react) continue;
        int r1 = tbl.grain_reactions[ire].reactants[0],
            r2 = tbl.grain_reactions[ire].reactants[1];
        int p1 = tbl.grain_reactions[ire].products[0],
            p2 = tbl.grain_reactions[ire].products[1];
        int nr = tbl.grain_reactions[ire].n_reactants;

        double nHr = pow_int(nH, nr);
        double rate = k_rxn[num - 1] * y_ext[r1] * y_ext[r2] * nHr;

        if constexpr (kRates) {
          r_f_dum[r1] -= rate;
          r_f_dum[r2] -= rate;
          r_f_dum[p1] += rate;
          r_f_dum[p2] += rate;

          var[num - 1] = rate;
        }

        if constexpr (kJacobian) {
          double fJ_r1 = k_rxn[num - 1] * y_ext[r2] * nHr;
          dJ(r1, r1) -= fJ_r1;
          dJ(r2, r1) -= fJ_r1;
          dJ(p1, r1) += fJ_r1;
          dJ(p2, r1) += fJ_r1;

          double fJ_r2 = k_rxn[num - 1] * y_ext[r1] * nHr;
          dJ(r1, r2) -= fJ_r2;
          dJ(r2, r2) -= fJ_r2;
          dJ(p1, r2) += fJ_r2;
          dJ(p2, r2) += fJ_r2;
        }
      }
    }
  }

  // ── Copy [0..N_sp-1] from extended buffers ───────────────────────────────
  if constexpr (kRates)
    for (int i = 0; i < N_sp; ++i) r_f[i] = r_f_dum[i];

  if constexpr (kJacobian)
    for (int i = 0; i < N_sp; ++i)
      for (int j = 0; j < N_sp; ++j)
        dr_fdy[i * N_sp + j] = dr_fdy_dum[i * N_ext + j];
}
}  // namespace detail

template <class Model>
void compute_rates(const std::array<double, 2 * Model::N_react>& k_rxn,
                   double nH, const std::array<double, Model::N_sp>& y,
                   const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                   std::array<double, Model::N_sp>& r_f,
                   std::array<double, Model::N_sp * Model::N_sp>& dr_fdy,
                   std::array<double, 2 * Model::N_react>& var) {
  detail::compute_rates_impl<Model, true, true>(k_rxn, nH, y, tbl, r_f.data(),
                                                dr_fdy.data(), var.data());
}

template <class Model>
void compute_rhs(const std::array<double, 2 * Model::N_react>& k_rxn, double nH,
                 const std::array<double, Model::N_sp>& y,
                 const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                 std::array<double, Model::N_sp>& r_f,
                 std::array<double, 2 * Model::N_react>& var) {
  detail::compute_rates_impl<Model, true, false>(k_rxn, nH, y, tbl, r_f.data(),
                                                 nullptr, var.data());
}

template <class Model>
void compute_jacobian(const std::array<double, 2 * Model::N_react>& k_rxn,
                      double nH, const std::array<double, Model::N_sp>& y,
                      const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                      std::array<double, Model::N_sp * Model::N_sp>& dr_fdy) {
  detail::compute_rates_impl<Model, false, true>(k_rxn, nH, y, tbl, nullptr,
                                                 dr_fdy.data(), nullptr);
}

}  // namespace arche
