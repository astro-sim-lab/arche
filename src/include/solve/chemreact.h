// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// chemreact.h — model terms of the chemistry step shared by the integrator
//
// compute_chemistry_cooling (the chemistry heat term of the energy equation) and
// saha_nonthermal_shift (the test of whether the Saha regime may be used with
// non-thermal ionisation). The step itself is solved by solve/integrator.h.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <utility>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "cooling/cooling.h"              // c_H2
#include "cooling/h2_formation_cascade.h"  // h2_formation_heat_cascade
#include "cooling/h2_formation_heating.h"  // H2HeatNcr, n_cr of the Lique 2015 choices
#include "kinetics/partition_function.h"  // PfProvider, pf_eval, detail primitives
#include "models/rate_kernel.h"           // compute_base_rates, compute_rates
#include "kinetics/topology.h"
#include "kinetics/reaction_index.h"
#include "thermo/eos.h"

namespace arche {

// ─────────────────────────────────────────────────────────────────────────────
// compute_chemistry_cooling<Model> — chemistry heating/cooling rate [erg g^-1
// s^-1]
//   Handles both zero_metal (primordial) and metal_grain networks via
//   if constexpr on Model traits.
//
//   Plain `inline` (not force-inlined): inlining is left to the compiler.
//   mH is m_H / m_p of the call (ChemParams::mass_factor_per_h_nucleus): the
//   per-volume heat divided by n_H m_H.
// ─────────────────────────────────────────────────────────────────────────────
// The factors of the chemistry heat that depend on T alone (the temperature
// dependence of the H2 critical density, used below nH = 1e13 cm^-3), so that
// evaluations at one T can share them.  ncr is ChemParams::h2heat_ncr
// (cooling/h2_formation_heating.h): exp_H, exp_H2 and sqrt_T serve Omukai2000,
// lique the three Lique 2015 choices.  Cascade solves its cascade at each
// evaluation (it reads the abundances): T_K [K] and cascade (the sub-options,
// ChemParams::h2heat_cascade; not owned, it must outlive the terms) serve it.
// cascade is read only for Cascade, which needs it non-null; the other choices
// may pass nullptr.
struct ChemCoolingTerms {
  double exp_H = 0.0, exp_H2 = 0.0, sqrt_T = 0.0;
  LiqueGamma lique{};
  H2HeatNcr ncr = H2HeatNcr::Omukai2000;
  double T_K = 0.0;
  const H2HeatCascade* cascade = nullptr;
  // H- binding credit (ContEmission::abundances or abundances_tau, nH < 1e13): see
  // compute_chemistry_cooling.
  bool hminus_binding = false;
};

inline ChemCoolingTerms chemistry_cooling_terms(double nH, double T_K,
                                                H2HeatNcr ncr,
                                                const H2HeatCascade* cascade,
                                                bool hminus_binding = false) {
  ChemCoolingTerms t;
  t.ncr = ncr;
  t.hminus_binding = hminus_binding && nH < 1.0e13;
  if (nH < 1.0e13) {
    if (ncr == H2HeatNcr::Omukai2000) {
      t.exp_H = std::exp(-std::pow(400.0 / T_K, 2.0));
      t.exp_H2 = std::exp(-12000.0 / (T_K + 1200.0));
      t.sqrt_T = std::sqrt(T_K);
    } else if (ncr == H2HeatNcr::Cascade) {
      t.T_K = T_K;
      t.cascade = cascade;
    } else {
      t.lique = lique2015_gamma(T_K, ncr);
    }
  }
  return t;
}

template <class Model>
inline void compute_chemistry_cooling(
    const std::array<double, Model::N_sp>& y,
    const std::array<double, Model::N_sp>& dy,
    const std::array<double, 2 * Model::N_react>& k_rxn, double nH, double dt,
    const ChemCoolingTerms& tt, double mH, double& Lambda_chem) {
  using Sp = typename Model::Sp;  // model-specific species names: y[Sp::H] etc.
  constexpr int N_react = Model::N_react;
  constexpr double m_p = phys::m_p;

  double L_H2 = 0.0;
  double dyHp = dy[Sp::Hp];
  // He+/He++ ionization-energy terms are a composable contribution: models that
  // carry He+ provide dyHep (has_he_ion), models that carry He++ provide dyHepp
  // (has_he_pp); a model without them leaves the term zero and never names
  // Sp::Hep / Sp::Hepp.  With both flags true the assignments below are the full
  // models' additive energy sum, in order.
  double dyHep = 0.0;
  double dyHepp = 0.0;
  if constexpr (Model::cooling::has_he_ion) {
    dyHep = dy[Sp::Hep];
  }
  if constexpr (Model::cooling::has_he_pp) {
    dyHepp = dy[Sp::Hepp];
  }

  // H- binding credit [eV per H2 formed through H-] with ContEmission::abundances or
  // abundances_tau below 1e13 cm^-3: the M19 H- free-bound term radiates the photon energy, 0.754 eV of H-
  // binding plus the electron's kinetic energy, while the heat per H- + H -> H2 + e
  // (3.53 eV, Omukai 2000 sec. 2.2.4 after Hollenbach & McKee 1979) assumes that the
  // H- binding energy was not taken from the gas. Crediting 0.754 eV per H2 formed
  // through H- removes the double count on that channel (the main H- sink at
  // 1e10-1e13 cm^-3 in fast compression); H- destroyed by other channels is not
  // corrected. lte_table (no M19 terms) and nH >= 1e13: no credit.
  const double hm_bind = tt.hminus_binding ? 0.754 : 0.0;
  if (nH < 1.0e13) {
    // Fraction of the H2 formation energy that heats the gas.  The cascade
    // choice has no single n_cr: its heats per formation come from
    // h2_formation_heat_cascade below, and crit is not used.
    const bool cascade = (tt.ncr == H2HeatNcr::Cascade);
    double crit = 0.0;
    if (!cascade) {
      double n_cr;
      if (tt.ncr == H2HeatNcr::Omukai2000) {
        double denom_cr =
            1.6 * y[Sp::H] * tt.exp_H + 1.4 * y[Sp::H2] * tt.exp_H2;
        n_cr = (denom_cr > 1.0e-30) ? 1.0e6 / tt.sqrt_T / denom_cr : 1.0e50;
      } else {
        n_cr = lique2015_ncr(y[Sp::H], y[Sp::H2], tt.lique);
      }
      crit = 1.0 / (1.0 + n_cr / nH);
    }

    // k_rxn[] indices are addressed through the model's cooling rate-index map
    // so a compact model (different reaction numbering) reaches the same
    // reactions; for the full models these equal the shared rxn:: ids.  The
    // H2–He dissociation channel is a composable term (a model without it sets
    // has_h2_he_cool = false); each accumulation runs left to right in the order
    // written.
    using cidx = typename Model::cooling::rate_idx;
    double rtHm = k_rxn[cidx::Hm_H_to_H2_e] * y[Sp::Hm] * y[Sp::H];
    double rtH2p = k_rxn[cidx::H2p_H_to_H2_Hp] * y[Sp::H2p] * y[Sp::H];
    double rt3b_sum =
        k_rxn[cidx::three_H] * y[Sp::H] * y[Sp::H] * y[Sp::H] +
        k_rxn[cidx::H2H2_dis + N_react] * y[Sp::H] * y[Sp::H] * y[Sp::H2];
    if constexpr (Model::cooling::has_h2_he_cool)
      rt3b_sum +=
          k_rxn[cidx::H2_He_dis + N_react] * y[Sp::H] * y[Sp::H] * y[Sp::He];
    double rt3b = rt3b_sum * nH;
    double rtdis = k_rxn[cidx::three_H + N_react] * y[Sp::H2] * y[Sp::H] +
                   k_rxn[cidx::H2H2_dis] * y[Sp::H2] * y[Sp::H2];
    if constexpr (Model::cooling::has_h2_he_cool)
      rtdis += k_rxn[cidx::H2_He_dis] * y[Sp::H2] * y[Sp::He];

    if constexpr (Model::has_grain) {
      // Grain H2 formation cooling.  The surface channels (physisorbed /
      // chemisorbed H) need H_p / H_c, which the compact network drops, so they
      // are composable (gh2::has_surface); with them the full expression is
      // evaluated.
      using gh2 = typename Model::cooling::grain_H2;
      double rtgrain;
      if constexpr (gh2::has_surface)
        rtgrain = k_rxn[gh2::two_H] * y[Sp::H] +
                  k_rxn[gh2::surface_grgr] * y[Sp::H_p] * y[Sp::H_p] +
                  k_rxn[gh2::surface_grdust] * y[Sp::H_p] * y[Sp::H_c] +
                  k_rxn[gh2::H_dust_3body] * y[Sp::H] * y[Sp::H_c] * nH +
                  k_rxn[gh2::H_gr_3body] * y[Sp::H] * y[Sp::H_p] * nH;
      else
        rtgrain = grain_h2_hd(2.0 * k_rxn[gh2::two_H] * y[Sp::H] * nH,
                              k_rxn[gh2::two_D] * y[Sp::D] * nH)
                      .R_H2 /
                  nH;

      if (cascade) {
        // Heat per formation q of each channel [eV] (h2_formation_heat_cascade);
        // the grain channel's q multiplies the same rtgrain as below.
        const H2FormationHeat q = h2_formation_heat_cascade(
            tt.T_K, nH, y[Sp::H], y[Sp::H2], y[Sp::e], y[Sp::Hp], y[Sp::He],
            *tt.cascade, true);
        L_H2 = -(rtgrain * q.q_grain + rtHm * q.q_hminus +
                 rtH2p * q.q_h2plus + rt3b * q.q_three_body - rtdis * 4.48) *
               nH * 1.60219e-12;
      } else {
        L_H2 = -(rtgrain * (0.2 + 4.2 * crit) + rtHm * 3.53 * crit +
                 rtH2p * 1.83 * crit + (rt3b * crit - rtdis) * 4.48) *
               nH * 1.60219e-12;
      }
    } else if (cascade) {
      const H2FormationHeat q = h2_formation_heat_cascade(
          tt.T_K, nH, y[Sp::H], y[Sp::H2], y[Sp::e], y[Sp::Hp], y[Sp::He],
          *tt.cascade, false);
      L_H2 = -(rtHm * q.q_hminus + rtH2p * q.q_h2plus +
               rt3b * q.q_three_body - rtdis * 4.48) *
             nH * 1.60219e-12;
    } else {
      L_H2 = -(rtHm * 3.53 * crit + rtH2p * 1.83 * crit +
               (rt3b * crit - rtdis) * 4.48) *
             nH * 1.60219e-12;
    }
    // H- binding credit (a separate statement, so that the default's expression and its
    // rounding stay as they were)
    if (tt.hminus_binding) L_H2 -= rtHm * hm_bind * nH * 1.60219e-12;

    // Radiative recombinations (H+, He+, He++) leave the heat as net rates, forward
    // minus photon reverse: radiation carries the binding energy in both directions.
    // Removing the forward rate alone would charge the gas for every trapped
    // recombination/photoionization cycle.
    // H+ recombination minus the CR-producer losses; the CR term is composable
    // (a CR-free model omits it).  Each branch is the model's full expression.
    if constexpr (Model::cooling::has_cr_loss) {
      using Hp = typename Model::cooling::Hp_producers;
      // The second H2 CR channel (H2 + CR -> H+ + H-) is composable: a model
      // whose keep-set lacks it sets H2_CR_ch2 = -1.  Full models keep both
      // channels, so the sum (ch1 + ch2) stays byte-identical.
      double h2_cr_loss = k_rxn[Hp::H2_CR_ch1];
      if constexpr (Hp::H2_CR_ch2 >= 0) h2_cr_loss += k_rxn[Hp::H2_CR_ch2];
      dyHp =
          dy[Sp::Hp] + (k_rxn[cidx::Hp_rec_caseB] * y[Sp::Hp] * y[Sp::e] * nH -
                        k_rxn[cidx::Hp_rec_caseB + N_react] * y[Sp::H] -
                        (k_rxn[Hp::H_CR] + k_rxn[Hp::H_CRph]) * y[Sp::H] -
                        h2_cr_loss * y[Sp::H2]) *
                           dt;
    } else {
      dyHp = dy[Sp::Hp] +
             (k_rxn[cidx::Hp_rec_caseB] * y[Sp::Hp] * y[Sp::e] * nH -
              k_rxn[cidx::Hp_rec_caseB + N_react] * y[Sp::H]) *
                 dt;
    }
    // He+ recombination minus CR losses — only for models carrying He ions; the
    // CR-producer loss is composable (a He+-but-CR-free model omits it, mirroring
    // the dyHp split above).  Full models keep both terms, byte-identical.
    if constexpr (Model::cooling::has_he_ion) {
      if constexpr (Model::cooling::has_cr_loss) {
        using Hep = typename Model::cooling::Hep_producers;
        dyHep = dy[Sp::Hep] +
                (k_rxn[cidx::Hep_rec] * y[Sp::Hep] * y[Sp::e] * nH -
                 k_rxn[cidx::Hep_rec + N_react] * y[Sp::He] -
                 (k_rxn[Hep::He_CR] + k_rxn[Hep::He_CRph]) * y[Sp::He]) *
                    dt;
      } else {
        dyHep = dy[Sp::Hep] +
                (k_rxn[cidx::Hep_rec] * y[Sp::Hep] * y[Sp::e] * nH -
                 k_rxn[cidx::Hep_rec + N_react] * y[Sp::He]) *
                    dt;
      }
    }
    if constexpr (Model::cooling::has_he_pp) {
      // He++ + e <-> He+ + photon (GA08 No. 20, case B). Remove both
      // ion changes because radiation carries the 79.0 - 24.6 eV difference.
      const double rec = (k_rxn[cidx::Hepp_rec_caseB] * y[Sp::Hepp] * y[Sp::e] * nH -
                          k_rxn[cidx::Hepp_rec_caseB + N_react] * y[Sp::Hep]) *
                         dt;
      dyHepp += rec;
      dyHep -= rec;
    }

  } else {
    double dyH2 = dy[Sp::H2];
    L_H2 = -7.18e-12 * dyH2 / dt;
    constexpr double L_H2_max = 1.0e20;
    L_H2 = std::max(-L_H2_max, std::min(L_H2, L_H2_max));
  }

  Lambda_chem =
      ((2.18e-11 * dyHp + 3.94e-11 * dyHep + 12.66e-11 * dyHepp) / dt + L_H2) /
      (mH * m_p);
  // Preserve non-finite output so the acceptance layer rejects it; never
  // silently turn invalid chemical heating into a zero contribution.
}

template <class Model>
inline void compute_chemistry_cooling(
    const std::array<double, Model::N_sp>& y,
    const std::array<double, Model::N_sp>& dy,
    const std::array<double, 2 * Model::N_react>& k_rxn, double nH, double T_K,
    double dt, H2HeatNcr ncr, const H2HeatCascade* cascade, double mH,
    double& Lambda_chem, bool hminus_binding = false) {
  compute_chemistry_cooling<Model>(
      y, dy, k_rxn, nH, dt,
      chemistry_cooling_terms(nH, T_K, ncr, cascade, hminus_binding), mH,
      Lambda_chem);
}

// ─────────────────────────────────────────────────────────────────────────────
// saha_nonthermal_shift — how far non-thermal ionization moves y_e off Saha
//
// At the Saha state y_S the network is evaluated twice: with the caller's zeta /
// zeta_X, and with both set to zero. Their difference dr is the non-thermal
// production alone (the difference, not r itself, because the network's thermal rates
// and the Saha partition functions need not balance exactly). Treated as a perturbation,
// it shifts the electron abundance by dy_e = dr_e / |J_ee| in steady state, where
// |J_ee| y_e is the electrons' gross destruction (recombination) at y_S. The returned
// value is |dy_e| / y_e. For two-body electron-ion recombination the exact linear shift
// is half of this, so the estimate errs on the side of keeping the Newton solve.
template <class Model>
double saha_nonthermal_shift(
    double nH, double T_K, const std::array<double, Model::N_sp>& y_S,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl,
    const ChemParams& params,
    const std::array<double, 2 * Model::N_react>& var, double cnt_column,
    const ContinuumPhotons* photons = nullptr) {
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;
  using Sp = typename Model::Sp;
  ChemParams p = params;
  p.electron_fraction = y_S[Sp::e];
  p.Hm = y_S[Sp::Hm];
  p.Hp = y_S[Sp::Hp];
  p.H = y_S[Sp::H];
  p.H2 = 2.0 * y_S[Sp::H2];
  p.He = y_S[Sp::He];
  if constexpr (Model::has_uv_shield) {
    p.J_H2 = y_S[Sp::H2_p];
    p.J_H2O = y_S[Sp::H2O_p];
    p.J_tot = y_S[Sp::H_c] + y_S[Sp::D_c];
  }
  ChemParams p0 = p;
  p0.zeta = 0.0;
  p0.zeta_X = 0.0;
  const auto eos =
      thermo::make_eos_composition<Model>(y_S, p.mass_factor_per_h_nucleus);
  const double mu = thermo::mean_molecular_weight(eos);
  std::array<double, 2 * N_react> k{}, k0{};
  compute_base_rates<Model>(nH, T_K, mu, p, tbl, k, cnt_column, photons);
  compute_base_rates<Model>(nH, T_K, mu, p0, tbl, k0, cnt_column, photons);
  std::array<double, N_sp> r{}, r0{};
  std::array<double, N_sp * N_sp> J{};
  auto v = var, v0 = var;  // compute_rates writes its cache; keep the caller's
  compute_rates<Model>(k, nH, y_S, tbl, r, J, v);
  compute_rhs<Model>(k0, nH, y_S, tbl, r0, v0);
  const double ye = y_S[Sp::e];
  const double loss = std::abs(J[Sp::e * N_sp + Sp::e]) * ye;
  const double dr = std::abs(r[Sp::e] - r0[Sp::e]);
  if (!(ye > 0.0) || !(loss > 0.0) || !arche::is_finite(dr)) {
    return std::numeric_limits<
        double>::infinity();  // cannot judge: keep Newton
  }
  return dr / loss;
}

}  // namespace arche
