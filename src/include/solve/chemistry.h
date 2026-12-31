// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// chemistry.h — portable chemistry module umbrella header
//
// Provides a simplified interface for embedding the chemistry network
// into a fluid/hydrodynamics code. Key components:
//
//   ChemCell<Model>             — per-cell state (ChemState + var cache)
//   ZeroMetalCell               — alias for ChemCell<Nakauchi2019>
//   MetalGrainCell              — alias for ChemCell<Nakauchi2021>
//
//   chem_full_step()            — one chemistry interval with its cooling/heating
//
//   make_zero_metal_table()     — load ZeroMetalTable from data files
//   make_metal_grain_table()    — load MetalGrainTable from data files
//
// Minimal usage (zero-metal network):
// ─────────────────────────────────────────────────────────────────────────
//   #include "solve/chemistry.h"
//   using namespace arche;
//
//   // Load tables once at startup (shared across cells/threads)
//   ZeroMetalTable tbl = make_zero_metal_table("/path/to/data");
//
//   // Allocate per-cell state (heap for OpenMP/GPU parallel loops)
//   auto cell = std::make_unique<ZeroMetalCell>();
//   cell->state.nH = 1.0e2;  // H number density [cm^-3]
//   cell->state.T_K = 100.0;  // temperature [K]
//   // ... initialise cell->state.y[0..22] ...
//   cell->state.mu    = 1.22;   // mean molecular weight [m_p]
//   cell->state.gamma = 5.0/3.0;
//
//   ChemParams params;
//   params.T_rad = 2.725;     // CMB temperature [K]
//   ChemShielding shield;
//   shield.zeta = 1.0e-17;    // CR ionization rate [s^-1]
//   shield.cnt_column = rho * L;  // continuum shielding column [g cm^-2]
//
//   // Per time step:
//   ChemFullRates rates = chem_full_step(*cell, dt, params, shield, tbl);
//   // rates.Lambda_net — interval-mean net cooling [erg g^-1 s^-1];
//   // the caller applies e -= dt * rates.Lambda_net
// ─────────────────────────────────────────────────────────────────────────
//
// Note on stack vs heap:
//   MetalGrainCell contains var[2400] (~19 KB) + state (~0.8 KB).
//   Inside chem_full_step the integrator allocates its (95+1)^2 Newton
//   matrices (~74 KB each) on the stack and its point cache on the heap.
//   For OpenMP: declare MetalGrainCell with thread-private storage or heap.
//   For GPU:    allocate cells in device memory.
// ---------------------------------------------------------------------------

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "cooling/cooling.h"        // line_cool, cnt_cool
#include "cooling/cooling_grain.h"  // cnt_cool_metal
#include "cooling/cooling_molecular.h"  // line_cool_metal, LineCoolRates, EscapeState
#include "core/state.h"  // ChemState, ChemParams, ChemFullRates, ChemShielding,
#include "kinetics/photo_reverse_field.h"  // photo_reverse_field_valid
#include "kinetics/topology.h"   // ReactionTable + load_pf_tables_h5
#include "solve/chemreact.h"     // compute_chemistry_cooling
#include "solve/integrator.h"    // integ:: error-controlled backward Euler
#include "solve/rosenbrock.h"  // integ::rosenbrock_attempt (ChemSolver)
#include "solve/per_species_substep.h"  // integ::per_species_substep (ChemSolver)
#include "solve/conservation.h"  // conservation::project / fill_invariants
#include "solve/chem_cell.h"     // ChemCell
#include "solve/interval.h"      // IntervalInputs / IntervalProgress, project_step
#include "solve/bdf.h"           // the BDF option (Integrator::BackwardEulerBDF2)
#include "models/metal_grain/equilibrium.h"  // equichem_metal; pulls in rates.h
#include "models/metal_grain/reactions.h"    // metal_grain::net::init_topology
#include "models/primordial/equilibrium.h"   // equichem, equichem_minimal
#include "models/primordial/reactions.h"     // zero_metal::net::init_topology
                                             // ChemFullRates, phys::
#include "kinetics/reaction_index.h"  // zero_metal::, metal_grain:: constants
#include "model_traits.h"             // Nakauchi2019, Nakauchi2021
#ifdef ARCHE_XRAY
#include "cooling/xray_secondary.h"  // X-ray secondary ionization / heating
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <limits>
#include <memory>  // std::make_unique (integ::PointCache)

namespace arche {

// Convenience aliases matching the two supported networks
using ZeroMetalCell = ChemCell<Nakauchi2019>;
using MetalGrainCell = ChemCell<Nakauchi2021>;

// The output of a completed interval: finite, non-negative abundances, a usable mu and
// gamma, finite rates, and non-negative opacities and grain temperature.
template <class Cell>
bool interval_output_valid(const Cell& cell, const ChemFullRates& rates) {
  if (rates.solver_failed || !rates.conservation_projected) return false;
  for (double y : cell.state.y)
    if (!arche::is_finite(y) || y < 0) return false;
  if (!arche::is_finite(cell.state.mu) || cell.state.mu <= 0 ||
      !arche::is_finite(cell.state.gamma) || cell.state.gamma <= 1)
    return false;
  for (auto field : thermal_components)
    if (!arche::is_finite(rates.*field)) return false;
  return arche::is_finite(rates.k_gas) && rates.k_gas >= 0 &&
         arche::is_finite(rates.k_gr) && rates.k_gr >= 0 &&
         arche::is_finite(rates.T_gr_K) && rates.T_gr_K >= 0;
}

// ---------------------------------------------------------------------------
// apply_photo_split<Model>
//
// The operator-split photo channels of one chemistry interval of width dt, applied
// to cell.state.y after each accepted step and its projection: (ARCHE_XRAY) X-ray
// ionisation, and, when lw, LW photodissociation / photodetachment (after a Saha step;
// the network steps carry LW in their rates). Sets rates.Gamma_X.
// mH is m_H / m_p of the call and y_He_nuclei the He nuclei per H nucleus (the X-ray
// channel's electron fraction x_e = y_e / (1 + y_He_nuclei) and its heat per unit
// mass).
// ---------------------------------------------------------------------------
template <class Model>
void apply_photo_split(ChemCell<Model>& cell, double dt,
                       const ChemShielding& shield, LwCrossShield cross,
                       ChemFullRates& rates, bool lw, [[maybe_unused]] double mH,
                       [[maybe_unused]] double y_He_nuclei) {
  using Sp = typename Model::Sp;
  (void)rates;
  // ── Lyman-Werner photodissociation (operator-split) ───────────────────────
  if (lw && shield.J_LW21 > 0.0) {
    auto& y = cell.state.y;
    const integ::LwRates k =
        integ::lw_rates(cell.state.nH, cell.state.T_K, shield, cross);
    const double k_H2_LW = k.H2;
    const double k_HD_LW = k.HD;
    const double k_Hm_LW = k.Hm;

    // H2 + hν(LW) → H + H
    const double dy_H2 = y[Sp::H2] * (1.0 - std::exp(-k_H2_LW * dt));
    y[Sp::H2] -= dy_H2;
    y[Sp::H] += 2.0 * dy_H2;

    // HD + hν(LW) → H + D
    const double dy_HD = y[Sp::HD] * (1.0 - std::exp(-k_HD_LW * dt));
    y[Sp::HD] -= dy_HD;
    y[Sp::H] += dy_HD;
    y[Sp::D] += dy_HD;

    // H- + hν → H + e-
    const double dy_Hm = y[Sp::Hm] * (1.0 - std::exp(-k_Hm_LW * dt));
    y[Sp::Hm] -= dy_Hm;
    y[Sp::H] += dy_Hm;
    y[Sp::e] += dy_Hm;
  }

  // ── X-ray photoionization (operator-split) ────────────────────────────────
#ifdef ARCHE_XRAY
  if (shield.zeta_X > 0.0) {
    auto& y = cell.state.y;
    const double dt_x = dt;
    const double E_X = shield.E_X_eV;
    // x_e = n_e / (n_H + n_He) (xray_secondary.h).
    const double xe = y[Sp::e] / (1.0 + y_He_nuclei);
    const double e_cl = std::max(0.0, std::min(1.0, xe));

    const double sig_HI = xray::sigma_HI_Verner96(E_X);
    const xray::IonizationRates xr =
        xray::ionization_rates(shield.zeta_X, E_X, y[Sp::H], y[Sp::He], e_cl);
    const double zeta_X_He = xr.zeta_X_He;
    const double zeta_eff_H = xr.zeta_eff_H;
    const double zeta_eff_He = xr.zeta_eff_He;

    const double E_prim_HI = E_X - 13.6;
    const double E_prim_HeI = E_X - 24.6;

    const double dy_H = y[Sp::H] * (1.0 - std::exp(-zeta_eff_H * dt_x));
    const double dy_He = y[Sp::He] * (1.0 - std::exp(-zeta_eff_He * dt_x));

    y[Sp::H] -= dy_H;
    y[Sp::Hp] += dy_H;
    y[Sp::He] -= dy_He;
    y[Sp::Hep] += dy_He;
    y[Sp::e] += dy_H + dy_He;

    // He+ -> He++ X-ray ionization is a composable channel: it needs Sp::Hepp,
    // so models without He++ (has_he_pp == false, e.g. the compact minimal
    // network) omit it and keep the dominant HI/HeI channels above/below.
    [[maybe_unused]] double dy_Hep = 0.0;
    if constexpr (Model::cooling::has_he_pp) {
      if (E_X > 54.42 && y[Sp::Hep] > 0.0) {
        const double sig_HeII = xray::sigma_HeII_Verner96(E_X);
        const double zeta_X_HeII =
            (sig_HI > 0.0) ? shield.zeta_X * (sig_HeII / sig_HI) : 0.0;
        dy_Hep = y[Sp::Hep] * (1.0 - std::exp(-zeta_X_HeII * dt_x));
        y[Sp::Hep] -= dy_Hep;
        y[Sp::Hepp] += dy_Hep;
        y[Sp::e] += dy_Hep;
      }
    }

    const double Eh_HI =
        (E_prim_HI > 0.0) ? xray::secion_heat(E_prim_HI, e_cl) : 0.0;
    const double Eh_HeI =
        (E_prim_HeI > 0.0) ? xray::secion_heat(E_prim_HeI, e_cl) : 0.0;

    const double pre = phys::eV_to_erg / (mH * phys::m_p);
    rates.Gamma_X =
        (shield.zeta_X * y[Sp::H] * Eh_HI + zeta_X_He * y[Sp::He] * Eh_HeI) *
        pre;

    if constexpr (Model::cooling::has_he_pp) {
      const double E_prim_HeII = E_X - 54.42;
      if (E_X > 54.42 && dy_Hep > 0.0) {
        const double sig_HeII = xray::sigma_HeII_Verner96(E_X);
        const double zeta_X_HeII =
            (sig_HI > 0.0) ? shield.zeta_X * (sig_HeII / sig_HI) : 0.0;
        rates.Gamma_X += zeta_X_HeII * y[Sp::Hep] * E_prim_HeII * pre;
      }
    }
  }
#endif  // ARCHE_XRAY
}

// ---------------------------------------------------------------------------
// chem_integrate_adaptive<Model>
//
// The complete interval dt by the error-controlled backward Euler of
// solve/integrator.h: species and internal energy in one Newton, step doubling for
// the local error, weights ChemParams::rtol / atol / rtol_T. Each accepted step is
// projected onto the element/charge invariants and then gets the operator-split
// photo channels; the returned rates are the h-weighted means over the accepted
// steps, so e0 - dt*Lambda_net is the end state's EOS energy (to the Newton
// tolerance) when no photo channel acts. The internal steps advance their own
// temperature, but cell.state.T_K is returned at its input value (the caller owns the
// energy update). On failure the cell is restored to its input.
// ChemParams::integrator = BackwardEulerBDF2: the rest of a call that backward Euler
// does not finish in a few attempts is BDF (solve/bdf.h: bdf::takes_over,
// bdf::integrate_rest; what the two drivers share is in solve/interval.h).
// Grain models: every step solves the grain temperature at its iterates, seeded from
// the one at the step's start; the returned T_gr_K, k_gr, k_gas, tau_cnt and esc_cnt
// are those of the interval's end state, and the cell's escape state is the end
// state's solution. The continuum depth is ChemShielding::cnt_column times the opacity
// at each evaluated state (0 = optically thin). The grains evaporate over the interval
// as solve/grain_evaporation.h describes: the release is planned from the input state
// and enters every step, and the projection's targets include it.
// ---------------------------------------------------------------------------
// ChemSolver::backward_euler_one_step_checked: the species the a-posteriori check watches enter it as
// max(y, floor) with this floor [per H nucleus].
constexpr double kCheckFloorY = 1.0e-14;

// backward_euler_one_step_checked, T criterion: true when the call must be redone. An end temperature
// that is not finite and positive always counts (whatever check_T_min); otherwise the
// change over the call must exceed check_dlog_T dex where max(T_in, T_end) >=
// check_T_min [K], and check_dlog_T_cold dex below it. T_in is the call's input
// temperature (finite, > 0).
inline bool check_T_exceeded(double T_in, double T_end, const ChemParams& params) {
  if (!(arche::is_finite(T_end) && T_end > 0.0)) return true;
  const double bound = std::max(T_end, T_in) >= params.check_T_min ? params.check_dlog_T
                                                                  : params.check_dlog_T_cold;
  return std::abs(std::log10(T_end / T_in)) > bound;
}

// rosenbrock, stagnation at a jump of the rate function (chem_integrate_adaptive).  An
// accepted step whose |T1 - T0| is at most kRosStallUlps max(ulp(ln T0), eps) T0 made no
// progress in T: the EOS inversion resolves ln T to about its own ulp (secant_log_T in
// thermo/eos.cc), 8.6e-12 K at 4822 K.  kRosStallCycles such steps in a row, each followed
// by an error-estimate rejection, switch the rest of the call to backward_euler_adaptive's pair.
constexpr double kRosStallUlps = 4.0;
constexpr int kRosStallCycles = 3;

template <class Model>
ChemFullRates chem_integrate_adaptive(
    ChemCell<Model>& cell, double dt, const ChemParams& params,
    const ChemShielding& shield,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl) {
  constexpr int N_sp = Model::N_sp;
  if (!h2heat_ncr_valid(params.h2heat_ncr)) {
    throw std::invalid_argument(
        "chem_full_step: params.h2heat_ncr is not an H2HeatNcr enumerator");
  }
  if (params.h2heat_ncr == H2HeatNcr::Cascade &&
      !h2heat_cascade_valid(params.h2heat_cascade)) {
    throw std::invalid_argument(
        "chem_full_step: params.h2heat_cascade has a value outside an "
        "enumeration or invalid grain weights");
  }
  if (!arche::is_finite(params.T_rad) || params.T_rad <= 0.0) {
    throw std::invalid_argument(
        "chem_full_step: params.T_rad must be set to a finite positive value "
        "[K]");
  }
  if (params.use_saha && !(arche::is_finite(params.saha_threshold_nH) &&
                           params.saha_threshold_nH > 0.0)) {
    throw std::invalid_argument(
        "chem_full_step: params.saha_threshold_nH must be finite and positive "
        "[cm^-3] when params.use_saha is true");
  }
  if (!(params.rtol > 0.0) || !(params.atol > 0.0) || !(params.rtol_T > 0.0) ||
      params.internal_max_steps < 1 || !(params.internal_max_step > 0)) {
    throw std::invalid_argument(
        "chem_full_step: rtol, atol, rtol_T and internal_max_step must be "
        "positive and "
        "internal_max_steps >= 1");
  }
  if (params.solver != ChemSolver::backward_euler_adaptive &&
      params.solver != ChemSolver::per_species_substep &&
      params.solver != ChemSolver::rosenbrock_rodas3 &&
      params.solver != ChemSolver::backward_euler_one_step_checked) {
    throw std::invalid_argument(
        "chem_full_step: params.solver must be ChemSolver::backward_euler_adaptive, "
        "per_species_substep, rosenbrock_rodas3 or backward_euler_one_step_checked");
  }
  // The check watches y(H2), y(e), y(HD) and T of the primordial models; the metal/grain
  // models have no such list defined here.
  if (params.solver == ChemSolver::backward_euler_one_step_checked &&
      (Model::has_grain || !arche::is_finite(params.check_dlog_y) ||
       !(params.check_dlog_y > 0.0) || !arche::is_finite(params.check_dlog_T) ||
       !(params.check_dlog_T > 0.0) || !arche::is_finite(params.check_T_min) ||
       !(params.check_T_min >= 0.0) || !arche::is_finite(params.check_dlog_T_cold) ||
       !(params.check_dlog_T_cold > 0.0) || !arche::is_finite(params.check_dlog_y_HD) ||
       !(params.check_dlog_y_HD > 0.0))) {
    throw std::invalid_argument(
        "chem_full_step: ChemSolver::backward_euler_one_step_checked needs a model without grains, "
        "finite check_dlog_y, check_dlog_T, check_dlog_T_cold and check_dlog_y_HD > 0 [dex] "
        "and finite check_T_min >= 0 [K]");
  }
  // The BDF continuation (solve/bdf.h) continues backward Euler's step doubling;
  // the other ChemSolver choices do not hand over to it.
  if (params.integrator == Integrator::BackwardEulerBDF2 &&
      params.solver != ChemSolver::backward_euler_adaptive) {
    throw std::invalid_argument(
        "chem_full_step: Integrator::BackwardEulerBDF2 needs "
        "ChemSolver::backward_euler_adaptive");
  }
  if (params.solver == ChemSolver::rosenbrock_rodas3 && Model::has_grain) {
    throw std::invalid_argument(
        "chem_full_step: ChemSolver::rosenbrock_rodas3 needs a model without grains");
  }
  if (params.solver == ChemSolver::per_species_substep) {
    if (Model::has_grain || shield.J_LW21 > 0.0 || !(params.substep_eps > 0.0) ||
        !(params.substep_max_n_nuclei > 0.0))
      throw std::invalid_argument(
          "chem_full_step: ChemSolver::per_species_substep needs a model without "
          "grains, J_LW21 = 0, substep_eps > 0 and substep_max_n_nuclei > 0");
    // Above substep_max_n_nuclei the call is integrated by backward_euler_adaptive (ChemParams).
    // params.mass_factor_per_h_nucleus is not the call's yet (it is filled below).
    const double mass_factor =
        thermo::mass_factor_per_h_nucleus<Model>(cell.state.y, params.mass_per_h);
    if (cell.state.nH * mass_factor > params.substep_max_n_nuclei) {
      ChemParams q = params;
      q.solver = ChemSolver::backward_euler_adaptive;
      return chem_integrate_adaptive<Model>(cell, dt, q, shield, tbl);
    }
  }
  if (!arche::is_finite(shield.cnt_column) || shield.cnt_column < 0.0) {
    throw std::invalid_argument(
        "chem_full_step: shield.cnt_column must be finite and non-negative [g "
        "cm^-2]");
  }
  if constexpr (Model::has_grain) {
    if (!(cell.state.nH > 0.0) || !arche::is_finite(cell.state.nH)) {
      throw std::invalid_argument(
          "chem_full_step: hydrogen number density must be finite and positive [cm^-3]");
    }
    if (!arche::is_finite(params.T_gr_K) || params.T_gr_K <= 0.0) {
      throw std::invalid_argument(
          "chem_full_step: params.T_gr_K must be set to a finite positive "
          "value [K] for "
          "metal_grain");
    }
    if (!grain_balance_valid(params.grain_balance)) {
      throw std::invalid_argument(
          "chem_full_step: params.grain_balance is not a GrainBalance "
          "that can be chosen");
    }
    if (!photo_reverse_field_valid(params.photo_reverse_field)) {
      throw std::invalid_argument(
          "chem_full_step: params.photo_reverse_field is not a "
          "PhotoReverseField enumerator");
    }
  }
  if constexpr (Model::has_escape) {
    if (!fs_collision_coef_valid(params.fs_coef)) {
      throw std::invalid_argument(
          "chem_full_step: params.fs_coef has a value outside an "
          "enumeration");
    }
  }
  // The integrator keeps every abundance non-negative and accepts a step only if it
  // ends that way, so a negative input could never be advanced.
  for (int i = 0; i < N_sp; ++i) {
    if (!arche::is_finite(cell.state.y[i]) || cell.state.y[i] < 0.0) {
      throw std::invalid_argument(
          "chem_full_step: every abundance y must be finite and non-negative");
    }
  }
  if (params.mass_per_h != MassPerH::Constant &&
      params.mass_per_h != MassPerH::Composition) {
    throw std::invalid_argument(
        "chem_full_step: params.mass_per_h must be MassPerH::Constant or "
        "MassPerH::Composition");
  }
  if (params.cont_emission != ContEmission::lte_table &&
      params.cont_emission != ContEmission::abundances &&
      params.cont_emission != ContEmission::model_default &&
      params.cont_emission != ContEmission::abundances_tau) {
    throw std::invalid_argument(
        "chem_full_step: params.cont_emission must be ContEmission::lte_table, "
        "ContEmission::abundances, ContEmission::abundances_tau or "
        "ContEmission::model_default");
  }
  if (params.lw_cross_shield != LwCrossShield::none &&
      params.lw_cross_shield != LwCrossShield::wg11) {
    throw std::invalid_argument(
        "chem_full_step: params.lw_cross_shield must be LwCrossShield::none or "
        "LwCrossShield::wg11");
  }
  if (params.hd_cooling != HdCooling::lipovka2005 &&
      params.hd_cooling != HdCooling::ncr) {
    throw std::invalid_argument(
        "chem_full_step: params.hd_cooling must be HdCooling::lipovka2005 or "
        "HdCooling::ncr");
  }
  if (params.dplus_h2_rate != DplusH2Rate::ga08 &&
      params.dplus_h2_rate != DplusH2Rate::constant &&
      params.dplus_h2_rate != DplusH2Rate::langevin &&
      params.dplus_h2_rate != DplusH2Rate::faure2024) {
    throw std::invalid_argument(
        "chem_full_step: params.dplus_h2_rate must be DplusH2Rate::ga08, constant, "
        "langevin or faure2024");
  }
  if (params.photo_reverse_levels != PhotoReverseLevels::lte &&
      params.photo_reverse_levels != PhotoReverseLevels::populations) {
    throw std::invalid_argument(
        "chem_full_step: params.photo_reverse_levels must be "
        "PhotoReverseLevels::lte or PhotoReverseLevels::populations");
  }
  if (params.cont_escape != ContEscape::step &&
      params.cont_escape != ContEscape::smooth &&
      params.cont_escape != ContEscape::model_default) {
    throw std::invalid_argument(
        "chem_full_step: params.cont_escape must be ContEscape::step, "
        "ContEscape::smooth or ContEscape::model_default");
  }
  if constexpr (Model::has_grain) {
    if (params.cont_emission != ContEmission::abundances_tau &&
        params.cont_emission != ContEmission::lte_table &&
        params.cont_emission != ContEmission::model_default) {
      throw std::invalid_argument(
          "chem_full_step: params.cont_emission must be lte_table, model_default, "
          "or abundances_tau for the grain models");
    }
    const bool mixture = integ::uses_grain_continuum<Model>(params);
    if (mixture && (params.grain_balance != GrainBalance::EmitterField ||
                    params.photo_reverse_field != PhotoReverseField::Mix))
      throw std::invalid_argument(
          "chem_full_step: grain abundances_tau requires emitter_field and mix");
    if (!mixture && params.cont_escape == ContEscape::smooth) {
      throw std::invalid_argument(
          "chem_full_step: params.cont_escape = ContEscape::smooth needs "
          "ContEmission::abundances_tau for the grain models");
    }
  }
  if (params.integrator != Integrator::BackwardEuler &&
      params.integrator != Integrator::BackwardEulerBDF2) {
    throw std::invalid_argument(
        "chem_full_step: params.integrator must be Integrator::BackwardEuler or "
        "Integrator::BackwardEulerBDF2");
  }
  // What the accepted steps build (solve/interval.h); the names below refer into it.
  IntervalProgress<Model> pr;
  ChemParams& p = pr.p;
  p = params;
  if (shield.J_LW21 > 0. &&
      (shield.lw_spectrum != LwSpectrum::Flat &&
       shield.lw_spectrum != LwSpectrum::PowerLaw &&
       !(shield.lw_spectrum == LwSpectrum::Blackbody &&
         shield.lw_Tbb_K >= kLwTbbMin && shield.lw_Tbb_K <= kLwTbbMax))) {
    throw std::invalid_argument("chem_full_step: invalid atomic pumping spectrum or blackbody temperature");
  }
  p.h_line_photons = hydrogen_excitation::photon_occupations(
      shield.J_LW21, shield.lw_spectrum, shield.lw_Tbb_K);
  p.zeta = shield.zeta;
#ifdef ARCHE_XRAY
  p.zeta_X = shield.zeta_X;
#endif
  const integ::Tolerance tol{params.rtol, params.atol, params.rtol_T};
  const ChemCell<Model> cell_in = cell;
  const double nH = cell.state.nH;
  SolveStatus& st = pr.st;
  auto fail = [&](SolveFailure reason) {
    cell = cell_in;
    // backward_euler_one_step_checked: a call that the one step could not finish is redone from the input
    // with backward_euler_adaptive, like a call the check refuses (counted in check_fallbacks and
    // check_fallbacks_failed). backward_euler_adaptive's own failure is then returned as it is.
    if (params.solver == ChemSolver::backward_euler_one_step_checked) {
      ChemParams q = params;
      q.solver = ChemSolver::backward_euler_adaptive;
      ChemFullRates rd = chem_integrate_adaptive<Model>(cell, dt, q, shield, tbl);
      rd.status.check_fallbacks = 1;
      rd.status.check_fallbacks_failed = 1;
      return rd;
    }
    ChemFullRates r;
    r.solver_failed = true;
    st.reason = reason;
    st.accepted_substeps = 0;
    st.completed_time = 0.0;
    r.status = st;
    return r;
  };
  if (!arche::is_finite(dt) || dt <= 0.0) return fail(SolveFailure::no_progress);
  // Quasi-neutral input.  Over a fluid cell of size L a plasma can hold a net charge of
  // only (lambda_D / L)^2 of its electrons, decades below double precision, so a
  // charged input is a defect of the caller's state (transport, floors, an initial
  // condition), not physics.  Every step projects its end state onto zero net charge
  // and is refused when that repair exceeds the error weights or the projection's
  // limit (each species shifted by at most conservation::kMaxRelShift of itself, except
  // a move of at most conservation::kMaxAbsShift, so a charge residual above
  // kMaxRelShift / max|q| of SUM q^2 y -- a multiply charged species counts even when it
  // is absent -- is declined unless every move it needs is that small); an input
  // imbalance makes the repair
  // independent of the step width, and no step could be accepted.  Any charged input
  // is therefore tried against the same element-preserving projection here:
  //   the projection accepts it: an imbalance whose neutralisation exceeds the error
  //     weights is projected once here, and SolveStatus reports it; a smaller one is
  //     left to the steps' own projection, so a neutral input is integrated exactly as
  //     before -- unless it is not small against the charges present (a species moves
  //     by more than kMaxRelShift of itself, e.g. an excess of 1e-17 electrons without
  //     ions).  The steps would then start from a gas that no reaction can neutralise,
  //     so it is projected here too, below the error weights and therefore unreported;
  //   the projection declines and |net| <= atol: the imbalance is moved onto the
  //     electrons (y_e += net), which carry no element, or, where they are too few,
  //     removed by a projection bounded by atol (conservation::absorb_charge); the
  //     change is inside every error weight;
  //   otherwise the input is rejected.
  if (tbl.n_invariants > 0 && tbl.charge_invariant_row >= 0) {
    const double* q = tbl.invariants.data() +
                      static_cast<std::size_t>(tbl.charge_invariant_row) * N_sp;
    double net = 0.0, carried = 0.0;
    for (int i = 0; i < N_sp; ++i) {
      net += q[i] * cell.state.y[i];
      carried += std::abs(q[i]) * cell.state.y[i];
    }
    st.input_charge_imbalance = carried > 0.0 ? std::abs(net) / carried : 0.0;
    std::array<double, N_sp> yn = cell.state.y;
    if (net != 0.0) {
      std::array<double, conservation::kMaxRows> no_carry{};
      if (conservation::project<N_sp>(tbl.invariants.data(), tbl.n_invariants,
                                      tbl.charge_invariant_row, cell.state.y,
                                      yn, no_carry)) {
        bool small_against_carriers = true;
        for (int i = 0; i < N_sp; ++i) {
          const double moved = std::abs(yn[i] - cell.state.y[i]);
          const double w =
              tol.atol +
              tol.rtol * std::max(std::abs(yn[i]), std::abs(cell.state.y[i]));
          if (std::abs(net) > tol.atol && moved > w)
            st.input_neutralized = true;
          if (moved > conservation::kMaxRelShift * std::abs(cell.state.y[i]))
            small_against_carriers = false;
        }
        if (st.input_neutralized || !small_against_carriers) cell.state.y = yn;
      } else {
        if (!conservation::absorb_charge<N_sp>(
                tbl.invariants.data(), tbl.n_invariants,
                tbl.charge_invariant_row, Model::Sp::e, tol.atol, cell.state.y))
          throw std::invalid_argument(
              "chem_full_step: the input's net charge (" +
              std::to_string(st.input_charge_imbalance) +
              " of the charge carried) cannot be neutralised within "
              "conservation::kMaxRelShift; the input state must be "
              "charge-neutral");
      }
    }
  }

  // The mass per H nucleus of the call (MassPerH, core/state.h), from the input
  // after its neutralisation (which moves only electrons, of mass number 0).  Every
  // reaction, the projection, the grain release and the photo channels conserve the
  // elements, so it holds over the call; the Jacobian has no row for it.  The He
  // nuclei per H nucleus enter the X-ray channel's electron fraction.
  p.mass_factor_per_h_nucleus =
      thermo::mass_factor_per_h_nucleus<Model>(cell.state.y, params.mass_per_h);
  if (!arche::is_finite(p.mass_factor_per_h_nucleus) ||
      !(p.mass_factor_per_h_nucleus > 0.0)) {
    cell = cell_in;
    throw std::invalid_argument(
        "chem_full_step: params.mass_per_h = Composition needs a finite, "
        "positive sum_i A_i y_i (the mass per H nucleus in m_p)");
  }
  const double mH = p.mass_factor_per_h_nucleus;
  const double y_He_nuclei =
      params.mass_per_h == MassPerH::Composition
          ? composition::element_total<typename Model::Species>(
                cell.state.y, composition::kElementHe)
          : abundance_ref::yHe;

  pr.end.T_gr = params.T_gr_K;
  integ::EscOf<Model>& es = pr.es;
  if constexpr (Model::has_escape) es = cell.es;
  // Point evaluations shared by the three steps of one attempt (integrator.h).
  auto cache = std::make_unique<integ::PointCache<Model>>();
  // Grain evaporation over the interval (solve/grain_evaporation.h), from its input
  // state: the grain temperature at the input temperature, seeded from params.
  GrainRelease<Model> release;
  // The grain temperature of the last attempt start (attempt_params) and the
  // temperature and seed p.T_gr_K it was solved from: an attempt that starts from
  // them again (the first one, at the input state; a retry of a refused attempt)
  // takes it instead of solving again, the same value.
  double start_T = std::numeric_limits<double>::quiet_NaN();
  double start_seed = start_T, start_T_gr = start_T;
  auto start_y = cell.state.y;
  if constexpr (Model::has_grain) {
    integ::Radiative r_in;
    integ::continuum_at<Model>(cell.state.y, nH, cell.state.T_K, p, shield, r_in);
    release = plan_grain_release<Model>(nH, r_in.T_gr, dt, mH, cell.state.y);
    start_T = cell.state.T_K;
    start_seed = p.T_gr_K;
    start_T_gr = r_in.T_gr;
  }
  const GrainRelease<Model>* rel = release.active ? &release : nullptr;
  double& t = pr.t;
  double h = std::min(dt, params.internal_max_step);
  // Start with the step size the error control proposed at the end of this cell's last
  // call, where the conditions it was found under have not changed much.
  {
    const auto& sh = cell.step_hint;
    auto close = [](double a, double b) {
      return std::abs(a - b) <=
             kStepHintMaxChange * std::max(std::abs(a), std::abs(b));
    };
    if ((params.solver == ChemSolver::backward_euler_adaptive ||
         params.solver == ChemSolver::rosenbrock_rodas3) &&
        sh.h > 0.0 &&
        close(sh.nH, nH) && close(sh.T_K, cell.state.T_K) &&
        close(sh.zeta, shield.zeta) && close(sh.J_LW21, shield.J_LW21) &&
        close(sh.cnt_column, shield.cnt_column))
      h = std::min(h, sh.h);
  }
  // The error control's step size, before the interval end cuts it.
  double h_ctrl = h;
  // The latest accepted step: the temperature seed of the next one, and the history the
  // BDF continuation starts from.
  LastStep<N_sp> last;
  // The Newton matrix of the first half step, which the second (of the same width)
  // starts from.
  auto lu_half = std::make_unique<integ::DenseLU<N_sp + 1>>();
  // The interval's resolution: the loop ends once less than this remains.  The error
  // control may take the step below it -- a stiff start can need its first steps many
  // decades below dt (e.g. ~1e-11 s at n_H = 1e19 cm^-3) -- but a step that a rejection
  // for any other cause (a failed solve, a refused projection, a non-finite error)
  // shortened below it ends the call.  A cause that does not shrink with the step width
  // (a defect of the state rather than of the step) therefore ends the call after at
  // most log4(1 / (8 eps)) ~ 25 shortenings.
  const double h_min = 8.0 * std::numeric_limits<double>::epsilon() * dt;
  // Whether the last attempt was refused for a cause other than a finite local error.
  bool failure_shortened = false;
  double substep_scale = 1.0;  // per_species_substep: shortening after failures
  // rosenbrock_rodas3: stagnation at a jump of the rate function.  RODAS3 linearises at the step
  // start; a step across a jump of f in T into a region with fast modes that the Jacobian
  // does not hold (e.g. the gas opacity, 0 above log10 R = -5, kinetics/rates.h) is refused
  // by its error estimate, and the widths it accepts can leave T unchanged at the
  // resolution of the EOS inversion, so that the state never reaches the jump and the call
  // ends with interval_budget.  ros_stalled: the latest accepted step was a rosenbrock step
  // without progress in T (kRosStallUlps); ros_stall_cycles: such steps, each followed by
  // an error-estimate rejection, with no step with progress and no failed attempt between
  // them (either resets the count); ros_be: the rest of the call takes
  // backward_euler_adaptive's pair (implicit at the end state).  ros_be stays set to the end of the
  // call: a pair step from a state at the jump leaves it there as well, and rosenbrock
  // stalls again.
  bool ros_stalled = false, ros_be = false;
  int ros_stall_cycles = 0;
  // backward_euler_one_step_checked takes one step over the rest of the interval; its
  // check follows the loop.
  const bool backward_euler_one_step_like =
      params.solver == ChemSolver::backward_euler_one_step_checked;
  const IntervalInputs<Model> in{nH, dt, h_min, mH, params, shield, tbl, tol, rel};
  auto reject = [&](SolveFailure why) { pr.reject(why, h); };
  while (dt - t > h_min) {
    // The BDF option (solve/bdf.h): the rest of the interval, or back to backward
    // Euler.
    if (bdf::takes_over(p, st)) {
      const bdf::Handback back = bdf::integrate_rest<Model>(in, pr, cell, last, h);
      if (back.failure != SolveFailure::none) return fail(back.failure);
      ros_stalled = false;
      ros_stall_cycles = 0;
      if (back.returned) {
        h = back.h;
        last.h = 0.0;  // no temperature trend across the hand-back
      }
      continue;
    }
    if (st.attempted_substeps >= params.internal_max_steps)
      return fail(SolveFailure::interval_budget);
    if (params.solver == ChemSolver::per_species_substep) {
      // The sub-step from the state at its start, times the shortening of the
      // failed attempts since the last accepted one.
      // Capped at the rest of the interval before the shortening, so that a failed
      // attempt shortens the next one also when the width is larger (or +inf).
      h = substep_scale *
          std::min(integ::per_species_substep_width<Model>(nH, cell.state.y,
                                                       cell.state.T_K, p, shield, es,
                                                       tbl, params.substep_eps),
                   dt - t);
      h = std::min(h, params.internal_max_step);
      if (!(h > 0.0)) return fail(SolveFailure::no_progress);
    }
    h_ctrl = h;
    h = std::min(h, dt - t);
    if (!(h > (failure_shortened ? h_min : 0.0)) || t + h == t)
      return fail(SolveFailure::no_progress);
    ++st.attempted_substeps;
    const std::array<double, N_sp> y0 = cell.state.y;
    const double T0 = cell.state.T_K;
    const ChemParams pa = [&] {
      if (Model::has_grain && T0 == start_T && p.T_gr_K == start_seed &&
          (!integ::uses_grain_continuum<Model>(p) || y0 == start_y)) {
        ChemParams q = p;
        q.T_gr_K = start_T_gr;
        return q;
      }
      ChemParams q = attempt_params<Model>(in, p, T0, y0);
      start_y = y0;
      start_T = T0;
      start_seed = p.T_gr_K;
      start_T_gr = q.T_gr_K;
      return q;
    }();
    // Saha or network for this attempt, decided at its start.
    double shift = -1.0;
    bool no_state = false;
    const bool saha =
        !pr.no_saha && integ::saha_regime<Model>(nH, y0, T0, pa, tbl, cell.var, &shift,
                                                 &no_state, shield);
    if (shift >= 0.0) st.saha_nonthermal_shift = shift;
    st.saha_unsolved_attempts += int(pr.no_saha || no_state);
    cache->clear();
    auto step = [&](const std::array<double, N_sp>& ys, double Ts, double hs,
                    const ChemParams& ps, const integ::EscOf<Model>& es0,
                    bool end_rates, const integ::StepGuess<Model>& g,
                    integ::DenseLU<N_sp + 1>* lu) {
      return saha
                 ? integ::saha_step<Model>(nH, ys, Ts, hs, ps, shield, es0, tbl,
                                           tol, cache.get(), rel, g.T_seed)
                 : integ::be_step<Model>(nH, ys, Ts, hs, ps, shield, es0, tbl,
                                         tol, cache.get(), end_rates, rel, &g,
                                         lu);
    };
    // Where the steps start their iterations (integ::StepGuess): the full step's
    // temperature root from the trend of the last accepted step, the first half's from
    // the midpoint of the start and the full step's end, and the second half -- which
    // ends where the full step ends -- from the full step's end state, with the first
    // half's Newton matrix (the same width).
    integ::StepGuess<Model> ga, gb1, gb2;
    if (last.h > 0.0) ga.T_seed = T0 + (T0 - last.T0) * (h / last.h);
    // backward_euler_one_step_checked: one step over h, accepted without a local-error estimate (err = 0).
    // Its result stands in for both halves below (b1 = b2 = that step, weights 1/2 each),
    // so the projection, the rates and the bookkeeping are those of backward_euler_adaptive.
    const bool substep = params.solver == ChemSolver::per_species_substep;
    // rosenbrock_rodas3: one RODAS3 attempt with an embedded error estimate; its start-state
    // rates stand in for the first half (b1) and its end-state rates for the second (b2),
    // so the interval mean is their trapezoid. A Saha attempt takes backward_euler_adaptive's pair of
    // Saha steps with its step-doubling error estimate.
    const bool ros = params.solver == ChemSolver::rosenbrock_rodas3 && !saha && !ros_be;
    if (params.solver == ChemSolver::rosenbrock_rodas3 && !saha && ros_be)
      ++st.ros_be_attempts;
    const bool single = backward_euler_one_step_like || substep;
    double ros_err = 0.0;
    integ::StepResult<Model> a, b1, b2;
    if (ros) {
      integ::rosenbrock_attempt<Model>(nH, y0, T0, h, pa, shield, es, tbl, tol, b1,
                                       b2, ros_err);
      a = b2;
    } else if (single) {
      b2 = substep && !saha
               ? integ::per_species_substep<Model>(nH, y0, T0, h, pa, shield, es, tbl)
               : step(y0, T0, h, pa, es, true, ga, lu_half.get());
      a = b2;
      b1 = b2;
      a.newton = b1.newton = 0;
      a.fallback = b1.fallback = false;
      a.rad_resolved = b1.rad_resolved = false;
    } else {
      // The full step serves only the error estimate: its end state, not its rates.
      a = step(y0, T0, h, pa, es, false, ga, nullptr);
      if (a.ok) gb1.T_seed = 0.5 * (T0 + a.T);
      b1 = step(y0, T0, 0.5 * h, pa, es, true, gb1, lu_half.get());
      if (a.ok && b1.ok) {
        ChemParams pm = pa;  // the second half starts at the first half's end
        pm.T_gr_K = b1.rad_end.T_gr;
        gb2.y = &a.y;
        gb2.T = a.T;
        gb2.lu = b1.lu_valid;
        gb2.T_seed = a.T;
        b2 = step(b1.y, b1.T, 0.5 * h, pm, b1.es_end, true, gb2,
                  lu_half.get());
      }
    }
    // No Saha composition at a temperature these steps needed (e.g. where the equilibrium
    // constants leave the range of double): the network takes this attempt from the same
    // state with the same width, and the rest of the call.
    if (a.no_saha_state || b1.no_saha_state || b2.no_saha_state) {
      pr.no_saha = true;
      --st.attempted_substeps;  // not refused: taken by the network instead
      h = h_ctrl;
      continue;
    }
    const int newton = a.newton + b1.newton + b2.newton;
    st.newton_total += newton;
    st.newton_iterations =
        std::max({st.newton_iterations, a.newton, b1.newton, b2.newton});
    // Steps that needed integrator.h's fixed-temperature fallback.
    st.temperature_iterations +=
        int(a.fallback) + int(b1.fallback) + int(b2.fallback);
    for (const auto* r : {&a, &b1, &b2}) {
      st.trad_resolves += int(r->rad_resolved);
      st.trad_resolve_failures += int(r->rad_resolved && !r->ok);
    }
    if (!(a.ok && b1.ok && b2.ok)) {
      reject(!a.ok ? a.reason : (!b1.ok ? b1.reason : b2.reason));
      failure_shortened = true;
      ros_stalled = false;  // a stall cycle is a stalled step and an error rejection
      ros_stall_cycles = 0;
      h *= integ::kShrinkFail;
      substep_scale *= integ::kShrinkFail;
      continue;
    }
    const double err =
        ros ? ros_err
            : (single ? 0.0
                      : integ::weighted_rms<N_sp>(a.y, a.T, b2.y, b2.T, tol));
    st.update_norm = err;
    if (!(err <= 1.0)) {
      reject(SolveFailure::output_rejected);
      if (ros && ros_stalled && ++ros_stall_cycles >= kRosStallCycles) ros_be = true;
      ros_stalled = false;  // one count per stalled step
      failure_shortened = !arche::is_finite(err);
      h *= arche::is_finite(err)
               ? std::max(integ::kShrinkMin,
                          std::min(0.9, ros ? integ::kSafety / std::cbrt(err)
                                            : integ::kSafety / std::sqrt(err)))
               : integ::kShrinkFail;
      h *= bdf::be_reject_shrink(p, st);  // the BDF option (solve/bdf.h); 1 otherwise
      continue;
    }
    // Accept the pair's end state: project it onto the invariants of the step start
    // (project_step). The grain release changes y outside the reactions: the targets
    // are the start state's totals plus what the release added over the two half steps.
    std::array<double, N_sp> y0_target = y0, y1;
    if (rel) {
      apply_grain_release_amount<Model>(*rel, h, y0_target);
      add_grain_sink_change<Model>(*rel, b1.y, 0.5 * h, y0_target);
      add_grain_sink_change<Model>(*rel, b2.y, 0.5 * h, y0_target);
    }
    // per_species_substep: the sweep does not conserve the elements and the charge (each
    // species is updated alone), and its scheme restores the totals after every
    // sub-step whatever the repair; only the projection's own limit
    // (conservation::kMaxRelShift) refuses a sub-step.
    const SolveFailure pf = project_step<Model>(in, y0_target, b2.y, y1,
                                                cell.cons_carry, st, !substep);
    if (pf != SolveFailure::none) {
      reject(pf);
      failure_shortened = true;
      ros_stalled = false;  // a stall cycle is a stalled step and an error rejection
      ros_stall_cycles = 0;
      h *= integ::kShrinkFail;
      substep_scale *= integ::kShrinkFail;
      continue;
    }
    cell.state.y = y1;
    cell.var = b2.var;
    ChemFullRates sr;  // this step's rates: mean of its two half steps
    integ::add_step_rates<Model>(b1, 0.5, sr);
    integ::add_step_rates<Model>(b2, 0.5, sr);
    // Operator-split photo channels at fixed specific internal energy (plus X-ray
    // heating); the end temperature follows from the EOS when they changed anything.
    // LW is split only after a Saha step: the network steps carry it in their rates.
    double T1 = b2.T;
    // per_species_substep: its energy update gives e1 at the sweep's abundances; the
    // temperature follows from e1 at the projected ones.
    // rosenbrock_rodas3: the same, with e1 of the step's (y, e) end state.
    if (substep || ros) {
      T1 = thermo::temperature_from_specific_internal_energy<Model>(
          cell.state.y, mH, integ::eos_energy<Model>(b2.y, b2.T, mH));
      if (!arche::is_finite(T1) || !(T1 > 0.0)) return fail(SolveFailure::nonfinite);
    }
    const double e_before = integ::eos_energy<Model>(cell.state.y, T1, mH);
    const auto y_before_split = cell.state.y;
    apply_photo_split<Model>(cell, h, shield, params.lw_cross_shield, sr, saha, mH,
                             y_He_nuclei);
    if (cell.state.y != y_before_split || sr.Gamma_X != 0.0) {
      T1 = thermo::temperature_from_specific_internal_energy<Model>(
          cell.state.y, mH, e_before + h * sr.Gamma_X);
      if (!arche::is_finite(T1) || !(T1 > 0.0))
        return fail(SolveFailure::nonfinite);
    }
    ros_stalled = false;
    if (ros && !(h < h_ctrl)) {  // not a step shortened to the end of the interval
      const double lnT = std::log(T0);
      const double ulp_lnT = std::max(
          std::nextafter(lnT, std::numeric_limits<double>::infinity()) - lnT,
          std::numeric_limits<double>::epsilon());
      ros_stalled = std::abs(T1 - T0) <= kRosStallUlps * ulp_lnT * T0;
    }
    if (!ros_stalled) ros_stall_cycles = 0;
    cell.state.T_K = T1;
    pr.accept(h, sr, b2.rad_end, b2.es_end);
    failure_shortened = false;
    substep_scale = 1.0;
    last.y0 = y0;
    last.T0 = T0;
    last.h = h;
    const bool cut = h < h_ctrl;  // the interval end shortened this step
    h *= std::min(integ::kGrowMax,
                  ros ? integ::kSafety / std::cbrt(std::max(err, 1.0e-10))
                      : integ::kSafety / std::sqrt(std::max(err, 1.0e-10)));
    h = std::min(h, params.internal_max_step);
    if (cut) h = std::max(h, h_ctrl);
    if (backward_euler_one_step_like)
      h = params.internal_max_step;  // the rest of the interval in one step
    cell.step_hint = {
        h, nH, cell.state.T_K, shield.zeta, shield.J_LW21, shield.cnt_column};
  }

  // backward_euler_one_step_checked: compare the end state of the call with its input; redo the whole
  // call from the input with backward_euler_adaptive when y(H2), y(e) or y(HD) moved by more than
  // check_dlog_y dex (each value taken as max(y, kCheckFloorY), so a species that crosses
  // the floor counts as a change from the floor, and one below it at both ends as none),
  // or T by more than check_dlog_T dex where max(T_in, T_end) >= check_T_min [K], and by
  // more than check_dlog_T_cold dex below it (there H2/HD cooling moves T by more per
  // call; check_dlog_T was set for the Arrhenius error of the end temperature at
  // 2000-5000 K); y(HD) is held to
  // check_dlog_y_HD instead of check_dlog_y. cell.state.T_K still holds the integrator's end
  // temperature here (the input value is restored below).
  if constexpr (!Model::has_grain) {
    if (params.solver == ChemSolver::backward_euler_one_step_checked) {
      using Sp = typename Model::Sp;
      bool bad = check_T_exceeded(cell_in.state.T_K, cell.state.T_K, params);
      for (const int i : {static_cast<int>(Sp::H2), static_cast<int>(Sp::e),
                          static_cast<int>(Sp::HD)}) {
        const double y0 = cell_in.state.y[i], y1 = cell.state.y[i];
        const double bound =
            i == static_cast<int>(Sp::HD) ? params.check_dlog_y_HD : params.check_dlog_y;
        if (std::abs(std::log10(std::max(y1, kCheckFloorY) /
                                std::max(y0, kCheckFloorY))) > bound)
          bad = true;
      }
      if (bad) {
        cell = cell_in;
        ChemParams q = params;
        q.solver = ChemSolver::backward_euler_adaptive;
        ChemFullRates rd = chem_integrate_adaptive<Model>(cell, dt, q, shield, tbl);
        rd.status.check_fallbacks = 1;
        return rd;
      }
    }
  }

  ChemFullRates r;
  for (auto field : thermal_components) r.*field = pr.acc.*field / dt;
  r.Lambda_net = r.Lambda_line + r.Lambda_cnt + r.Lambda_chem - r.Gamma_CR
#ifdef ARCHE_XRAY
                 - r.Gamma_X
#endif
      ;
  r.k_gas = pr.end.k_gas;
  if constexpr (!Model::has_grain) {
    // abundances_tau: lines_at's k_gas is 0 on the thin side (no kappa_R there); the
    // output is sqrt(kappa_P kappa_R) at the end state, one gas_mean_opacity per call.
    if (cont_tau_at_abundances(p.cont_emission, false))
      r.k_gas = gas_mean_opacity_abund<typename Model::Sp, Model::N_sp>(
                    cell.state.y, cell.state.nH, cell.state.T_K, mH)
                    .k_eff();
  }
  r.k_gr = pr.end.k_gr;
  r.tau_cnt = pr.end.tau;
  r.esc_cnt = pr.end.esc;
  r.T_gr_K = Model::has_grain ? pr.end.T_gr : params.T_gr_K;
  if constexpr (Model::has_escape) cell.es = es;
  r.conservation_projected = true;
  // The API leaves the gas temperature to the caller (ChemFullRates: the input
  // temperature stays fixed; the caller applies -dt*Lambda_net to its energy), so the
  // integrator's end temperature is not written back.
  cell.state.T_K = cell_in.state.T_K;
  if (rel)
    finish_grain_release<Model>(*rel, cell.state.y);  // complete evaporation
  {
    const auto eos = thermo::make_eos_composition<Model>(cell.state.y, mH);
    cell.state.mu = thermo::mean_molecular_weight(eos);
    cell.state.gamma = thermo::adiabatic_index(eos, cell.state.T_K);
  }
  st.reason = SolveFailure::none;
  st.completed_time = dt;
  r.status = st;
  if (!interval_output_valid(cell, r))
    return fail(SolveFailure::output_rejected);
  return r;
}

// ---------------------------------------------------------------------------
// chem_full_step<Model>
//
// Advances the chemistry of one cell over dt and returns the interval-mean
// cooling/heating breakdown (chem_integrate_adaptive). The step control, the
// retries and the rollback on failure all live here, never in the caller.
// ---------------------------------------------------------------------------
template <class Model>
ChemFullRates chem_full_step(
    ChemCell<Model>& cell, double dt, const ChemParams& params,
    const ChemShielding& shield,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl) {
  return chem_integrate_adaptive<Model>(cell, dt, params, shield, tbl);
}

// ---------------------------------------------------------------------------
// make_zero_metal_table()
// ---------------------------------------------------------------------------
inline ZeroMetalTable make_zero_metal_table(
    const std::string& prim_chem_table) {
  ZeroMetalTable tbl;
  zero_metal::net::init_topology(tbl);      // reaction topology from C++ source
  load_pf_tables_h5(tbl, prim_chem_table);  // partition functions from HDF5
  // Element/charge rows for the conservation projection, verified against the
  // topology just loaded (solve/conservation.h).
  conservation::fill_invariants<zero_metal::Species>(tbl);
  return tbl;
}

// ---------------------------------------------------------------------------
// make_minimal_table() — compact 15-species / 33-reaction Nakauchi2019_Minimal
//   topology (built from the full keep-set via the catalog remap) with the
//   partition-function tables placed into the compact slots by canonical
//   species (the full PF tables are loaded once and copied across).
// ---------------------------------------------------------------------------
inline zero_metal_minimal::MinimalTable make_minimal_table(
    const std::string& prim_chem_table) {
  zero_metal_minimal::MinimalTable tbl;
  zero_metal_minimal::build_topology(tbl);  // compact reaction topology

  ZeroMetalTable full_tmp;
  load_pf_tables_h5(full_tmp, prim_chem_table);  // full PF tables (by species)
  for (int i = 0; i < zero_metal_minimal::N_sp; ++i) {
    int full_i =
        zero_metal::Species::local(zero_metal_minimal::Species::canonical(i));
    tbl.pf_table[i] = full_tmp.pf_table[full_i];
  }
  conservation::fill_invariants<zero_metal_minimal::Species>(tbl);
  return tbl;
}

// ---------------------------------------------------------------------------
// make_metal_grain_table()
// ---------------------------------------------------------------------------
inline MetalGrainTable make_metal_grain_table(
    const std::string& metal_chem_table) {
  MetalGrainTable tbl;
  metal_grain::net::init_topology(tbl);  // reaction topology from C++ source
  // Partition functions from HDF5 for the species 0..88; the dust reservoirs
  // after them have none.
  load_pf_tables_h5(tbl, metal_chem_table, metal_grain::N_sp_table);
  // Element/charge rows for the conservation projection, verified against the
  // topology just loaded (solve/conservation.h).  core/species_composition.h
  // registers all 95 catalog species, so the rows are derived and checked
  // rather than skipped.
  conservation::fill_invariants<metal_grain::Species>(tbl);
  return tbl;
}

// ---------------------------------------------------------------------------
// make_metal_minimal_table() — compact 44-species Nakauchi2021_Minimal topology
//   built from the full keep-set via the catalog remap, with the
//   partition-function tables placed into the compact slots by canonical
//   species.  The full PF-loaded table is retained (aux_full_metal): the compact
//   rate path evaluates the kept reactions' laws on it and the compact Saha the
//   compact species' partition functions (see compute_base_rates /
//   MinimalMetalSaha).
// ---------------------------------------------------------------------------
inline metal_grain_minimal::MinimalTable make_metal_minimal_table(
    const MetalGrainTable& full) {
  metal_grain_minimal::MinimalTable tbl;
  metal_grain_minimal::build_topology(tbl);  // compact reaction topology
  for (int i = 0; i < metal_grain_minimal::N_sp; ++i)
    tbl.pf_table[i] = full.pf_table[metal_grain::Species::local(
        metal_grain_minimal::Species::canonical(i))];
  tbl.aux_full_metal = std::make_shared<MetalGrainTable>(full);
  conservation::fill_invariants<metal_grain_minimal::Species>(tbl);
  return tbl;
}

}  // namespace arche
