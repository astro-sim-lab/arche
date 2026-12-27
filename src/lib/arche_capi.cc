// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
// ---------------------------------------------------------------------------
// arche_capi.cc — implementation of the C ABI.
//
// Wraps the C++ facade (arche_api.h): marshals the plain-C mirror structs to
// and from the arche:: POD structs, reinterprets the opaque C handle pointers
// as the corresponding arche:: handle pointers, and catches every exception at
// the boundary, translating it to a status code plus a thread-local message.
// ---------------------------------------------------------------------------
#include "api/arche_capi.h"

#include <limits>
#include <stdexcept>
#include <string>

#include "api/arche_api.h"

namespace {

// Per-thread last-error message (returned by arche_last_error()).
thread_local std::string g_last_error;
void set_last_error(const char* msg) { g_last_error = msg ? msg : ""; }

// ── Struct marshalling (field-by-field; order-independent, layout-agnostic) ──
arche::ChemParams to_cpp(const ArcheChemParams& c) {
  arche::ChemParams p;
  p.internal_max_step = c.internal_max_step;
  p.rtol = c.rtol;
  p.atol = c.atol;
  p.rtol_T = c.rtol_T;
  p.internal_max_steps = c.internal_max_steps;
  p.use_saha = c.use_saha != 0;
  p.saha_threshold_nH = c.saha_threshold_nH;
  p.saha_nonthermal_tol = c.saha_nonthermal_tol;
  p.zeta = c.zeta;
  p.zeta_X = c.zeta_X;
  p.T_rad = c.T_rad;
  p.T_gr_K = c.T_gr_K;
  p.Z_metal = c.Z_metal;
  p.T_cr_desorp = c.T_cr_desorp;
  p.H = c.H;
  p.H2 = c.H2;
  p.He = c.He;
  p.J_H2 = c.J_H2;
  p.J_H2O = c.J_H2O;
  p.J_tot = c.J_tot;
  p.mass_per_h = static_cast<arche::MassPerH>(c.mass_per_h);
  p.integrator = static_cast<arche::Integrator>(c.integrator);
  // The three model choices are checked here, for every model (chem_full_step
  // checks grain_balance and photo_reverse_field only for the models that read
  // them); to_cpp runs inside guarded(), so the throw becomes
  // ARCHE_ERR_INVALID_ARGUMENT.
  if (c.grain_balance != ARCHE_GRAIN_BALANCE_TGAS_FIELD &&
      // c.grain_balance != ARCHE_GRAIN_BALANCE_OMUKAI2005 &&  // omukai2005 disabled
      c.grain_balance != ARCHE_GRAIN_BALANCE_EMITTER_FIELD)
    throw std::invalid_argument(
        "grain_balance must be one of ARCHE_GRAIN_BALANCE_*");
  if (c.photo_reverse_field != ARCHE_PHOTO_REVERSE_FIELD_TGAS &&
      c.photo_reverse_field != ARCHE_PHOTO_REVERSE_FIELD_MIX)
    throw std::invalid_argument(
        "photo_reverse_field must be one of ARCHE_PHOTO_REVERSE_FIELD_*");
  if (c.h2heat_ncr < ARCHE_H2HEAT_NCR_OMUKAI2000 ||
      c.h2heat_ncr > ARCHE_H2HEAT_NCR_CASCADE)
    throw std::invalid_argument("h2heat_ncr must be one of ARCHE_H2HEAT_NCR_*");
  p.grain_balance = static_cast<arche::GrainBalance>(c.grain_balance);
  p.photo_reverse_field =
      static_cast<arche::PhotoReverseField>(c.photo_reverse_field);
  p.h2heat_ncr = static_cast<arche::H2HeatNcr>(c.h2heat_ncr);
  p.solver = static_cast<arche::ChemSolver>(c.solver);
  p.substep_eps = c.substep_eps;
  p.substep_max_n_nuclei = c.substep_max_n_nuclei;
  p.cont_emission = static_cast<arche::ContEmission>(c.cont_emission);
  p.check_dlog_y = c.check_dlog_y;
  p.check_dlog_T = c.check_dlog_T;
  p.check_T_min = c.check_T_min;
  p.check_dlog_T_cold = c.check_dlog_T_cold;
  p.check_dlog_y_HD = c.check_dlog_y_HD;
  p.cont_escape = static_cast<arche::ContEscape>(c.cont_escape);
  p.lw_cross_shield = static_cast<arche::LwCrossShield>(c.lw_cross_shield);
  p.photo_reverse_levels =
      static_cast<arche::PhotoReverseLevels>(c.photo_reverse_levels);
  p.hd_cooling = static_cast<arche::HdCooling>(c.hd_cooling);
  p.dplus_h2_rate = static_cast<arche::DplusH2Rate>(c.dplus_h2_rate);
  return p;
}

arche::ChemShielding to_cpp(const ArcheChemShielding& c) {
  arche::ChemShielding s;
  s.zeta = c.zeta;
  s.Nc_H = c.Nc_H;
  s.Nc_H2 = c.Nc_H2;
  s.Nc_HD = c.Nc_HD;
  s.cnt_column = c.cnt_column;
  s.J_LW21 = c.J_LW21;
  s.Nc_CO = c.Nc_CO;
  s.Nc_OH = c.Nc_OH;
  s.Nc_H2O = c.Nc_H2O;
  s.Nc_CII = c.Nc_CII;
  s.Nc_CI = c.Nc_CI;
  s.Nc_OI = c.Nc_OI;
  s.zeta_X = c.zeta_X;
  s.E_X_eV = c.E_X_eV;
  s.Hm_photodetach = c.Hm_photodetach;
  return s;
}

// The rates of a call in a C rates struct (ArcheChemFullRates from
// ChemFullRates, ArcheChemFullRatesF from ChemFullRatesF: the same member
// names).
template <class Rates, class CRates>
void from_cpp(const Rates& r, CRates& c) {
  c.Lambda_net = r.Lambda_net;
  c.Lambda_line = r.Lambda_line;
  c.Lambda_cnt = r.Lambda_cnt;
  c.Lambda_chem = r.Lambda_chem;
  c.Gamma_CR = r.Gamma_CR;
  c.Gamma_X = r.Gamma_X;
  c.Lambda_H2 = r.Lambda_H2;
  c.Lambda_HD = r.Lambda_HD;
  c.Lambda_Lya = r.Lambda_Lya;
  c.Lambda_CO = r.Lambda_CO;
  c.Lambda_OH = r.Lambda_OH;
  c.Lambda_H2O = r.Lambda_H2O;
  c.Lambda_CII = r.Lambda_CII;
  c.Lambda_CI = r.Lambda_CI;
  c.Lambda_OI = r.Lambda_OI;
  c.Lambda_gr = r.Lambda_gr;
  c.Lambda_gas = r.Lambda_gas;
  c.k_gas = r.k_gas;
  c.k_gr = r.k_gr;
  c.tau_cnt = r.tau_cnt;
  c.esc_cnt = r.esc_cnt;
  c.T_gr_K = r.T_gr_K;
  c.solver_failed = r.solver_failed ? 1 : 0;
  c.conservation_projected = r.conservation_projected ? 1 : 0;
  c.failure_reason = static_cast<int>(r.status.reason);
  c.newton_iterations = r.status.newton_iterations;
  c.temperature_iterations = r.status.temperature_iterations;
  c.attempted_substeps = r.status.attempted_substeps;
  c.accepted_substeps = r.status.accepted_substeps;
  c.rejected_substeps = r.status.rejected_substeps;
  c.newton_total = r.status.newton_total;
  c.completed_time = r.status.completed_time;
  c.internal_step = r.status.internal_step;
  c.residual_absolute = r.status.residual_absolute;
  c.projection_max_relative = r.status.projection_max_relative;
  c.last_failure = static_cast<int>(r.status.last_failure);
  c.residual_norm = r.status.residual_norm;
  c.update_norm = r.status.update_norm;
  c.temperature_norm = r.status.temperature_norm;
  c.saha_nonthermal_shift = r.status.saha_nonthermal_shift;
  c.input_charge_imbalance = r.status.input_charge_imbalance;
  c.input_neutralized = r.status.input_neutralized ? 1 : 0;
  for (int k = 0; k < ARCHE_SOLVE_COUNT; ++k)
    c.rejections_by_reason[k] = r.status.rejections_by_reason[k];
  c.last_failure_run = r.status.last_failure_run;
  c.last_failure_run_h = r.status.last_failure_run_h;
  c.check_fallbacks = r.status.check_fallbacks;
  c.check_fallbacks_failed = r.status.check_fallbacks_failed;
}

// The ARCHE_SOLVE_* codes are the numeric values of arche::SolveFailure.
static_assert(
    static_cast<int>(arche::SolveFailure::none) == ARCHE_SOLVE_NONE &&
        static_cast<int>(arche::SolveFailure::max_iterations) ==
            ARCHE_SOLVE_MAX_ITERATIONS &&
        static_cast<int>(arche::SolveFailure::stagnation) ==
            ARCHE_SOLVE_STAGNATION &&
        static_cast<int>(arche::SolveFailure::nonfinite) ==
            ARCHE_SOLVE_NONFINITE &&
        static_cast<int>(arche::SolveFailure::singular_jacobian) ==
            ARCHE_SOLVE_SINGULAR_JACOBIAN &&
        static_cast<int>(arche::SolveFailure::line_search) ==
            ARCHE_SOLVE_LINE_SEARCH &&
        static_cast<int>(arche::SolveFailure::temperature_bracket) ==
            ARCHE_SOLVE_TEMPERATURE_BRACKET &&
        static_cast<int>(arche::SolveFailure::temperature_iterations) ==
            ARCHE_SOLVE_TEMPERATURE_ITERATIONS &&
        static_cast<int>(arche::SolveFailure::projection_rejected) ==
            ARCHE_SOLVE_PROJECTION_REJECTED &&
        static_cast<int>(arche::SolveFailure::invariants_unavailable) ==
            ARCHE_SOLVE_INVARIANTS_UNAVAILABLE &&
        static_cast<int>(arche::SolveFailure::output_rejected) ==
            ARCHE_SOLVE_OUTPUT_REJECTED &&
        static_cast<int>(arche::SolveFailure::thermal_rejected) ==
            ARCHE_SOLVE_THERMAL_REJECTED &&
        static_cast<int>(arche::SolveFailure::interval_budget) ==
            ARCHE_SOLVE_INTERVAL_BUDGET &&
        static_cast<int>(arche::SolveFailure::no_progress) ==
            ARCHE_SOLVE_NO_PROGRESS,
    "ARCHE_SOLVE_* must match arche::SolveFailure");
static_assert(arche::kSolveFailureCount == ARCHE_SOLVE_COUNT,
              "ARCHE_SOLVE_COUNT must match arche::kSolveFailureCount");
static_assert(
    static_cast<int>(arche::MassPerH::Constant) == ARCHE_MASS_PER_H_CONSTANT &&
        static_cast<int>(arche::MassPerH::Composition) ==
            ARCHE_MASS_PER_H_COMPOSITION,
    "ARCHE_MASS_PER_H_* must match arche::MassPerH");
static_assert(
    static_cast<int>(arche::ChemSolver::backward_euler_adaptive) ==
            ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE &&
        static_cast<int>(arche::ChemSolver::per_species_substep) ==
            ARCHE_SOLVER_PER_SPECIES_SUBSTEP &&
        static_cast<int>(arche::ChemSolver::rosenbrock_rodas3) ==
            ARCHE_SOLVER_ROSENBROCK_RODAS3 &&
        static_cast<int>(arche::ChemSolver::backward_euler_one_step_checked) ==
            ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED,
    "ARCHE_SOLVER_* must match arche::ChemSolver");
static_assert(
    static_cast<int>(arche::Integrator::BackwardEuler) ==
            ARCHE_INTEGRATOR_BACKWARD_EULER &&
        static_cast<int>(arche::Integrator::BackwardEulerBDF2) ==
            ARCHE_INTEGRATOR_BE_BDF2,
    "ARCHE_INTEGRATOR_* must match arche::Integrator");
static_assert(
    static_cast<int>(arche::GrainBalance::TgasField) ==
            ARCHE_GRAIN_BALANCE_TGAS_FIELD &&
        // omukai2005 disabled
        // static_cast<int>(arche::GrainBalance::Omukai2005) ==
        //     ARCHE_GRAIN_BALANCE_OMUKAI2005 &&
        static_cast<int>(arche::GrainBalance::EmitterField) ==
            ARCHE_GRAIN_BALANCE_EMITTER_FIELD,
    "ARCHE_GRAIN_BALANCE_* must match arche::GrainBalance");
static_assert(
    static_cast<int>(arche::PhotoReverseField::Tgas) ==
            ARCHE_PHOTO_REVERSE_FIELD_TGAS &&
        static_cast<int>(arche::PhotoReverseField::Mix) ==
            ARCHE_PHOTO_REVERSE_FIELD_MIX,
    "ARCHE_PHOTO_REVERSE_FIELD_* must match arche::PhotoReverseField");
static_assert(
    static_cast<int>(arche::H2HeatNcr::Omukai2000) ==
            ARCHE_H2HEAT_NCR_OMUKAI2000 &&
        static_cast<int>(arche::H2HeatNcr::Lique2015) ==
            ARCHE_H2HEAT_NCR_LIQUE2015 &&
        static_cast<int>(arche::H2HeatNcr::Lique2015Extrap) ==
            ARCHE_H2HEAT_NCR_LIQUE2015_EXTRAP &&
        static_cast<int>(arche::H2HeatNcr::Lique2015L20) ==
            ARCHE_H2HEAT_NCR_LIQUE2015_L20 &&
        static_cast<int>(arche::H2HeatNcr::Cascade) ==
            ARCHE_H2HEAT_NCR_CASCADE,
    "ARCHE_H2HEAT_NCR_* must match arche::H2HeatNcr");
static_assert(
    static_cast<int>(arche::ContEmission::lte_table) ==
            ARCHE_CONT_EMISSION_LTE_TABLE &&
        static_cast<int>(arche::ContEmission::abundances) ==
            ARCHE_CONT_EMISSION_ABUNDANCES &&
        static_cast<int>(arche::ContEmission::model_default) ==
            ARCHE_CONT_EMISSION_MODEL_DEFAULT &&
        static_cast<int>(arche::ContEmission::abundances_tau) ==
            ARCHE_CONT_EMISSION_ABUNDANCES_TAU,
    "ARCHE_CONT_EMISSION_* must match arche::ContEmission");
static_assert(
    static_cast<int>(arche::ContEscape::step) == ARCHE_CONT_ESCAPE_STEP &&
        static_cast<int>(arche::ContEscape::smooth) == ARCHE_CONT_ESCAPE_SMOOTH &&
        static_cast<int>(arche::ContEscape::model_default) ==
            ARCHE_CONT_ESCAPE_MODEL_DEFAULT,
    "ARCHE_CONT_ESCAPE_* must match arche::ContEscape");
static_assert(
    static_cast<int>(arche::LwCrossShield::none) == ARCHE_LW_CROSS_SHIELD_NONE &&
        static_cast<int>(arche::LwCrossShield::wg11) == ARCHE_LW_CROSS_SHIELD_WG11,
    "ARCHE_LW_CROSS_SHIELD_* must match arche::LwCrossShield");
static_assert(
    static_cast<int>(arche::PhotoReverseLevels::lte) ==
            ARCHE_PHOTO_REVERSE_LEVELS_LTE &&
        static_cast<int>(arche::PhotoReverseLevels::populations) ==
            ARCHE_PHOTO_REVERSE_LEVELS_POPULATIONS,
    "ARCHE_PHOTO_REVERSE_LEVELS_* must match arche::PhotoReverseLevels");
static_assert(
    static_cast<int>(arche::HdCooling::lipovka2005) == ARCHE_HD_COOLING_LIPOVKA2005 &&
        static_cast<int>(arche::HdCooling::ncr) == ARCHE_HD_COOLING_NCR,
    "ARCHE_HD_COOLING_* must match arche::HdCooling");
static_assert(
    static_cast<int>(arche::DplusH2Rate::ga08) == ARCHE_DPLUS_H2_RATE_GA08 &&
        static_cast<int>(arche::DplusH2Rate::constant) == ARCHE_DPLUS_H2_RATE_CONSTANT &&
        static_cast<int>(arche::DplusH2Rate::langevin) == ARCHE_DPLUS_H2_RATE_LANGEVIN &&
        static_cast<int>(arche::DplusH2Rate::faure2024) == ARCHE_DPLUS_H2_RATE_FAURE2024,
    "ARCHE_DPLUS_H2_RATE_* must match arche::DplusH2Rate");

// An ARCHE_MASS_PER_H_* value as arche::MassPerH; false (and the message for
// arche_last_error) for any other value.
bool mass_per_h_from_c(int v, arche::MassPerH& m) {
  if (v != ARCHE_MASS_PER_H_CONSTANT && v != ARCHE_MASS_PER_H_COMPOSITION) {
    set_last_error(
        "mass_per_h must be ARCHE_MASS_PER_H_CONSTANT or "
        "ARCHE_MASS_PER_H_COMPOSITION");
    return false;
  }
  m = static_cast<arche::MassPerH>(v);
  return true;
}

// Map a caught exception to an ARCHE_ERR_* code (and record its message).
template <class Fn>
int guarded(Fn&& fn) {
  try {
    fn();
    return ARCHE_OK;
  } catch (const std::invalid_argument& e) {
    set_last_error(e.what());
    return ARCHE_ERR_INVALID_ARGUMENT;
  } catch (const std::runtime_error& e) {
    set_last_error(e.what());
    return ARCHE_ERR_RUNTIME;
  } catch (const std::exception& e) {
    set_last_error(e.what());
    return ARCHE_ERR_UNKNOWN;
  } catch (...) {
    set_last_error("unknown error");
    return ARCHE_ERR_UNKNOWN;
  }
}

// A host cell step through the C structs: the C host cell's values in the C++
// one, and back (y and totals are written through their pointers).
template <class Real, class CHost, class CRates>
int step_host(const ArcheModelRuntime* model, ArcheModelCell* cell, CHost* host,
              double dt, const ArcheChemParams* params,
              const ArcheChemShielding* shield, CRates* out, bool need_totals) {
  if (!model || !cell || !host || !host->y || (need_totals && !host->totals) ||
      !params || !shield)
    return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::HostCell<Real> h{host->y,   host->totals, host->nH,
                            host->T_K, host->mu,     host->gamma};
    const arche::ChemFullRatesOf<Real> r =
        arche::model_step(*reinterpret_cast<const arche::ModelRuntime*>(model),
                          *reinterpret_cast<arche::ModelCell*>(cell), h, dt,
                          to_cpp(*params), to_cpp(*shield));
    host->mu = h.mu;
    host->gamma = h.gamma;
    if (out) from_cpp(r, *out);
  });
}

}  // namespace

extern "C" {

// ── Struct initialisers ─────────────────────────────────────────────────────
// Copy the C++ defaults field-by-field so the C mirrors can never drift from
// core/state.h.
void arche_chem_params_init(ArcheChemParams* params) {
  if (!params) return;
  const arche::ChemParams d;
  params->internal_max_step = d.internal_max_step;
  params->rtol = d.rtol;
  params->atol = d.atol;
  params->rtol_T = d.rtol_T;
  params->internal_max_steps = d.internal_max_steps;
  params->use_saha = d.use_saha ? 1 : 0;
  params->saha_threshold_nH = d.saha_threshold_nH;
  params->saha_nonthermal_tol = d.saha_nonthermal_tol;
  params->zeta = d.zeta;
  params->zeta_X = d.zeta_X;
  params->T_rad = d.T_rad;
  params->T_gr_K = d.T_gr_K;
  params->Z_metal = d.Z_metal;
  params->T_cr_desorp = d.T_cr_desorp;
  params->H = d.H;
  params->H2 = d.H2;
  params->He = d.He;
  params->J_H2 = d.J_H2;
  params->J_H2O = d.J_H2O;
  params->J_tot = d.J_tot;
  params->mass_per_h = static_cast<int>(d.mass_per_h);
  params->integrator = static_cast<int>(d.integrator);
  params->grain_balance = static_cast<int>(d.grain_balance);
  params->photo_reverse_field = static_cast<int>(d.photo_reverse_field);
  params->h2heat_ncr = static_cast<int>(d.h2heat_ncr);
  params->solver = static_cast<int>(d.solver);
  params->substep_eps = d.substep_eps;
  params->substep_max_n_nuclei = d.substep_max_n_nuclei;
  params->cont_emission = static_cast<int>(d.cont_emission);
  params->check_dlog_y = d.check_dlog_y;
  params->check_dlog_T = d.check_dlog_T;
  params->check_T_min = d.check_T_min;
  params->check_dlog_T_cold = d.check_dlog_T_cold;
  params->check_dlog_y_HD = d.check_dlog_y_HD;
  params->cont_escape = static_cast<int>(d.cont_escape);
  params->lw_cross_shield = static_cast<int>(d.lw_cross_shield);
  params->photo_reverse_levels = static_cast<int>(d.photo_reverse_levels);
  params->hd_cooling = static_cast<int>(d.hd_cooling);
  params->dplus_h2_rate = static_cast<int>(d.dplus_h2_rate);
}
void arche_chem_shielding_init(ArcheChemShielding* shield) {
  if (!shield) return;
  const arche::ChemShielding d;
  shield->zeta = d.zeta;
  shield->Nc_H = d.Nc_H;
  shield->Nc_H2 = d.Nc_H2;
  shield->Nc_HD = d.Nc_HD;
  shield->cnt_column = d.cnt_column;
  shield->J_LW21 = d.J_LW21;
  shield->Nc_CO = d.Nc_CO;
  shield->Nc_OH = d.Nc_OH;
  shield->Nc_H2O = d.Nc_H2O;
  shield->Nc_CII = d.Nc_CII;
  shield->Nc_CI = d.Nc_CI;
  shield->Nc_OI = d.Nc_OI;
  shield->zeta_X = d.zeta_X;
  shield->E_X_eV = d.E_X_eV;
  shield->Hm_photodetach = d.Hm_photodetach;
}

// ── Cell lifecycle ─────────────────────────────────────────────────────────
ArchePrimCell* arche_prim_cell_create(void) {
  return reinterpret_cast<ArchePrimCell*>(arche::prim_cell_create());
}
void arche_prim_cell_free(ArchePrimCell* cell) {
  arche::prim_cell_destroy(reinterpret_cast<arche::PrimCell*>(cell));
}
ArcheMetalCell* arche_metal_cell_create(void) {
  return reinterpret_cast<ArcheMetalCell*>(arche::metal_cell_create());
}
void arche_metal_cell_free(ArcheMetalCell* cell) {
  arche::metal_cell_destroy(reinterpret_cast<arche::MetalCell*>(cell));
}

// ── Per-cell state ─────────────────────────────────────────────────────────
void arche_prim_cell_set_state(ArchePrimCell* cell, const ArchePrimState* st) {
  if (!cell || !st) return;
  arche::ChemStateZM& s =
      arche::prim_cell_state(*reinterpret_cast<arche::PrimCell*>(cell));
  for (int i = 0; i < ARCHE_PRIM_NSP; ++i) s.y[i] = st->y[i];
  s.nH = st->nH;
  s.T_K = st->T_K;
  s.mu = st->mu;
  s.gamma = st->gamma;
}
void arche_prim_cell_get_state(const ArchePrimCell* cell, ArchePrimState* st) {
  if (!cell || !st) return;
  const arche::ChemStateZM& s =
      arche::prim_cell_state(*reinterpret_cast<const arche::PrimCell*>(cell));
  for (int i = 0; i < ARCHE_PRIM_NSP; ++i) st->y[i] = s.y[i];
  st->nH = s.nH;
  st->T_K = s.T_K;
  st->mu = s.mu;
  st->gamma = s.gamma;
}
void arche_metal_cell_set_state(ArcheMetalCell* cell,
                                const ArcheMetalState* st) {
  if (!cell || !st) return;
  arche::ChemStateMG& s =
      arche::metal_cell_state(*reinterpret_cast<arche::MetalCell*>(cell));
  for (int i = 0; i < ARCHE_METAL_NSP; ++i) s.y[i] = st->y[i];
  s.nH = st->nH;
  s.T_K = st->T_K;
  s.mu = st->mu;
  s.gamma = st->gamma;
}
void arche_metal_cell_get_state(const ArcheMetalCell* cell,
                                ArcheMetalState* st) {
  if (!cell || !st) return;
  const arche::ChemStateMG& s =
      arche::metal_cell_state(*reinterpret_cast<const arche::MetalCell*>(cell));
  for (int i = 0; i < ARCHE_METAL_NSP; ++i) st->y[i] = s.y[i];
  st->nH = s.nH;
  st->T_K = s.T_K;
  st->mu = s.mu;
  st->gamma = s.gamma;
}

// ── Table loaders ──────────────────────────────────────────────────────────
ArchePrimTable* arche_prim_table_load(const char* h5_path) {
  if (!h5_path) {
    set_last_error("arche_prim_table_load: h5_path is NULL");
    return nullptr;
  }
  ArchePrimTable* out = nullptr;
  guarded([&] {
    out = reinterpret_cast<ArchePrimTable*>(arche::load_prim_table(h5_path));
  });
  return out;
}
void arche_prim_table_free(ArchePrimTable* tbl) {
  arche::prim_table_destroy(reinterpret_cast<arche::PrimTable*>(tbl));
}
ArcheMetalTable* arche_metal_table_load(const char* h5_path) {
  if (!h5_path) {
    set_last_error("arche_metal_table_load: h5_path is NULL");
    return nullptr;
  }
  ArcheMetalTable* out = nullptr;
  guarded([&] {
    out = reinterpret_cast<ArcheMetalTable*>(arche::load_metal_table(h5_path));
  });
  return out;
}
void arche_metal_table_free(ArcheMetalTable* tbl) {
  arche::metal_table_destroy(reinterpret_cast<arche::MetalTable*>(tbl));
}

// ── Stepping ───────────────────────────────────────────────────────────────
int arche_chem_full_step_prim(ArchePrimCell* cell, double dt,
                              const ArcheChemParams* params,
                              const ArcheChemShielding* shield,
                              const ArchePrimTable* tbl,
                              ArcheChemFullRates* out) {
  if (!cell || !params || !shield || !tbl) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::ChemFullRates r = arche::chem_full_step_prim(
        *reinterpret_cast<arche::PrimCell*>(cell), dt, to_cpp(*params),
        to_cpp(*shield), *reinterpret_cast<const arche::PrimTable*>(tbl));
    if (out) from_cpp(r, *out);
  });
}
int arche_chem_full_step_metal(ArcheMetalCell* cell, double dt,
                               const ArcheChemParams* params,
                               const ArcheChemShielding* shield,
                               const ArcheMetalTable* tbl,
                               ArcheChemFullRates* out) {
  if (!cell || !params || !shield || !tbl) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::ChemFullRates r = arche::chem_full_step_metal(
        *reinterpret_cast<arche::MetalCell*>(cell), dt, to_cpp(*params),
        to_cpp(*shield), *reinterpret_cast<const arche::MetalTable*>(tbl));
    if (out) from_cpp(r, *out);
  });
}

// ── Runtime model dispatch ──────────────────────────────────────────────────
// ArcheCell/ArcheTable map 1:1 onto arche::Cell/arche::Table (the C++ tagged
// dispatch handles); reinterpret the opaque pointers and delegate.
ArcheCell* arche_cell_create(ArcheModel model) {
  arche::Model m =
      (model == ARCHE_MODEL_METAL) ? arche::Model::Metal : arche::Model::Prim;
  return reinterpret_cast<ArcheCell*>(arche::cell_create(m));
}
void arche_cell_free(ArcheCell* cell) {
  arche::cell_destroy(reinterpret_cast<arche::Cell*>(cell));
}
ArcheTable* arche_table_load(ArcheModel model, const char* h5_path) {
  if (!h5_path) {
    set_last_error("arche_table_load: h5_path is NULL");
    return nullptr;
  }
  arche::Model m =
      (model == ARCHE_MODEL_METAL) ? arche::Model::Metal : arche::Model::Prim;
  ArcheTable* out = nullptr;
  guarded([&] {
    out = reinterpret_cast<ArcheTable*>(arche::load_table(m, h5_path));
  });
  return out;
}
void arche_table_free(ArcheTable* tbl) {
  arche::table_destroy(reinterpret_cast<arche::Table*>(tbl));
}

ArcheModel arche_cell_model(const ArcheCell* cell) {
  return arche::cell_model(*reinterpret_cast<const arche::Cell*>(cell)) ==
                 arche::Model::Metal
             ? ARCHE_MODEL_METAL
             : ARCHE_MODEL_PRIM;
}
int arche_cell_nsp(const ArcheCell* cell) {
  return arche::cell_n_sp(*reinterpret_cast<const arche::Cell*>(cell));
}
double* arche_cell_y(ArcheCell* cell) {
  return arche::cell_y(*reinterpret_cast<arche::Cell*>(cell));
}
void arche_cell_set_scalars(ArcheCell* cell, double nH, double T_K, double mu,
                            double gamma) {
  arche::Cell& c = *reinterpret_cast<arche::Cell*>(cell);
  arche::cell_nH(c) = nH;
  arche::cell_T_K(c) = T_K;
  arche::cell_mu(c) = mu;
  arche::cell_gamma(c) = gamma;
}
void arche_cell_get_scalars(const ArcheCell* cell, double* nH, double* T_K,
                            double* mu, double* gamma) {
  // cell_* accessors are non-const refs; cast away constness for read-only use.
  arche::Cell& c =
      *const_cast<arche::Cell*>(reinterpret_cast<const arche::Cell*>(cell));
  if (nH) *nH = arche::cell_nH(c);
  if (T_K) *T_K = arche::cell_T_K(c);
  if (mu) *mu = arche::cell_mu(c);
  if (gamma) *gamma = arche::cell_gamma(c);
}
int arche_chem_full_step(ArcheCell* cell, double dt,
                         const ArcheChemParams* params,
                         const ArcheChemShielding* shield,
                         const ArcheTable* tbl, ArcheChemFullRates* out) {
  if (!cell || !params || !shield || !tbl) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::ChemFullRates r = arche::chem_full_step(
        *reinterpret_cast<arche::Cell*>(cell), dt, to_cpp(*params),
        to_cpp(*shield), *reinterpret_cast<const arche::Table*>(tbl));
    if (out) from_cpp(r, *out);
  });
}

// ── Registry-backed, name-selected models ───────────────────────────────────
// ArcheModelRuntime/ArcheModelCell map 1:1 onto arche::ModelRuntime/ModelCell;
// reinterpret the opaque pointers and delegate to the C++ facade.
ArcheModelRuntime* arche_model_create(const char* name, const char* h5_path) {
  if (!name || !h5_path) {
    set_last_error("arche_model_create: name or h5_path is NULL");
    return nullptr;
  }
  ArcheModelRuntime* out = nullptr;
  guarded([&] {
    out = reinterpret_cast<ArcheModelRuntime*>(
        arche::model_create(name, h5_path));
  });
  return out;
}
void arche_model_destroy(ArcheModelRuntime* model) {
  arche::model_destroy(reinterpret_cast<arche::ModelRuntime*>(model));
}
int arche_model_n_species(const ArcheModelRuntime* model) {
  if (!model) return -1;
  return arche::model_n_species(
      *reinterpret_cast<const arche::ModelRuntime*>(model));
}
const char* const* arche_model_species(const ArcheModelRuntime* model) {
  if (!model) return nullptr;
  return arche::model_species(
      *reinterpret_cast<const arche::ModelRuntime*>(model));
}
const char* arche_model_name(const ArcheModelRuntime* model) {
  if (!model) return nullptr;
  return arche::model_name(
      *reinterpret_cast<const arche::ModelRuntime*>(model));
}
int arche_model_count(void) { return arche::model_count(); }
const char* arche_model_registry_name(int i) {
  return arche::model_registry_name(i);
}
ArcheModelCell* arche_model_cell_create(const ArcheModelRuntime* model) {
  if (!model) {
    set_last_error("arche_model_cell_create: model is NULL");
    return nullptr;
  }
  ArcheModelCell* out = nullptr;
  guarded([&] {
    out = reinterpret_cast<ArcheModelCell*>(arche::model_cell_create(
        *reinterpret_cast<const arche::ModelRuntime*>(model)));
  });
  return out;
}
void arche_model_cell_free(ArcheModelCell* cell) {
  arche::model_cell_destroy(reinterpret_cast<arche::ModelCell*>(cell));
}
double* arche_model_cell_y(ArcheModelCell* cell) {
  if (!cell) return nullptr;
  return arche::model_cell_y(*reinterpret_cast<arche::ModelCell*>(cell));
}
void arche_model_cell_set_scalars(ArcheModelCell* cell, double nH, double T_K,
                                  double mu, double gamma) {
  if (!cell) return;
  arche::ModelCell& c = *reinterpret_cast<arche::ModelCell*>(cell);
  arche::model_cell_nH(c) = nH;
  arche::model_cell_T_K(c) = T_K;
  arche::model_cell_mu(c) = mu;
  arche::model_cell_gamma(c) = gamma;
}
void arche_model_cell_get_scalars(const ArcheModelCell* cell, double* nH,
                                  double* T_K, double* mu, double* gamma) {
  if (!cell) return;
  arche::ModelCell& c = *const_cast<arche::ModelCell*>(
      reinterpret_cast<const arche::ModelCell*>(cell));
  if (nH) *nH = arche::model_cell_nH(c);
  if (T_K) *T_K = arche::model_cell_T_K(c);
  if (mu) *mu = arche::model_cell_mu(c);
  if (gamma) *gamma = arche::model_cell_gamma(c);
}
void arche_model_cell_reset(ArcheModelCell* cell) {
  if (!cell) return;
  arche::model_cell_reset(*reinterpret_cast<arche::ModelCell*>(cell));
}
int arche_model_cell_matches(const ArcheModelRuntime* model,
                             const ArcheModelCell* cell) {
  if (!model || !cell) return 0;
  return arche::model_cell_matches(
             *reinterpret_cast<const arche::ModelRuntime*>(model),
             *reinterpret_cast<const arche::ModelCell*>(cell))
             ? 1
             : 0;
}
double arche_model_mu_from_y(const ArcheModelCell* cell) {
  if (!cell) return std::numeric_limits<double>::quiet_NaN();
  return arche::model_mu_from_y(
      *reinterpret_cast<const arche::ModelCell*>(cell));
}
double arche_model_gamma_from_y(const ArcheModelCell* cell, double T_K) {
  if (!cell) return std::numeric_limits<double>::quiet_NaN();
  return arche::model_gamma_from_y(
      *reinterpret_cast<const arche::ModelCell*>(cell), T_K);
}
double arche_model_T_from_e(const ArcheModelCell* cell, double e_cgs) {
  if (!cell) return std::numeric_limits<double>::quiet_NaN();
  return arche::model_T_from_e(*reinterpret_cast<const arche::ModelCell*>(cell),
                               e_cgs);
}
double arche_model_e_from_T(const ArcheModelCell* cell, double T_K) {
  if (!cell) return std::numeric_limits<double>::quiet_NaN();
  return arche::model_e_from_T(*reinterpret_cast<const arche::ModelCell*>(cell),
                               T_K);
}
double arche_model_mass_per_h(const ArcheModelCell* cell, int mass_per_h) {
  arche::MassPerH m;
  if (!cell || !mass_per_h_from_c(mass_per_h, m))
    return std::numeric_limits<double>::quiet_NaN();
  return arche::model_mass_per_h(
      *reinterpret_cast<const arche::ModelCell*>(cell), m);
}
double arche_model_mu_from_y_mass_per_h(const ArcheModelCell* cell,
                                        int mass_per_h) {
  arche::MassPerH m;
  if (!cell || !mass_per_h_from_c(mass_per_h, m))
    return std::numeric_limits<double>::quiet_NaN();
  return arche::model_mu_from_y(
      *reinterpret_cast<const arche::ModelCell*>(cell), m);
}
double arche_model_gamma_from_y_mass_per_h(const ArcheModelCell* cell,
                                           double T_K, int mass_per_h) {
  arche::MassPerH m;
  if (!cell || !mass_per_h_from_c(mass_per_h, m))
    return std::numeric_limits<double>::quiet_NaN();
  return arche::model_gamma_from_y(
      *reinterpret_cast<const arche::ModelCell*>(cell), T_K, m);
}
double arche_model_T_from_e_mass_per_h(const ArcheModelCell* cell,
                                       double e_cgs, int mass_per_h) {
  arche::MassPerH m;
  if (!cell || !mass_per_h_from_c(mass_per_h, m))
    return std::numeric_limits<double>::quiet_NaN();
  return arche::model_T_from_e(*reinterpret_cast<const arche::ModelCell*>(cell),
                               e_cgs, m);
}
double arche_model_e_from_T_mass_per_h(const ArcheModelCell* cell, double T_K,
                                       int mass_per_h) {
  arche::MassPerH m;
  if (!cell || !mass_per_h_from_c(mass_per_h, m))
    return std::numeric_limits<double>::quiet_NaN();
  return arche::model_e_from_T(*reinterpret_cast<const arche::ModelCell*>(cell),
                               T_K, m);
}
ArcheMagneticDiffusivities arche_model_resistivity(const ArcheModelCell* cell,
                                                   double T_K, double B_G) {
  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  if (!cell) return ArcheMagneticDiffusivities{kNaN, kNaN, kNaN};
  const arche::MagneticDiffusivities d = arche::model_resistivity(
      *reinterpret_cast<const arche::ModelCell*>(cell), T_K, B_G);
  return ArcheMagneticDiffusivities{d.eta_O, d.eta_A, d.eta_H};
}
int arche_model_step(const ArcheModelRuntime* model, ArcheModelCell* cell,
                     double dt, const ArcheChemParams* params,
                     const ArcheChemShielding* shield,
                     ArcheChemFullRates* out) {
  if (!model || !cell || !params || !shield) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::ChemFullRates r =
        arche::model_step(*reinterpret_cast<const arche::ModelRuntime*>(model),
                          *reinterpret_cast<arche::ModelCell*>(cell), dt,
                          to_cpp(*params), to_cpp(*shield));
    if (out) from_cpp(r, *out);
  });
}

static_assert(ARCHE_N_ELEMENT_TOTALS == arche::kNumElementTotals,
              "ARCHE_N_ELEMENT_TOTALS must equal arche::kNumElementTotals");

int arche_model_cell_element_totals(const ArcheModelRuntime* model,
                                    const ArcheModelCell* cell, double* totals) {
  if (!model || !cell || !totals) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::model_cell_element_totals(
        *reinterpret_cast<const arche::ModelRuntime*>(model),
        *reinterpret_cast<const arche::ModelCell*>(cell), totals);
  });
}
int arche_model_cell_set_y_float(const ArcheModelRuntime* model,
                                 ArcheModelCell* cell, const float* y,
                                 const float* totals) {
  if (!model || !cell || !y || !totals) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::model_cell_set_y_float(
        *reinterpret_cast<const arche::ModelRuntime*>(model),
        *reinterpret_cast<arche::ModelCell*>(cell), y, totals);
  });
}
int arche_model_cell_get_y_float(const ArcheModelRuntime* model,
                                 const ArcheModelCell* cell, float* y,
                                 float* totals) {
  if (!model || !cell || !y || !totals) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::model_cell_get_y_float(
        *reinterpret_cast<const arche::ModelRuntime*>(model),
        *reinterpret_cast<const arche::ModelCell*>(cell), y, totals);
  });
}

int arche_model_element_totals_f(const ArcheModelRuntime* model, const float* y,
                                 float* totals) {
  if (!model || !y || !totals) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::model_element_totals(
        *reinterpret_cast<const arche::ModelRuntime*>(model), y, totals);
  });
}
int arche_model_element_totals_d(const ArcheModelRuntime* model,
                                 const double* y, double* totals) {
  if (!model || !y || !totals) return ARCHE_ERR_NULL;
  return guarded([&] {
    arche::model_element_totals(
        *reinterpret_cast<const arche::ModelRuntime*>(model), y, totals);
  });
}
int arche_model_step_host_f(const ArcheModelRuntime* model,
                            ArcheModelCell* cell, ArcheHostCellF* host,
                            double dt, const ArcheChemParams* params,
                            const ArcheChemShielding* shield,
                            ArcheChemFullRatesF* out) {
  return step_host<float>(model, cell, host, dt, params, shield, out, true);
}
int arche_model_step_host_d(const ArcheModelRuntime* model,
                            ArcheModelCell* cell, ArcheHostCellD* host,
                            double dt, const ArcheChemParams* params,
                            const ArcheChemShielding* shield,
                            ArcheChemFullRates* out) {
  return step_host<double>(model, cell, host, dt, params, shield, out, false);
}

const char* arche_last_error(void) { return g_last_error.c_str(); }

}  // extern "C"
