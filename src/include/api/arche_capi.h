// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#ifndef SRC_INCLUDE_API_ARCHE_CAPI_H_
#define SRC_INCLUDE_API_ARCHE_CAPI_H_

#include "../core/fast_math.h"
// ---------------------------------------------------------------------------
// arche_capi.h — C ABI for libarche
//
// A thin `extern "C"` skin over the C++ facade (arche_api.h) so the chemistry
// network can be driven from C, Fortran (ISO_C_BINDING), Python (ctypes/cffi),
// etc.  Pure C: this header parses under a C compiler and contains no C++
// types.  Compared to arche_api.h it differs in two ways suited to a stable C
// boundary:
//
//   * Exceptions do not cross the boundary.  Functions that can fail return an
//     int status (ARCHE_OK or an ARCHE_ERR_* code); the human-readable message
//     for the calling thread is available from arche_last_error().
//   * The C++ POD structs are mirrored as plain C structs (same fields) and
//     marshalled by value across the boundary; the sized kernel types stay
//     opaque (handle pointers), exactly as in arche_api.h.
//
// All numeric conventions (units, meaning of each field) match arche_api.h /
// docs/api_reference.md.  Output dataset schema is unrelated (see
// docs/output_schema.md).
// ---------------------------------------------------------------------------

#ifdef __cplusplus
extern "C" {
#endif

// Network sizes (length of the species vector for each model).
#define ARCHE_PRIM_NSP 23
#define ARCHE_METAL_NSP 95

// Status codes returned by fallible functions.
enum {
  ARCHE_OK = 0,
  ARCHE_ERR_INVALID_ARGUMENT = 1,  // std::invalid_argument at the boundary
  ARCHE_ERR_RUNTIME = 2,           // std::runtime_error (e.g. table load)
  ARCHE_ERR_UNKNOWN = 3,           // any other exception
  ARCHE_ERR_NULL = 4               // a required pointer argument was NULL
};

// Integrator outcome codes of ArcheChemFullRates::failure_reason and
// ::last_failure (the numeric values of arche::SolveFailure, core/state.h).
enum {
  ARCHE_SOLVE_NONE = 0,                 // success
  ARCHE_SOLVE_MAX_ITERATIONS = 1,       // Newton iteration limit
  ARCHE_SOLVE_STAGNATION = 2,           // not produced by this version
  ARCHE_SOLVE_NONFINITE = 3,            // NaN/Inf in a residual or update
  ARCHE_SOLVE_SINGULAR_JACOBIAN = 4,    // Newton matrix not factorisable
  ARCHE_SOLVE_LINE_SEARCH = 5,          // damping found no acceptable step
  ARCHE_SOLVE_TEMPERATURE_BRACKET = 6,  // no bracket for the temperature root
  ARCHE_SOLVE_TEMPERATURE_ITERATIONS = 7,  // temperature root iteration limit
  ARCHE_SOLVE_PROJECTION_REJECTED = 8,     // conservation projection declined
  ARCHE_SOLVE_INVARIANTS_UNAVAILABLE = 9,  // table carries no invariant rows,
                                           // so no step can be projected
  ARCHE_SOLVE_OUTPUT_REJECTED = 10,        // local error above tolerance, or
                                           // end state failed validation
  ARCHE_SOLVE_THERMAL_REJECTED = 11,       // not produced by this version
  ARCHE_SOLVE_INTERVAL_BUDGET = 12,        // internal_max_steps exhausted
  ARCHE_SOLVE_NO_PROGRESS = 13,  // shortened below the interval's resolution
                                 // by a rejection other than the local error,
                                 // step too narrow to advance, or dt <= 0
  ARCHE_SOLVE_COUNT = 14         // number of codes
};

// ── Opaque handles ─────────────────────────────────────────────────────────
// Definitions live inside libarche; callers only hold/pass the pointers.
typedef struct ArchePrimCell ArchePrimCell;      // primordial (Nakauchi2019)
typedef struct ArcheMetalCell ArcheMetalCell;    // metal+grain (Nakauchi2021)
typedef struct ArchePrimTable ArchePrimTable;    // primordial reaction table
typedef struct ArcheMetalTable ArcheMetalTable;  // metal+grain reaction table

// ── POD mirror structs (mirror arche::* fields; see arche_api.h/state.h) ────
typedef struct {
  double zeta;         // cosmic-ray ionization rate [s^-1] (pre-attenuated)
  double zeta_X;       // X-ray secondary ionization rate [s^-1]
  double T_rad;        // CMB radiation temperature [K]  (must be finite > 0)
  double T_gr_K;       // grain temperature warm-start [K] (metal; must be >0)
  double Z_metal;      // metallicity [Z_sun] (metal)
  double T_cr_desorp;  // effective CR desorption spike temperature [K]
  double H, H2, He;    // LTE-interpolation abundances (filled by kernel)
  double J_H2, J_H2O, J_tot;  // surface abundances y(H2_p), y(H2O_p), y(H_c)+y(D_c) (filled by kernel; not radiation fields)
  double internal_max_step;   // internal step bound [s]; infinity = none
  // Error control of the integrator (see ChemParams in core/state.h).
  double rtol, atol, rtol_T;   // relative / absolute (per H) / temperature
  int internal_max_steps;      // attempted internal steps per call
  int use_saha;                // 1 = Saha regime above saha_threshold_nH, T >= 2000 K
  double saha_threshold_nH;    // [cm^-3]
  double saha_nonthermal_tol;  // allowed non-thermal shift of y_e (0 = never)
  // Mass per H nucleus m_H (rho = n_H m_H; arche::MassPerH, core/state.h):
  // ARCHE_MASS_PER_H_CONSTANT (default, (1 + 4 * 8.33e-2) m_p) or
  // ARCHE_MASS_PER_H_COMPOSITION (m_p sum_i A_i y_i of the cell's y, A_i the
  // nucleons of species i).  Another value makes the step fail with
  // ARCHE_ERR_INVALID_ARGUMENT.
  int mass_per_h;
  // Time discretisation of the network steps (arche::Integrator, core/state.h):
  // ARCHE_INTEGRATOR_BACKWARD_EULER (default) or ARCHE_INTEGRATOR_BE_BDF2.  Another
  // value makes the step fail with ARCHE_ERR_INVALID_ARGUMENT (offset 156 on the
  // 64-bit ABIs).
  int integrator;
  // Three model choices (core/state.h), each an int holding one of the
  // ARCHE_* values below; arche_chem_params_init() sets the C++ defaults
  // (EmitterField, Mix, Cascade).  TgasField, Tgas and Omukai2000, the
  // defaults before, leave every result as before the fields existed.  Another
  // value makes the step fail with
  // ARCHE_ERR_INVALID_ARGUMENT for every model.  h2heat_ncr = Cascade uses the
  // default sub-options (ChemParams::h2heat_cascade is not mirrored).
  // Appended after integrator, so no earlier offset moves; the struct grows
  // from 160 to 176 bytes on the 64-bit ABIs -- rebuild hosts against this
  // header.
  int grain_balance;        // grain energy balance (arche::GrainBalance)
  int photo_reverse_field;  // field of the photon reverses (arche::PhotoReverseField)
  int h2heat_ncr;           // n_cr of the H2 formation heating (arche::H2HeatNcr)
  // Chemistry integrator (arche::ChemSolver, core/state.h): ARCHE_SOLVER_*.  Offset 172
  // on the 64-bit ABIs, in what was the tail padding after h2heat_ncr.
  int solver;
  double substep_eps;           // per_species_substep: sub-step factor eps [-]
  double substep_max_n_nuclei;  // per_species_substep: backward_euler_adaptive above this rho/m_p [cm^-3]
  // ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED: the call is redone with backward_euler_adaptive when y(H2) or
  // y(e) changed by more than check_dlog_y [dex], y(HD) by more than check_dlog_y_HD
  // [dex], or T by more than check_dlog_T [dex] where the larger of the start and end T
  // is >= check_T_min [K] (finite, >= 0; 0 = everywhere), check_dlog_T_cold [dex] below
  // it; the four bounds finite and > 0.  Offsets 192, 200, 208, 216, 224.
  double check_dlog_y;
  double check_dlog_T;
  double check_T_min;
  double check_dlog_T_cold;
  double check_dlog_y_HD;
  // Gas continuum emission and depth (arche::ContEmission): ARCHE_CONT_EMISSION_MODEL_DEFAULT
  // (the default of arche_chem_params_init: ABUNDANCES_TAU on the primordial cell,
  // LTE_TABLE on the metal cell), LTE_TABLE, ABUNDANCES or ABUNDANCES_TAU. Another
  // value, or ABUNDANCES on the metal cell, makes the step fail with
  // ARCHE_ERR_INVALID_ARGUMENT. A host that fills the struct without
  // arche_chem_params_init and leaves the field 0 gets LTE_TABLE.  Offset 232.
  int cont_emission;
  // Continuum escape fraction (arche::ContEscape): ARCHE_CONT_ESCAPE_MODEL_DEFAULT (the
  // default of arche_chem_params_init: SMOOTH for primordial and metal ABUNDANCES_TAU,
  // STEP for metal LTE_TABLE), ARCHE_CONT_ESCAPE_STEP or ARCHE_CONT_ESCAPE_SMOOTH.
  // Unknown values and SMOOTH with metal LTE_TABLE give ARCHE_ERR_INVALID_ARGUMENT.
  // A host that fills the struct without arche_chem_params_init and leaves the field 0 gets STEP.
  // Offset 236.
  int cont_escape;
  // Lyman-Werner cross-shielding (arche::LwCrossShield): ARCHE_LW_CROSS_SHIELD_WG11
  // (default; H I shields H2 and HD, H2 shields HD, Wolcott-Green & Haiman 2011) or
  // ARCHE_LW_CROSS_SHIELD_NONE. Another value makes the step fail with
  // ARCHE_ERR_INVALID_ARGUMENT. Offset 240.
  int lw_cross_shield;
  // Entrance levels of the case-B photon reverse (arche::PhotoReverseLevels):
  // ARCHE_PHOTO_REVERSE_LEVELS_POPULATIONS (default; weighted by the H(n)
  // populations of the local excitation solve) or ARCHE_PHOTO_REVERSE_LEVELS_LTE
  // (the coefficients before the field). Another value makes the step fail with
  // ARCHE_ERR_INVALID_ARGUMENT. Offset 244.
  int photo_reverse_levels;
  // HD line cooling coefficient (arche::HdCooling): ARCHE_HD_COOLING_NCR (the default of
  // arche_chem_params_init; between the low-density and LTE limits) or
  // ARCHE_HD_COOLING_LIPOVKA2005 (Lipovka et al. 2005 eq. 4 at every T, the coefficient
  // before the field). Another value makes the step fail with
  // ARCHE_ERR_INVALID_ARGUMENT. A zero-initialized struct selects LIPOVKA2005.
  // Offset 248 on 64-bit ABIs.
  int hd_cooling;
  // Rate coefficient of D+ + H2 -> H+ + HD (arche::DplusH2Rate): ARCHE_DPLUS_H2_RATE_GA08
  // (0, the default of arche_chem_params_init: the Glover & Abel 2008 No. 39 fit, the rate
  // before the field), _CONSTANT (1.6e-9 cm^3 s^-1), _LANGEVIN (2.1e-9) or _FAURE2024
  // (1.5e-9). Another value makes the step fail with ARCHE_ERR_INVALID_ARGUMENT. A host
  // that uses zero-initialized storage selects GA08. Offset 252 on 64-bit ABIs.
  int dplus_h2_rate;
} ArcheChemParams;

// Values of ArcheChemParams::mass_per_h (= arche::MassPerH).
enum { ARCHE_MASS_PER_H_CONSTANT = 0, ARCHE_MASS_PER_H_COMPOSITION = 1 };
// Values of ArcheChemParams::integrator (= arche::Integrator).
enum { ARCHE_INTEGRATOR_BACKWARD_EULER = 0, ARCHE_INTEGRATOR_BE_BDF2 = 1 };
// Values of ArcheChemParams::solver (= arche::ChemSolver; 1 is not used) and
// cont_emission (= arche::ContEmission). Another value makes the step fail with
// ARCHE_ERR_INVALID_ARGUMENT.
enum {
  ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE = 0,
  ARCHE_SOLVER_PER_SPECIES_SUBSTEP = 2,
  ARCHE_SOLVER_ROSENBROCK_RODAS3 = 3,
  ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED = 4
};
enum {
  ARCHE_CONT_EMISSION_LTE_TABLE = 0,
  ARCHE_CONT_EMISSION_ABUNDANCES = 1,
  ARCHE_CONT_EMISSION_MODEL_DEFAULT = 2,
  ARCHE_CONT_EMISSION_ABUNDANCES_TAU = 3
};
// Values of ArcheChemParams::cont_escape (= arche::ContEscape).
enum {
  ARCHE_CONT_ESCAPE_STEP = 0,
  ARCHE_CONT_ESCAPE_SMOOTH = 1,
  ARCHE_CONT_ESCAPE_MODEL_DEFAULT = 2
};
// Values of ArcheChemParams::lw_cross_shield (= arche::LwCrossShield).
enum { ARCHE_LW_CROSS_SHIELD_NONE = 0, ARCHE_LW_CROSS_SHIELD_WG11 = 1 };
// Values of ArcheChemParams::photo_reverse_levels (= arche::PhotoReverseLevels).
enum { ARCHE_PHOTO_REVERSE_LEVELS_LTE = 0, ARCHE_PHOTO_REVERSE_LEVELS_POPULATIONS = 1 };
// Values of ArcheChemParams::hd_cooling (= arche::HdCooling).
enum { ARCHE_HD_COOLING_LIPOVKA2005 = 0, ARCHE_HD_COOLING_NCR = 1 };
// Values of ArcheChemParams::dplus_h2_rate (= arche::DplusH2Rate).
enum {
  ARCHE_DPLUS_H2_RATE_GA08 = 0,
  ARCHE_DPLUS_H2_RATE_CONSTANT = 1,
  ARCHE_DPLUS_H2_RATE_LANGEVIN = 2,
  ARCHE_DPLUS_H2_RATE_FAURE2024 = 3
};

// Values of ArcheChemParams::grain_balance (= arche::GrainBalance).
enum {
  ARCHE_GRAIN_BALANCE_TGAS_FIELD = 0,  // the default before EMITTER_FIELD
  // ARCHE_GRAIN_BALANCE_OMUKAI2005 = 1,  // omukai2005 disabled; 1 is refused
  ARCHE_GRAIN_BALANCE_EMITTER_FIELD = 2  // default
};

// Values of ArcheChemParams::photo_reverse_field (= arche::PhotoReverseField).
enum {
  ARCHE_PHOTO_REVERSE_FIELD_TGAS = 0,  // the default before MIX
  ARCHE_PHOTO_REVERSE_FIELD_MIX = 1    // default
};

// Values of ArcheChemParams::h2heat_ncr (= arche::H2HeatNcr).
enum {
  ARCHE_H2HEAT_NCR_OMUKAI2000 = 0,  // the default before CASCADE
  ARCHE_H2HEAT_NCR_LIQUE2015 = 1,
  ARCHE_H2HEAT_NCR_LIQUE2015_EXTRAP = 2,
  ARCHE_H2HEAT_NCR_LIQUE2015_L20 = 3,
  ARCHE_H2HEAT_NCR_CASCADE = 4  // default
};

typedef struct {
  double zeta;                // effective CR ionization rate [s^-1]
  double Nc_H, Nc_H2, Nc_HD;  // one-sided column densities [cm^-2]
  double cnt_column;  // one-sided continuum column rho*L [g cm^-2] (0 = thin)
  double J_LW21;      // Lyman-Werner intensity [10^-21 erg/s/cm^2/Hz/sr]
  double Nc_CO, Nc_OH, Nc_H2O, Nc_CII, Nc_CI, Nc_OI;  // one-sided, [cm^-2]
  double zeta_X;  // X-ray HI primary photoionization rate [s^-1]
  double E_X_eV;  // representative X-ray photon energy [eV]
  // H- photodetachment rate relative to a spectrum flat in J_nu from 0.74 to
  // 13.6 eV at the same J_LW21 (ChemShielding::Hm_photodetach, core/state.h):
  // k_H- = 1.1e-10 J_LW21 Hm_photodetach [s^-1]; arche_chem_shielding_init()
  // sets the default 1.  Appended after E_X_eV (append-only tail).  ABI-BREAKING:
  // the struct grew by one double -- rebuild header and library together.
  double Hm_photodetach;
} ArcheChemShielding;

typedef struct {
  // Thermal fields are interval means; opacity/grain temperature are final values.
  double Lambda_net, Lambda_line, Lambda_cnt, Lambda_chem;  // aggregate cooling
  double Gamma_CR, Gamma_X;                                 // heating
  double Lambda_H2, Lambda_HD, Lambda_Lya;                  // per-line
  double Lambda_CO, Lambda_OH, Lambda_H2O;                  // per-line (metal)
  double Lambda_CII, Lambda_CI, Lambda_OI;                  // per-line (metal)
  double Lambda_gr, Lambda_gas;                             // continuum split
  double k_gas, k_gr;                                       // opacities
  double tau_cnt, esc_cnt;  // continuum depth and escape fraction (end state)
  double T_gr_K;            // solved grain temp
  int solver_failed;        // 0 = ok, 1 = failed
  // 1 = every accepted internal step was projected onto the element and charge
  // invariants (5 / 5 / 9 / 11 rows for the four shipped networks); 0 = the
  // interval failed (solver_failed = 1).
  int conservation_projected;
  int failure_reason;  // ARCHE_SOLVE_* code (ARCHE_SOLVE_NONE = success)
  int newton_iterations, temperature_iterations;
  double residual_norm, update_norm, temperature_norm;
  int attempted_substeps, accepted_substeps, rejected_substeps, newton_total;
  int last_failure;  // ARCHE_SOLVE_* code of the last rejected attempt
  double completed_time, internal_step, residual_absolute,
      projection_max_relative;
  double saha_nonthermal_shift;  // -1 when not evaluated
  // Net charge of the input relative to the charge carried, and 1 when the input
  // was neutralised before the first internal step (SolveStatus, core/state.h).
  double input_charge_imbalance;
  int input_neutralized;
  // Rejected attempts of the call by cause (index = ARCHE_SOLVE_* code), and the
  // attempts rejected for last_failure in a row since the last accepted step with
  // the width [s] of the first of them (SolveStatus, core/state.h).
  int rejections_by_reason[ARCHE_SOLVE_COUNT];
  int last_failure_run;
  double last_failure_run_h;
  // ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED: 1 when the call was redone with backward_euler_adaptive (check
  // refused it or the one step failed); check_fallbacks_failed: 1 when the cause was a
  // failure of the one step.  The other counters of such a call are those of the redo
  // alone; the discarded one step is not counted.
  int check_fallbacks;
  int check_fallbacks_failed;
} ArcheChemFullRates;

// ── Struct initialisers ─────────────────────────────────────────────────────
// Set every field to the library default (matching the C++ defaults declared
// in core/state.h).  Plain zero-initialisation (`= {0}`) is NOT equivalent:
// the defaults include E_X_eV = 300,
// T_cr_desorp = 70, and T_rad = NaN (a sentinel that forces the caller to set
// it).  Call the initialiser first, then overwrite the fields you use.
void arche_chem_params_init(ArcheChemParams* params);
void arche_chem_shielding_init(ArcheChemShielding* shield);

// Per-cell state the caller fills each step (mirrors arche::ChemState<N_sp>).
typedef struct {
  double y[ARCHE_PRIM_NSP];  // species abundances (relative to nH)
  double nH, T_K, mu, gamma;
} ArchePrimState;

typedef struct {
  double y[ARCHE_METAL_NSP];
  double nH, T_K, mu, gamma;
} ArcheMetalState;

// ── Cell lifecycle ─────────────────────────────────────────────────────────
// create returns NULL on allocation failure. Cells are NOT thread-safe (one
// per thread); tables are read-only and shareable.
ArchePrimCell* arche_prim_cell_create(void);
void arche_prim_cell_free(ArchePrimCell* cell);
ArcheMetalCell* arche_metal_cell_create(void);
void arche_metal_cell_free(ArcheMetalCell* cell);

// ── Per-cell state (copy in / copy out) ────────────────────────────────────
void arche_prim_cell_set_state(ArchePrimCell* cell, const ArchePrimState* st);
void arche_prim_cell_get_state(const ArchePrimCell* cell, ArchePrimState* st);
void arche_metal_cell_set_state(ArcheMetalCell* cell,
                                const ArcheMetalState* st);
void arche_metal_cell_get_state(const ArcheMetalCell* cell,
                                ArcheMetalState* st);

// ── Table loaders (return NULL on failure; see arche_last_error) ───────────
ArchePrimTable* arche_prim_table_load(const char* h5_path);
void arche_prim_table_free(ArchePrimTable* tbl);
ArcheMetalTable* arche_metal_table_load(const char* h5_path);
void arche_metal_table_free(ArcheMetalTable* tbl);

// ── Stepping (returns ARCHE_OK or an ARCHE_ERR_* code) ─────────────────────
// On success the full cooling/heating breakdown is written to *out (out may be
// NULL to discard it). A solver failure is reported via out->solver_failed = 1
// with a return of ARCHE_OK (it is a numerical outcome, not a boundary error).
int arche_chem_full_step_prim(ArchePrimCell* cell, double dt,
                              const ArcheChemParams* params,
                              const ArcheChemShielding* shield,
                              const ArchePrimTable* tbl,
                              ArcheChemFullRates* out);
int arche_chem_full_step_metal(ArcheMetalCell* cell, double dt,
                               const ArcheChemParams* params,
                               const ArcheChemShielding* shield,
                               const ArcheMetalTable* tbl,
                               ArcheChemFullRates* out);

// ── Runtime model dispatch ──────────────────────────────────────────────────
// C view of the C++ runtime-dispatch layer: choose the model at runtime, then
// drive it through one set of calls. The species-vector length differs by
// model (Prim = ARCHE_PRIM_NSP, Metal = ARCHE_METAL_NSP), so the unified cell
// exposes y as a pointer of length arche_cell_nsp().
typedef enum { ARCHE_MODEL_PRIM = 0, ARCHE_MODEL_METAL = 1 } ArcheModel;

typedef struct ArcheCell ArcheCell;    // tagged opaque cell
typedef struct ArcheTable ArcheTable;  // tagged opaque table

ArcheCell* arche_cell_create(ArcheModel model);
void arche_cell_free(ArcheCell* cell);
ArcheTable* arche_table_load(ArcheModel model,
                             const char* h5_path);  // NULL on err
void arche_table_free(ArcheTable* tbl);

ArcheModel arche_cell_model(const ArcheCell* cell);
int arche_cell_nsp(
    const ArcheCell* cell);  // species-vector length for this model

// Mutable pointer to the cell's species vector (length arche_cell_nsp()).
double* arche_cell_y(ArcheCell* cell);
void arche_cell_set_scalars(ArcheCell* cell, double nH, double T_K, double mu,
                            double gamma);
void arche_cell_get_scalars(const ArcheCell* cell, double* nH, double* T_K,
                            double* mu, double* gamma);

// Dispatches on the cell's model (cell and table models must match, else
// ARCHE_ERR_INVALID_ARGUMENT). Returns ARCHE_OK or an ARCHE_ERR_* code.
int arche_chem_full_step(ArcheCell* cell, double dt,
                         const ArcheChemParams* params,
                         const ArcheChemShielding* shield,
                         const ArcheTable* tbl, ArcheChemFullRates* out);

// ── Registry-backed, name-selected models (species metadata) ────────────────
// Choose a model by name at runtime and read its species count and host-facing
// species names, so a caller can map its own columns without knowing the
// compile-time species count.  Purely additive over the per-model and
// ArcheModel-enum entry points above.  A model handle owns its reaction table;
// cells are created from it.  The species-vector length is
// arche_model_n_species().
typedef struct ArcheModelRuntime ArcheModelRuntime;  // named model + its table
typedef struct ArcheModelCell ArcheModelCell;        // one cell of that model

// create returns NULL on unknown name or table-load failure (arche_last_error).
ArcheModelRuntime* arche_model_create(const char* name, const char* h5_path);
void arche_model_destroy(ArcheModelRuntime* model);

// Species metadata. n_species returns -1, the pointer getters NULL, if model
// is NULL. arche_model_species returns an array of n_species C strings.
int arche_model_n_species(const ArcheModelRuntime* model);
const char* const* arche_model_species(const ArcheModelRuntime* model);
const char* arche_model_name(const ArcheModelRuntime* model);

// Registry introspection: number of registered models and their names.
int arche_model_count(void);
const char* arche_model_registry_name(int i);  // NULL if i out of range

// Per-cell lifecycle + state. arche_model_cell_y returns a mutable pointer to
// the species vector (length arche_model_n_species()).
ArcheModelCell* arche_model_cell_create(const ArcheModelRuntime* model);
void arche_model_cell_free(ArcheModelCell* cell);
double* arche_model_cell_y(ArcheModelCell* cell);
void arche_model_cell_set_scalars(ArcheModelCell* cell, double nH, double T_K,
                                  double mu, double gamma);
void arche_model_cell_get_scalars(const ArcheModelCell* cell, double* nH,
                                  double* T_K, double* mu, double* gamma);

// Reset only integration history; visible state is unchanged. No-op on NULL.
void arche_model_cell_reset(ArcheModelCell* cell);

// 1 if cell was created from a runtime of the same model as model, 0 otherwise
// (also for a NULL pointer); arche_api.h, model_cell_matches.
int arche_model_cell_matches(const ArcheModelRuntime* model,
                             const ArcheModelCell* cell);

// Read-only thermodynamic maps over the current composition. mu is in proton-
// mass units, gamma is dimensionless, T_K is [K], and e_cgs is [erg g^-1].
// Each query returns a quiet NaN when cell is NULL. T_from_e also propagates a
// NaN e_cgs input. gamma_from_y and e_from_T return quiet NaN unless T_K is
// positive and finite. e_from_T is the specific internal energy of the kernel's
// energy equation, the integral of the heat capacity of gamma from T = 0; it is
// not k_B T / ((gamma - 1) mu m_p) (see arche_api.h, model_e_from_T). e(T) is
// monotone over the search bracket, so T_from_e returns the unique root of
// e_from_T(T) = e_cgs; see arche_api.h for the bracket and its measured accuracy.
double arche_model_mu_from_y(const ArcheModelCell* cell);
double arche_model_gamma_from_y(const ArcheModelCell* cell, double T_K);
double arche_model_T_from_e(const ArcheModelCell* cell, double e_cgs);
double arche_model_e_from_T(const ArcheModelCell* cell, double T_K);

// The same maps for a choice of the mass per H nucleus (ARCHE_MASS_PER_H_*; pass
// the ArcheChemParams::mass_per_h of the steps).  The four functions above are
// these with ARCHE_MASS_PER_H_CONSTANT.  arche_model_mass_per_h returns m_H / m_p
// (rho = n_H m_p arche_model_mass_per_h).  A quiet NaN when cell is NULL or
// mass_per_h is not an ARCHE_MASS_PER_H_* value (the message is then in
// arche_last_error), and, for ARCHE_MASS_PER_H_COMPOSITION, when the cell's
// sum_i A_i y_i is not finite and positive (the cell arche_model_step rejects).
// A host converts n_H = rho / (m_p arche_model_mass_per_h(cell, mass_per_h)) with
// the y it passes to the step, before the step.
double arche_model_mass_per_h(const ArcheModelCell* cell, int mass_per_h);
double arche_model_mu_from_y_mass_per_h(const ArcheModelCell* cell,
                                        int mass_per_h);
double arche_model_gamma_from_y_mass_per_h(const ArcheModelCell* cell,
                                           double T_K, int mass_per_h);
double arche_model_T_from_e_mass_per_h(const ArcheModelCell* cell,
                                       double e_cgs, int mass_per_h);
double arche_model_e_from_T_mass_per_h(const ArcheModelCell* cell, double T_K,
                                       int mass_per_h);

// Ohmic, ambipolar and Hall magnetic diffusivities [cm^2 s^-1] at T_K [K] and
// field strength B_G [G] (arche::model_resistivity).  eta_H is signed.  All
// fields are quiet NaN when cell is NULL.  eta_H is the last field, so the
// struct grew from 16 to 24 bytes: rebuild header and library together.
typedef struct {
  double eta_O;
  double eta_A;
  double eta_H;
} ArcheMagneticDiffusivities;
ArcheMagneticDiffusivities arche_model_resistivity(const ArcheModelCell* cell,
                                                   double T_K, double B_G);

// Advance one cell by dt. Returns ARCHE_OK or an ARCHE_ERR_* code; on success
// the cooling/heating breakdown is written to *out (out may be NULL).  The
// cell must have been created from the same model (else
// ARCHE_ERR_INVALID_ARGUMENT).
int arche_model_step(const ArcheModelRuntime* model, ArcheModelCell* cell,
                     double dt, const ArcheChemParams* params,
                     const ArcheChemShielding* shield, ArcheChemFullRates* out);

// Abundances stored in single precision (optional; arche_api.h,
// model_cell_set_y_float).  The host keeps, next to y and also in float, the
// element totals of each cell: ARCHE_N_ELEMENT_TOTALS values per H nucleus, in
// the order H, He, D, Li, C, O, K, Na, Mg, number of grains (0 for an element
// the model does not carry); arche_model_cell_get_y_float gives them for the
// initial double y.  arche_model_cell_set_y_float sets the cell's y from
// n_species floats, moved onto those totals and onto zero net charge;
// arche_model_cell_get_y_float writes the cell's y rounded to float, the grain
// species scaled by float(Gr_v) / Gr_v first, and its totals after the step,
// rounded to float (the elements come back as the same floats; the number of
// grains falls where grains evaporate).  arche_model_cell_element_totals
// returns the totals of the cell's double y (a query).  Each returns ARCHE_OK,
// ARCHE_ERR_NULL for a NULL pointer, or ARCHE_ERR_INVALID_ARGUMENT (set_y_float:
// a y or total negative or not finite, a positive total of which y holds none,
// or y and totals that do not describe the same gas; the cell is then
// unchanged; also for a cell not created from model).
#define ARCHE_N_ELEMENT_TOTALS 10
int arche_model_cell_element_totals(const ArcheModelRuntime* model,
                                    const ArcheModelCell* cell, double* totals);
int arche_model_cell_set_y_float(const ArcheModelRuntime* model,
                                 ArcheModelCell* cell, const float* y,
                                 const float* totals);
int arche_model_cell_get_y_float(const ArcheModelRuntime* model,
                                 const ArcheModelCell* cell, float* y,
                                 float* totals);

// Fluid cells in the host's floating-point type (optional; arche_api.h,
// HostCell).  ArcheHostCellF / ArcheHostCellD carry the values of one fluid
// cell in float / double: y (n_species abundances per H nucleus), totals
// (ARCHE_N_ELEMENT_TOTALS element totals; float only, from
// arche_model_element_totals_f of the initial y), nH [cm^-3], T_K [K], and mu,
// gamma written by the step.  arche_model_step_host_f / _d step the registry
// cell `cell` from them (without resetting it) and write y, mu, gamma (and for
// float the totals) back after a step that did not fail; the double version is
// the copy and arche_model_step, bit for bit, the float version sets y through
// arche_model_cell_set_y_float and reads it back through
// arche_model_cell_get_y_float, and returns the rates in float
// (ArcheChemFullRatesF: the members of ArcheChemFullRates, the rates rounded to
// nearest).  dt is double: a float time step converts exactly.  Each returns
// ARCHE_OK, ARCHE_ERR_NULL for a NULL pointer (y, and for float totals,
// included), or ARCHE_ERR_INVALID_ARGUMENT (a cell not created from model, a y
// negative or not finite, and for float the errors of
// arche_model_cell_set_y_float; the host cell and cell are then unchanged); the
// step's own errors are those of arche_model_step.
typedef struct {
  float Lambda_net, Lambda_line, Lambda_cnt, Lambda_chem;
  float Gamma_CR, Gamma_X;
  float Lambda_H2, Lambda_HD, Lambda_Lya;
  float Lambda_CO, Lambda_OH, Lambda_H2O;
  float Lambda_CII, Lambda_CI, Lambda_OI;
  float Lambda_gr, Lambda_gas;
  float k_gas, k_gr;
  float tau_cnt, esc_cnt;
  float T_gr_K;
  int solver_failed;
  int conservation_projected;
  int failure_reason;
  int newton_iterations, temperature_iterations;
  double residual_norm, update_norm, temperature_norm;
  int attempted_substeps, accepted_substeps, rejected_substeps, newton_total;
  int last_failure;
  double completed_time, internal_step, residual_absolute,
      projection_max_relative;
  double saha_nonthermal_shift;
  double input_charge_imbalance;
  int input_neutralized;
  int rejections_by_reason[ARCHE_SOLVE_COUNT];
  int last_failure_run;
  double last_failure_run_h;
  int check_fallbacks;
  int check_fallbacks_failed;
} ArcheChemFullRatesF;
typedef struct ArcheHostCellF {
  float* y;
  float* totals;
  float nH;    /* [cm^-3] */
  float T_K;   /* [K] */
  float mu;    /* written by the step */
  float gamma; /* written by the step */
} ArcheHostCellF;
typedef struct ArcheHostCellD {
  double* y;
  double* totals; /* not used */
  double nH;      /* [cm^-3] */
  double T_K;     /* [K] */
  double mu;      /* written by the step */
  double gamma;   /* written by the step */
} ArcheHostCellD;
int arche_model_element_totals_f(const ArcheModelRuntime* model, const float* y,
                                 float* totals);
int arche_model_element_totals_d(const ArcheModelRuntime* model,
                                 const double* y, double* totals);
int arche_model_step_host_f(const ArcheModelRuntime* model,
                            ArcheModelCell* cell, ArcheHostCellF* host,
                            double dt, const ArcheChemParams* params,
                            const ArcheChemShielding* shield,
                            ArcheChemFullRatesF* out);
int arche_model_step_host_d(const ArcheModelRuntime* model,
                            ArcheModelCell* cell, ArcheHostCellD* host,
                            double dt, const ArcheChemParams* params,
                            const ArcheChemShielding* shield,
                            ArcheChemFullRates* out);

// Human-readable message for the most recent failure on the calling thread
// (empty string if none).
const char* arche_last_error(void);

#ifdef __cplusplus
}  // extern "C"
#endif

#endif  // SRC_INCLUDE_API_ARCHE_CAPI_H_
