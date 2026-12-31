// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// main.cc — one-zone gravitational collapse (zero-metal network)
//
// Single case per run; parameters are read from environment variables:
//   PRIM_ZETA0          — CR ionization rate [s^-1]  (required)
//   PRIM_OUTDIR         — output directory
//                         (optional, default: results/prim/h5)
//   PRIM_FF_RET         — free-fall retardation factor
//                         (optional, default: 1.0)
//   PRIM_FRET_TABLE     — 2-column ASCII file: nH[cm^-3]  f_ret
//                         step-function table.  Rows sorted by ascending nH;
//                         comments with '#' allowed.  If set, PRIM_FF_RET is
//                         ignored.  fret_tag = "-step"
//                         → output: collapse_CR<tag>_fret-step.h5
//   PRIM_FF_GAMMA       — gamma-dependent collapse factor
//                         (flag; set to 1 to enable)
//                         Uses t_eff = t_ff / sqrt(1−f(γ))  (Higuchi+2018
//                         Eq.5-7), γ chosen by PRIM_FF_GAMMA_SOURCE; see
//                         collapse_dynamics.h.  Overrides PRIM_FF_RET and
//                         PRIM_FRET_TABLE.  fret_tag = "-gamma"
//                         → output: collapse_CR<tag>_fret-gamma.h5
//   PRIM_FF_GAMMA_SOURCE — γ passed to f(γ) (optional, case-insensitive):
//                         adiabatic (default) = the adiabatic index of the EOS,
//                         f not limited; effective = dlnP/dlnρ along the
//                         trajectory, f in [0, 0.95], free fall until
//                         γ_eff < 1.  effective without PRIM_FF_GAMMA, or an
//                         unknown name, stops the run before the first step
//                         (exit 1)
//   PRIM_XNH0           — initial H number density [cm^-3]
//                         (optional, default: 0.1)
//   PRIM_OUTPUT_STRIDE  — write every N-th step to HDF5
//                         (optional, default: 10)
//   PRIM_MAX_ITER       — maximum integration steps
//                         (optional, default: 1000000)
//   PRIM_CHEM_TABLE     — path to primordial.h5 chemistry table
//                         (optional, default: compile-time PRIM_CHEM_TABLE)
//   PRIM_JLW21          — Lyman-Werner radiation intensity J_21
//                         [10^-21 erg/s/cm^2/Hz/sr]
//                         (optional, default: 0.0 = no LW field)
//                         Activates H2/HD photodissociation and H-
//                         photodetachment.
//   PRIM_LW_SPECTRUM    — spectral shape below 13.6 eV for the H-
//                         photodetachment (optional, case-insensitive): flat
//                         (default), powerlaw (nu^-1), blackbody (needs
//                         PRIM_LW_TBB [K]).  J_LW21 stays the intensity at
//                         12.4 eV.  An unknown name, blackbody without
//                         PRIM_LW_TBB, or PRIM_LW_TBB without blackbody stops
//                         the run before the first step (exit 1)
//   PRIM_ABUNDANCE_SET  — abundance preset name
//                         (optional, default: solar)
//                         currently supported: solar, default
//   PRIM_YHE            — initial He/H number ratio (optional, default: the
//                         preset's 8.33e-2); a finite value >= 0
//   PRIM_YD             — initial D/H number ratio, D in all its species
//                         (optional, default: the preset's 2.58e-5); a finite
//                         value >= 0 and >= the initial y(HD) (PRIM_YD=0 with
//                         PRIM_YHD=0 runs without deuterium)
//   PRIM_MASS_PER_H     — mass per H nucleus (optional, case-insensitive):
//                         constant (default), composition.  Another name stops
//                         the run before the first step (exit 1)
//   PRIM_H2HEAT_NCR     — critical density of the H2 formation heating
//                         (optional, case-insensitive): cascade (default),
//                         omukai2000 (the default before), lique2015,
//                         lique2015_extrap, lique2015_l20.  Another name stops
//                         the run before the first step (exit 1)
//   PRIM_H2HEAT_CASCADE_{SPLIT, HIGHV, ROT, XROT, LOWT} — sub-options of
//                         PRIM_H2HEAT_NCR=cascade (docs/parameters.md).  An
//                         unknown name, or a non-default value without
//                         PRIM_H2HEAT_NCR=cascade, stops the run before the
//                         first step (exit 1); GRAIN and GRAIN_WEIGHTS are not
//                         read (no grains) and stop the run when set
//
// HDF5 layout for each collapse_CR<tag>[_fret<fr>].h5
// ─────────────────────────────────────────────────────────────────────────────
// docs/output_schema.md is the authoritative reference; the summary below lists
// the entries this file writes directly.
//
//   Attributes (root):
//     description   — human-readable label
//     cr_tag        — CR tag string derived from PRIM_ZETA0
//     zeta0_cgs     — CR ionization rate [s^-1]
//     f_ret         — free-fall retardation factor
//                     (initial value; 1.0 = standard free-fall)
//     f_ret_table   — path to f_ret step-function table file
//                     (absent if not used)
//     ff_collapse_mode — "gamma" when PRIM_FF_GAMMA mode is active
//                     (absent otherwise)
//     mass_per_h — "composition (...)" when PRIM_MASS_PER_H=composition
//     (absent otherwise); ic_y_He — when PRIM_YHE moved He/H off the preset;
//     ic_y_D — when PRIM_YD moved D/H off the preset
//     cont_emission — "abundances_tau" (the default), "abundances" or "lte_table";
//                     always written (files from before the default change have it
//                     only for abundances: absent there = lte_table)
//     cont_escape — "smooth" (the default) or "step" (PRIM_CONT_ESCAPE=step);
//                   always written (files from before the default change have it only
//                   for smooth: absent there = step)
//     h2heat_ncr — "<name> (...)" when PRIM_H2HEAT_NCR is not omukai2000
//     (the default cascade included; absent = omukai2000)
//     h2heat_cascade — the sub-options and the sha256 of the tables when
//     PRIM_H2HEAT_NCR=cascade (absent otherwise)
//     lw_cross_shield — "none" when PRIM_LW_CROSS_SHIELD=none (absent otherwise = wg11)
//     photo_reverse_levels — "lte" when PRIM_PHOTO_REVERSE_LEVELS=lte (absent
//     otherwise = populations)
//     hd_cooling — "ncr" (default) or "lipovka2005" (PRIM_HD_COOLING); always written
//     (absent = a file written before the option, lipovka2005)
//     dplus_h2_rate — "constant", "langevin" or "faure2024" (PRIM_DPLUS_H2_RATE) when
//     it is not ga08 (absent otherwise = ga08)
//     lw_spectrum, Hm_photodetach — the shape and the H- photodetachment
//     factor when PRIM_LW_SPECTRUM is not flat (absent otherwise)
//     ff_gamma_source — "adiabatic" or "effective" (PRIM_FF_GAMMA mode only;
//                     absent in files of earlier versions = adiabatic)
//     ff_gamma_window_dex, ff_gamma_samples_per_window, ff_gamma_f_max,
//     ff_gamma_n_steps, ff_gamma_n_unfilled, ff_gamma_n_free_fall,
//     ff_gamma_free_fall_end_nH, ff_gamma_n_capped, ff_gamma_n_above_4_3,
//     ff_gamma_n_ranges_above_4_3, ff_gamma_ranges_above_4_3,
//     ff_gamma_n_above_4_3_free_fall, ff_gamma_ranges_above_4_3_free_fall,
//     ff_gamma_n_nonfinite_skipped
//                   — γ_eff estimator settings and per-step record
//                     (FfGammaCollapse in collapse_dynamics.h); PRIM_FF_GAMMA
//                     mode with the effective source only
//     network       — "zero_metal N_sp=23 N_react=140"
//     units_density — "cm^-3 (nH)  g/cm^3 (rho)"
//     units_cooling — "erg g^-1 s^-1"
//     units_time    — "s"
//     units_length  — "cm"
//     units_B       — "G"
//
//   Datasets (all 1-D length N_rows, except y):
//     step          (N_rows,)       int32   — physical step number
//                                             (multiple of PRIM_OUTPUT_STRIDE)
//     y             (N_rows, N_sp)  float64 — species abundances
//                                             (number fraction / nH)
//                     attr "species" = "H,H2,e-,H+,H2+,H3+,H-,He,He+,He++,HeH+,
//                                       D,HD,D+,HD+,D-,Li,LiH,Li+,Li-,LiH+,
//                                       Li++,Li+++"
//     nH            (N_rows,)       — H number density [cm^-3]
//     T_K           (N_rows,)       — gas temperature [K]
//     rho           (N_rows,)       — mass density [g cm^-3]
//     Lambda_net    (N_rows,)       — net cooling Λ_line+Λ_cnt+Λ_chem − Γ_CR
//                                     [erg g^-1 s^-1]
//     Lambda_line   (N_rows,)       — total line cooling (H2+HD+Lya)
//     Lambda_cnt    (N_rows,)       — continuum cooling, equal to Lambda_gas
//                                     (no dust in this network)
//     Lambda_chem   (N_rows,)       — chemical (endothermic reaction) cooling
//     Gamma_cmp     (N_rows,)       — compressional heating p/ρ/t_eff
//     Lambda_gas    (N_rows,)       — gas continuum cooling: H and H- free-bound
//                                     and free-free, H2-H2 and H2-He collision-
//                                     induced emission; with PRIM_CONT_EMISSION=
//                                     lte_table from the tabulated mean opacity
//     Lambda_Lya    (N_rows,)       — Lyman-alpha cooling
//     Lambda_H2     (N_rows,)       — H2 line cooling
//     Lambda_HD     (N_rows,)       — HD line cooling
//     Gamma_CR      (N_rows,)       — CR ionization heating
//     t_ff          (N_rows,)       — true free-fall time [s]
//                                     (= t_eff / f_ret)
//     t, t_eff, gamma_eff, f_gamma (N_rows,) — PRIM_FF_GAMMA mode with
//                                     the effective source only:
//                                     elapsed time [s], collapse time t_eff
//                                     [s], γ_eff (NaN before its window
//                                     fills), f used in t_eff (0 – 0.95)
//     t_cool        (N_rows,)       — cooling time e/|Λ_net| [s]
//     t_chem        (N_rows,)       — chemistry time scale [s]
//                                     min_i(y_i/|Δy_i/Δt|)
//     tau_cnt       (N_rows,)       — continuum optical depth
//     lambda_J      (N_rows,)       — Jeans length [cm]
//     M_J           (N_rows,)       — Jeans mass [g], (pi/6) rho lambda_J^3
//                                     (sphere of diameter lambda_J)
//     B_cr          (N_rows,)       — critical magnetic field [G],
//                                     (4 pi G M_J rho / lambda_J)^(1/2)
//     y_plus        (N_rows,)       — total positive charge fraction
//     y_minus       (N_rows,)       — total negative charge fraction
//     charge_imbal  (N_rows,)       — |y+ − y−| / (y+ + y−)

#include <hdf5.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "api/arche_api.h"  // non-template facade: PrimCell / PrimMinimalCell
#include "collapse_defaults.h"
#include "collapse_driver.h"
#include "collapse_dynamics.h"
#include "env_number.h"
#include "cooling/cooling.h"         // c_H2 (initial mu/gamma estimate)
#include "cooling/xray_secondary.h"  // xray::sigma_HI_Verner96 (ARCHE_XRAY)
#include "core/hdf5_utils.h"
#include "models/primordial/minimal.h"  // zero_metal_minimal::Sp / N_sp
#include "models/primordial/traits.h"   // Nakauchi2019(_Minimal): EOS composition
#include "thermo/eos.h"                 // specific_internal_energy
#include <cstdlib>

// With PRIM_SAHA_NT_TOL=<x> (x > 0), the solver
// takes the Saha regime above ChemParams::saha_threshold_nH even with cosmic rays when
// their estimated shift of y_e at the Saha state is at most x
// (ChemParams::saha_nonthermal_tol). Unset = the library default; 0 = never with zeta > 0.
static double SahaNonthermalTol() {
  static const double tol = env_number::from_env(
      "PRIM_SAHA_NT_TOL", arche::ChemParams{}.saha_nonthermal_tol,
      env_number::kNonNegativeOrInf);
  return tol;
}

// PRIM_USE_SAHA=0 solves the kinetic network by Newton
// at every density (ChemParams::use_saha); PRIM_SAHA_NH=<nH> moves the Saha threshold
// (ChemParams::saha_threshold_nH, default 1e18 cm^-3).
static bool UseSaha() {
  static const bool on = [] {
    const char* e = std::getenv("PRIM_USE_SAHA");
    return !(e != nullptr && std::string(e) == "0");
  }();
  return on;
}
// PRIM_SOLVER selects the time integrator of chem_full_step (ChemParams::solver):
// backward_euler_adaptive (default), backward_euler_one_step_checked, per_species_substep or
// rosenbrock_rodas3;
// PRIM_CHECK_DLOG_Y, PRIM_CHECK_DLOG_T, PRIM_CHECK_T_MIN, PRIM_CHECK_DLOG_T_COLD and
// PRIM_CHECK_DLOG_Y_HD set ChemParams::check_dlog_y, check_dlog_T, check_T_min,
// check_dlog_T_cold and check_dlog_y_HD (backward_euler_one_step_checked); PRIM_SUBSTEP_EPS and
// PRIM_SUBSTEP_MAX_NNUC set ChemParams::substep_eps and substep_max_n_nuclei
// (per_species_substep).
static arche::ChemSolver SolverFromEnv() {
  const char* e = std::getenv("PRIM_SOLVER");
  if (e == nullptr || e[0] == '\0' || std::string(e) == "backward_euler_adaptive")
    return arche::ChemSolver::backward_euler_adaptive;
  if (std::string(e) == "backward_euler_one_step_checked")
    return arche::ChemSolver::backward_euler_one_step_checked;
  if (std::string(e) == "per_species_substep")
    return arche::ChemSolver::per_species_substep;
  if (std::string(e) == "rosenbrock_rodas3") return arche::ChemSolver::rosenbrock_rodas3;
  std::fprintf(stderr,
               "ERROR: PRIM_SOLVER='%s' is not backward_euler_adaptive, backward_euler_one_step_checked, per_species_substep or rosenbrock_rodas3\n", e);
  std::exit(1);
}
// PRIM_CONT_EMISSION selects the gas continuum emission and depth
// (ChemParams::cont_emission): abundances_tau (the default, as
// ContEmission::model_default: emission and depth at the cell's abundances,
// cooling/cooling.h cnt_thin_abund and cooling/gas_opacity.h), abundances (emission at
// the abundances, depth from the LTE table) or lte_table (both from the LTE table; the
// default before abundances_tau).
static arche::ContEmission ContEmissionFromEnv() {
  const char* e = std::getenv("PRIM_CONT_EMISSION");
  if (e == nullptr || e[0] == '\0') return arche::ContEmission::model_default;
  if (std::string(e) == "lte_table") return arche::ContEmission::lte_table;
  if (std::string(e) == "abundances") return arche::ContEmission::abundances;
  if (std::string(e) == "abundances_tau") return arche::ContEmission::abundances_tau;
  std::fprintf(stderr,
               "ERROR: PRIM_CONT_EMISSION='%s' is not lte_table, abundances or "
               "abundances_tau\n",
               e);
  std::exit(1);
}
// The name of the choice in effect for this model (no grains).
static const char* ContEmissionName(arche::ContEmission e) {
  switch (arche::resolved_cont_emission(e, false)) {
    case arche::ContEmission::lte_table: return "lte_table";
    case arche::ContEmission::abundances: return "abundances";
    default: return "abundances_tau";
  }
}
// PRIM_CONT_ESCAPE selects the continuum escape fraction (ChemParams::cont_escape):
// smooth (1/[(1 + tau)(1 + tau/10)], Hirano & Yoshida 2013 eq. 6; the default, as
// ContEscape::model_default) or step (1 for tau <= 1, tau^-2 above; the default of
// earlier versions).
static arche::ContEscape ContEscapeFromEnv() {
  const char* e = std::getenv("PRIM_CONT_ESCAPE");
  if (e == nullptr || e[0] == '\0') return arche::ContEscape::model_default;
  if (std::string(e) == "step") return arche::ContEscape::step;
  if (std::string(e) == "smooth") return arche::ContEscape::smooth;
  std::fprintf(stderr, "ERROR: PRIM_CONT_ESCAPE='%s' is not step or smooth\n", e);
  std::exit(1);
}
// PRIM_RTOL / PRIM_ATOL / PRIM_RTOL_T override the
// error-controlled integrator's weights (ChemParams::rtol / atol / rtol_T). Unset = the
// library defaults.
static double TolFromEnv(const char* name, double fallback) {
  return env_number::from_env(name, fallback, env_number::kPositive);
}

static double SahaThresholdNH() {
  static const double nh =
      env_number::from_env("PRIM_SAHA_NH", 1.0e18, env_number::kPositive);
  return nh;
}

namespace {

// ─── compile-time network variant (full vs. compact "minimal") ───────────────
// Both builds drive their model through the libarche facade (api/arche_api.h):
// the full build uses Nakauchi2019 (PrimCell), the reduced build
// (-DARCHE_PRIM_MINIMAL) uses the compact 15-species / 33-reaction
// Nakauchi2019_Minimal (PrimMinimalCell).  Each variant defines its species
// count (kNSp), cell/state/step entry points, reaction-table type (AppTable)
// and creator, plus the HDF5 `network` label and an output-filename tag.
#ifdef ARCHE_PRIM_MINIMAL
using AppCell = arche::PrimMinimalCell;
using AppTable = arche::PrimMinimalTable;
using AppSp = arche::zero_metal_minimal::Sp;  // compact species indices
using AppSpecies = arche::zero_metal_minimal::Species;
using AppModel = arche::Nakauchi2019_Minimal;
constexpr int kNSp = arche::zero_metal_minimal::N_sp;  // 15
inline double AppChargePlus(const std::array<double, kNSp>& y) {
  return y[AppSp::Hp] + y[AppSp::H2p] + y[AppSp::H3p] + y[AppSp::Hep] +
         y[AppSp::Dp] + y[AppSp::Lip];
}
inline double AppChargeMinus(const std::array<double, kNSp>& y) {
  return y[AppSp::e] + y[AppSp::Hm];
}
inline arche::PrimMinimalCellPtr AppCellCreateOwned() {
  return arche::prim_minimal_cell_create_owned();
}
inline arche::ChemStatePrimMinimal& AppCellState(AppCell& cell) {
  return arche::prim_minimal_cell_state(cell);
}
inline arche::PrimMinimalTablePtr AppTableCreate(const std::string& path) {
  return arche::load_minimal_table_owned(path);
}
inline arche::ChemFullRates AppChemFullStep(AppCell& cell, double dt,
                                            const arche::ChemParams& params,
                                            const arche::ChemShielding& shield,
                                            const AppTable& tbl) {
  return arche::chem_full_step_prim_minimal(cell, dt, params, shield, tbl);
}
inline int AppTableNInvariants(const AppTable& tbl) {
  return arche::prim_minimal_table_n_invariants(tbl);
}
constexpr const char* kNetworkLabel =
    "zero_metal_minimal N_sp=15 N_react=33 "
    "(Nakauchi2019 minimal: compact 15-species / 33-reaction network)";
constexpr const char* kOutputTag = "_min";
constexpr const char* kSpeciesCsv =
    "H,H2,e-,H+,H2+,H3+,H-,He,He+,D,HD,D+,Li,LiH,Li+";
#else
using AppCell = arche::PrimCell;
using AppTable = arche::PrimTable;
using AppSp = arche::zero_metal::Sp;           // full species indices
using AppSpecies = arche::zero_metal::Species;
using AppModel = arche::Nakauchi2019;
constexpr int kNSp = arche::zero_metal::N_sp;  // 23
inline double AppChargePlus(const std::array<double, kNSp>& y) {
  return y[AppSp::Hp] + y[AppSp::H2p] + y[AppSp::H3p] + y[AppSp::Hep] +
         y[AppSp::HeHp] + y[AppSp::Dp] + y[AppSp::HDp] + y[AppSp::Lip] +
         y[AppSp::LiHp] + 2.0 * (y[AppSp::Hepp] + y[AppSp::Lipp]) +
         3.0 * y[AppSp::Lippp];
}
inline double AppChargeMinus(const std::array<double, kNSp>& y) {
  return y[AppSp::e] + y[AppSp::Hm] + y[AppSp::Dm] + y[AppSp::Lim];
}
inline arche::PrimCellPtr AppCellCreateOwned() {
  return arche::prim_cell_create_owned();
}
inline arche::ChemStateZM& AppCellState(AppCell& cell) {
  return arche::prim_cell_state(cell);
}
inline arche::PrimTablePtr AppTableCreate(const std::string& path) {
  return arche::load_prim_table_owned(path);
}
inline arche::ChemFullRates AppChemFullStep(AppCell& cell, double dt,
                                            const arche::ChemParams& params,
                                            const arche::ChemShielding& shield,
                                            const AppTable& tbl) {
  return arche::chem_full_step_prim(cell, dt, params, shield, tbl);
}
inline int AppTableNInvariants(const AppTable& tbl) {
  return arche::prim_table_n_invariants(tbl);
}
constexpr const char* kNetworkLabel = "zero_metal N_sp=23 N_react=140";
constexpr const char* kOutputTag = "";
constexpr const char* kSpeciesCsv =
    "H,H2,e-,H+,H2+,H3+,H-,He,He+,He++,HeH+,"
    "D,HD,D+,HD+,D-,Li,LiH,Li+,Li-,LiH+,Li++,Li+++";
#endif

// ─── physical constants (CGS) — from collapse_defaults.h ─────────────────────
using collapse_defaults::kGGrav;
using collapse_defaults::kKB;
using collapse_defaults::kMp;
using collapse_defaults::kPi;

// ─── CMB / integration control / exit — from collapse_defaults.h ─────────────
using collapse_defaults::ExitReason;
using collapse_defaults::kCrAttenuColDens;
using collapse_defaults::kDtFactor;
using collapse_defaults::kDtFactorChem;
using collapse_defaults::kDtFactorInit;
using collapse_defaults::kNInitSteps;
using collapse_defaults::kTCMB0;
using collapse_defaults::kXnHStop;

// ─── Integration control — from collapse_defaults.h ──────────────────────────
using collapse_defaults::kItMax;
using collapse_defaults::kOutputStride;

// ─── Initial conditions / scenario defaults — from collapse_defaults.h ───────
using collapse_defaults::kFFRet;
using collapse_defaults::kJLW21;
using collapse_defaults::kTK0;
using collapse_defaults::kXnH0;
using collapse_defaults::kYe0;
using collapse_defaults::kYH2;
using collapse_defaults::kYHD;
using collapse_defaults::kZeta0;
using collapse_defaults::kZred;

// ─────────────────────────────────────────────────────────────────────────────
// OutputRow — one record (every PRIM_OUTPUT_STRIDE steps) buffered before
// writing to HDF5
// ─────────────────────────────────────────────────────────────────────────────
struct OutputRow {
  int step;
  std::array<double, kNSp> y;
  double nH, T_K, rho;
  double Lambda_net, Lambda_line, Lambda_cnt, Lambda_chem, Gamma_cmp;
  double Lambda_gas, Lambda_Lya, Lambda_H2, Lambda_HD, Gamma_CR;
  double t_ff, t_cool, t_chem, tau_cnt, lmbd_J, MJ, B_cr;
  double y_plus, y_minus, charge_imbal;
  // ff_gamma mode only (not written otherwise)
  double t, t_eff, gamma_eff, f_gamma;
};

// ─── HDF5 helpers (shared implementation in public/include/hdf5_utils.h) ─────
using h5utils::H5Create;
using h5utils::H5Write1d;
using h5utils::H5Write1dInt;
using h5utils::H5Write2d;
using h5utils::H5WriteDblAttr;
using h5utils::H5WriteIntAttr;
using h5utils::H5WriteStrAttr;

// ─────────────────────────────────────────────────────────────────────────────
// WriteHdf5File — write all datasets flat at the root of an open HDF5 file
// ─────────────────────────────────────────────────────────────────────────────
void WriteHdf5File(hid_t fid, const std::string& cr_tag,
                   const std::vector<OutputRow>& rows, double zeta0,
                   double f_ret, double T_rad, double zred, double T_K0_ic,
                   double y_e0_ic, double y_H2_ic, double y_HD_ic,
                   double jlw21 = 0.0, const std::string& fret_table_path = "",
                   bool ff_gamma = false, bool ff_gamma_effective = false) {
  const hsize_t N = static_cast<hsize_t>(rows.size());
  const hsize_t Nsp = static_cast<hsize_t>(kNSp);

  // ── Root attributes ───────────────────────────────────────────────────────
  {
    char desc[128];
    std::snprintf(desc, sizeof(desc), "zero-metal one-zone collapse CR%s",
                  cr_tag.c_str());
    H5WriteStrAttr(fid, "description", desc);
  }
  H5WriteIntAttr(fid, "schema_version", collapse_defaults::kOutputSchemaVersion);
  H5WriteStrAttr(fid, "cr_tag", cr_tag);
  H5WriteDblAttr(fid, "zeta0_cgs", zeta0);
  H5WriteDblAttr(fid, "f_ret", f_ret);
  if (!fret_table_path.empty())
    H5WriteStrAttr(fid, "f_ret_table", fret_table_path);
  if (ff_gamma) H5WriteStrAttr(fid, "ff_collapse_mode", "gamma");
  H5WriteDblAttr(fid, "zred", zred);
  H5WriteDblAttr(fid, "T_rad", T_rad);
  H5WriteDblAttr(fid, "J_LW21", jlw21);
  H5WriteDblAttr(fid, "ic_T_K0", T_K0_ic);
  H5WriteDblAttr(fid, "ic_y_e0", y_e0_ic);
  H5WriteDblAttr(fid, "ic_y_H2", y_H2_ic);
  H5WriteDblAttr(fid, "ic_y_HD", y_HD_ic);
  H5WriteStrAttr(fid, "network", kNetworkLabel);
  H5WriteStrAttr(fid, "units_density", "cm^-3 (nH)  g/cm^3 (rho)");
  H5WriteStrAttr(fid, "units_cooling", "erg g^-1 s^-1");
  H5WriteStrAttr(fid, "units_time", "s");
  H5WriteStrAttr(fid, "units_length", "cm");
  H5WriteStrAttr(fid, "units_B", "G");

  // ── step ─────────────────────────────────────────────────────────────────
  {
    std::vector<int> v(N);
    for (hsize_t i = 0; i < N; ++i) v[i] = rows[i].step;
    H5Write1dInt(fid, "step", v);
  }

  // ── y (N × kNSp) — species abundances ────────────────────────────────────
  {
    std::vector<double> mat(N * Nsp);
    for (hsize_t i = 0; i < N; ++i)
      for (hsize_t j = 0; j < Nsp; ++j)
        mat[i * Nsp + j] = rows[i].y[static_cast<int>(j)];
    H5Write2d(fid, "y", mat, N, Nsp);

    hid_t ds = H5Dopen2(fid, "y", H5P_DEFAULT);
    H5WriteStrAttr(ds, "species", kSpeciesCsv);
    H5WriteStrAttr(ds, "units", "number fraction relative to nH");
    H5Dclose(ds);
  }

  // ── scalar 1-D datasets ───────────────────────────────────────────────────
  auto dump1d = [&](const std::string& name, auto fn) {
    std::vector<double> v(N);
    for (hsize_t i = 0; i < N; ++i) v[i] = fn(rows[i]);
    H5Write1d(fid, name, v);
  };

  dump1d("nH", [](const OutputRow& r) { return r.nH; });
  dump1d("T_K", [](const OutputRow& r) { return r.T_K; });
  dump1d("rho", [](const OutputRow& r) { return r.rho; });
  dump1d("Lambda_net", [](const OutputRow& r) { return r.Lambda_net; });
  dump1d("Lambda_line", [](const OutputRow& r) { return r.Lambda_line; });
  dump1d("Lambda_cnt", [](const OutputRow& r) { return r.Lambda_cnt; });
  dump1d("Lambda_chem", [](const OutputRow& r) { return r.Lambda_chem; });
  dump1d("Gamma_cmp", [](const OutputRow& r) { return r.Gamma_cmp; });
  dump1d("Lambda_gas", [](const OutputRow& r) { return r.Lambda_gas; });
  dump1d("Lambda_Lya", [](const OutputRow& r) { return r.Lambda_Lya; });
  dump1d("Lambda_H2", [](const OutputRow& r) { return r.Lambda_H2; });
  dump1d("Lambda_HD", [](const OutputRow& r) { return r.Lambda_HD; });
  dump1d("Gamma_CR", [](const OutputRow& r) { return r.Gamma_CR; });
  dump1d("t_ff", [](const OutputRow& r) { return r.t_ff; });
  dump1d("t_cool", [](const OutputRow& r) { return r.t_cool; });
  dump1d("t_chem", [](const OutputRow& r) { return r.t_chem; });
  dump1d("tau_cnt", [](const OutputRow& r) { return r.tau_cnt; });
  dump1d("lambda_J", [](const OutputRow& r) { return r.lmbd_J; });
  dump1d("M_J", [](const OutputRow& r) { return r.MJ; });
  dump1d("B_cr", [](const OutputRow& r) { return r.B_cr; });
  dump1d("y_plus", [](const OutputRow& r) { return r.y_plus; });
  dump1d("y_minus", [](const OutputRow& r) { return r.y_minus; });
  dump1d("charge_imbal", [](const OutputRow& r) { return r.charge_imbal; });
  // ff_gamma mode with the effective source only, so the default output and
  // the adiabatic ff_gamma output keep their dataset sets.
  if (ff_gamma_effective) {  // implies ff_gamma
    dump1d("t", [](const OutputRow& r) { return r.t; });
    dump1d("t_eff", [](const OutputRow& r) { return r.t_eff; });
    dump1d("gamma_eff", [](const OutputRow& r) { return r.gamma_eff; });
    dump1d("f_gamma", [](const OutputRow& r) { return r.f_gamma; });
    H5WriteDblAttr(fid, "ff_gamma_window_dex", kGammaEffWindowDex);
    H5WriteIntAttr(fid, "ff_gamma_samples_per_window",
                   kGammaEffSamplesPerWindow);
    H5WriteDblAttr(fid, "ff_gamma_f_max", kFGammaMax);
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// RunCollapse — drives one one-zone collapse to completion
// Writes:  <out_dir>/collapse_CR<tag>.h5
//          <out_dir>/collapse_CR<tag>_fret<fr>.h5         (f_ret != 1.0)
//          <out_dir>/collapse_CR<tag>_fret<fr>_JLW<jlw>.h5  (+ J_LW21 != 0)
//          <out_dir>/collapse_CR<tag>_fret-gamma.h5       (ff_gamma mode)
//          suffix order: _fret → _JLW → _z
//
// Collapse timescale modes (selected by ff_gamma and fret_tag):
//   (A/B) ff_gamma=false:  t_eff = f_ret * t_ff  (fixed or step-function f_ret)
//   (C)   ff_gamma=true:   t_eff = t_ff / sqrt(1-f(γ))  (Higuchi+2018 Eq.5-7),
//                          γ chosen by ff_gamma_source (collapse_dynamics.h)
// Affects: density update (drho), compressional heating (Γ_cmp),
// shielding lengths (lsh), and the integration timestep (dt).
// ─────────────────────────────────────────────────────────────────────────────
void RunCollapse(
    double y_e0, double T_K0, double y_H2_init, double y_HD_init, double zeta0,
    double nH1, const std::string& cr_tag, double f_ret_init,
    const std::string& fret_tag, double T_rad, double zred,
    const std::string& zred_tag, const arche::abundance::PrimordialSet& abund,
    const AppTable& tbl, const std::string& out_dir, double jlw21 = 0.0,
    const std::string& jlw_tag = "",
    double cr_atten_col_dens = kCrAttenuColDens,
    const std::vector<double>& fret_nH = {},
    const std::vector<double>& fret_val = {},
    const std::string& fret_table_path = "", double dt_factor = kDtFactor,
    double dt_factor_chem = kDtFactorChem,
    double dt_factor_init = kDtFactorInit, int n_init_steps = kNInitSteps,
    double nH_stop = kXnHStop, int output_stride = kOutputStride,
    int max_iter = kItMax, bool ff_gamma = false, bool bench_mode = false,
    FfGammaSource ff_gamma_source = FfGammaSource::Adiabatic,
    arche::MassPerH mass_per_h = arche::MassPerH::Constant,
    arche::H2HeatNcr h2heat_ncr = arche::ChemParams{}.h2heat_ncr,
    const arche::H2HeatCascade& h2heat_cascade = arche::H2HeatCascade{},
    const collapse_driver::LwSpectrumChoice& lw_spectrum = {}
#ifdef ARCHE_XRAY
    ,
    double zeta_X = 0.0, double E_X_eV = 300.0, const std::string& zx_tag = ""
#endif
) {
  // ── Initial conditions ────────────────────────────────────────────────────
  const double kT1 = T_K0;  // initial temperature [K]

  auto cell = AppCellCreateOwned();
  auto& st = AppCellState(*cell);
  auto& y = st.y;  // alias: y IS the cell's species vector

  double y_H2 = y_H2_init;
  double y_Hp = y_e0;
  double y_Dp = 0.0;
  double y_HD = y_HD_init;
  double y_H = 1.0 - y_Hp - 2.0 * y_H2 - y_HD;
  if (y_H <= 0.0) {
    std::fprintf(stderr,
                 "ERROR: Invalid IC: y_H = 1 - y_e0(%.3g) - 2*y_H2(%.3g) - "
                 "y_HD(%.3g) = %.3g <= 0\n",
                 y_Hp, y_H2, y_HD, y_H);
    std::exit(1);
  }
  // y_D = 0 (with y_HD = 0: no deuterium) is valid; the D species then stay 0.
  double y_D = abund.yD - y_Dp - y_HD;
  if (y_D < 0.0) {
    std::fprintf(stderr,
                 "ERROR: Invalid IC: y_D = y_D,tot(%.3g) - y_D+(%.3g) - "
                 "y_HD(%.3g) = %.3g < 0\n",
                 abund.yD, y_Dp, y_HD, y_D);
    std::exit(1);
  }
  double y_Lip = abund.yLi;

  y[AppSp::H] = y_H;                  // H
  y[AppSp::H2] = y_H2;                // H2
  y[AppSp::Hp] = y_Hp;                // H+
  y[AppSp::He] = abund.yHe;           // He
  y[AppSp::D] = y_D;                  // D
  y[AppSp::HD] = y_HD;                // HD
  y[AppSp::Dp] = y_Dp;                // D+
  y[AppSp::Li] = 0.0;                 // Li
  y[AppSp::Lip] = abund.yLi;          // Li+
  y[AppSp::e] = y_Hp + y_Dp + y_Lip;  // e-
  y_e0 = y[AppSp::e];

  // Mass per H nucleus m_H / m_p (PRIM_MASS_PER_H): the constant 1 + 4 * 8.33e-2,
  // or sum_i A_i y_i of y, which the reactions conserve (recomputed after each
  // step, as chem_full_step does at its start).
  double mH = collapse_driver::mass_per_h_of<AppSpecies>(y, mass_per_h);
  double rho = (mH * kMp) * nH1;
  double nH = nH1;
  double T_K = kT1;
  double p = (1.0 + abund.yHe) * nH1 * kKB * kT1;

  // Free-particle / thermal-particle sums for the initial mu, gamma estimate
  // (the kernel recomputes these each step).  He ions only for variants that
  // carry them; the term order matches the historical full-model expression.
  double mu_den =
      y[AppSp::H] + y[AppSp::H2] + y[AppSp::e] + y[AppSp::Hp] + y[AppSp::He];
  double g_den = y[AppSp::H] + y[AppSp::e] + y[AppSp::Hp] + y[AppSp::He];
#ifdef ARCHE_PRIM_MINIMAL
  mu_den += y[AppSp::Hep];  // compact minimal carries He+ (but not He++)
  g_den += y[AppSp::Hep];
#else
  mu_den += y[AppSp::Hep];
  mu_den += y[AppSp::Hepp];
  g_den += y[AppSp::Hep];
  g_den += y[AppSp::Hepp];
#endif
  double mu = mH / mu_den;
  double gamma =
      1.0 + mH /
                (mu * (1.5 * g_den + arche::c_H2(T_K) * y[AppSp::H2]));
  double e = arche::thermo::specific_internal_energy(
      arche::thermo::make_eos_composition<AppModel>(y, mH), T_K);

  arche::ChemParams params{};
  params.T_rad = T_rad;
  params.mass_per_h = mass_per_h;  // PRIM_MASS_PER_H
  params.saha_nonthermal_tol = SahaNonthermalTol();
  params.use_saha = UseSaha();
  params.saha_threshold_nH = SahaThresholdNH();
  params.solver = SolverFromEnv();
  params.substep_eps = TolFromEnv("PRIM_SUBSTEP_EPS", params.substep_eps);
  params.substep_max_n_nuclei =
      env_number::from_env("PRIM_SUBSTEP_MAX_NNUC", params.substep_max_n_nuclei,
                           env_number::kPositiveOrInf);
  params.check_dlog_y = TolFromEnv("PRIM_CHECK_DLOG_Y", params.check_dlog_y);
  params.check_dlog_T = TolFromEnv("PRIM_CHECK_DLOG_T", params.check_dlog_T);
  params.check_T_min = env_number::from_env(
      "PRIM_CHECK_T_MIN", params.check_T_min, env_number::kNonNegative);
  params.check_dlog_T_cold = TolFromEnv("PRIM_CHECK_DLOG_T_COLD", params.check_dlog_T_cold);
  params.check_dlog_y_HD = TolFromEnv("PRIM_CHECK_DLOG_Y_HD", params.check_dlog_y_HD);
  params.cont_emission = ContEmissionFromEnv();
  params.cont_escape = ContEscapeFromEnv();
  params.lw_cross_shield = collapse_driver::lw_cross_shield_from_env("PRIM_LW_CROSS_SHIELD");
  params.photo_reverse_levels =
      collapse_driver::photo_reverse_levels_from_env("PRIM_PHOTO_REVERSE_LEVELS");
  params.hd_cooling = collapse_driver::hd_cooling_from_env("PRIM_HD_COOLING");
  params.dplus_h2_rate =
      collapse_driver::dplus_h2_rate_from_env("PRIM_DPLUS_H2_RATE");
  params.rtol = TolFromEnv("PRIM_RTOL", params.rtol);
  params.atol = TolFromEnv("PRIM_ATOL", params.atol);
  params.rtol_T = TolFromEnv("PRIM_RTOL_T", params.rtol_T);
  params.integrator = collapse_driver::integrator_from_env("PRIM_INTEGRATOR");
  // chem_full_step refuses BDF2 with a solver other than backward_euler_adaptive; say so here,
  // with exit 1 like the other invalid settings, instead of an uncaught exception.
  if (params.integrator == arche::Integrator::BackwardEulerBDF2 &&
      params.solver != arche::ChemSolver::backward_euler_adaptive) {
    std::fprintf(stderr,
                 "ERROR: PRIM_INTEGRATOR=bdf2 needs PRIM_SOLVER=backward_euler_adaptive\n");
    std::exit(1);
  }
  if (params.solver == arche::ChemSolver::per_species_substep && jlw21 > 0.0) {
    std::fprintf(stderr,
                 "ERROR: PRIM_SOLVER=per_species_substep needs PRIM_JLW21=0\n");
    std::exit(1);
  }
  params.h2heat_ncr = h2heat_ncr;          // PRIM_H2HEAT_NCR
  params.h2heat_cascade = h2heat_cascade;  // PRIM_H2HEAT_CASCADE_*
  // params.zeta is set each step via ChemShielding

  double t = 0.0;
  double dt = 1.0e-1;
  double t_chem = 1.0e-1;
  double t_cool = 0.0;
  double tau_cnt =
      0.0;  // continuum depth of the last step's end state (output)
  double Nc_H = 0.0;
  double Nc_H2 = 0.0;
  double Nc_HD = 0.0;

  // ── f_ret step-function table state ──────────────────────────────────────
  double f_ret = f_ret_init;
  int fret_idx = 0;
  const bool has_fret_tab = !fret_nH.empty();

  // ── HDF5 row buffer ───────────────────────────────────────────────────────
  std::vector<OutputRow> h5rows;
  h5rows.reserve(600);

  // ── Bench timing CSV ─────────────────────────────────────────────────────
  using Clock = std::chrono::high_resolution_clock;
  std::FILE* bench_fp = nullptr;
  if (bench_mode) {
    std::string bench_path =
        out_dir + "/bench_CR" + cr_tag + kOutputTag + ".csv";
    bench_fp = std::fopen(bench_path.c_str(), "w");
    if (!bench_fp) {
      std::fprintf(stderr, "WARNING: cannot open bench file %s\n",
                   bench_path.c_str());
    } else {
      std::setvbuf(bench_fp, nullptr, _IOFBF, 1 << 20);
      std::fprintf(bench_fp, "step,nH_cm3,wall_us\n");
      std::printf("  bench file: %s\n", bench_path.c_str());
    }
  }

  // ── Time integration ──────────────────────────────────────────────────────
  ExitReason exit_reason = ExitReason::MaxIter;
  collapse_driver::ConservationTally cons_tally;
  // Read once, before the loop: this is a property of the loaded table,
  // not of the run, and reading it through the facade the app actually
  // uses is the point (see arche_api.h).
  const int cons_rows = AppTableNInvariants(tbl);
  // ff_gamma mode, effective source: gamma_eff estimator, free-fall phase,
  // gamma_eff >= 4/3 record.  The initial state is not recorded: its p uses
  // (1 + yHe) nH k T, not the loop's rho k T / (mu m_p).  The adiabatic source
  // uses none of it.
  const bool ffg_effective =
      ff_gamma && ff_gamma_source == FfGammaSource::Effective;
  FfGammaCollapse ffg;
  // One-step change of T_K and e (NonPhysical test), and the last row built:
  // an abnormal end writes it even off the output stride (see below).
  collapse_driver::StepJumpTally jump_tally;
  double T_K_prev = T_K;  // state before the current step
  double e_prev = e;
  int last_step = 0;
  OutputRow last_row{};
  int last_row_step = -1;
  for (int it = 1; it <= max_iter; ++it) {
    // T_K and e change only in update_thermodynamics below.
    T_K_prev = T_K;
    e_prev = e;
    last_step = it;
    if (has_fret_tab)
      collapse_driver::update_fret(fret_idx, f_ret, nH, fret_nH, fret_val);

    double t_ff = std::sqrt(3.0 * kPi / (32.0 * kGGrav * rho));
    // f (ff_gamma only).  effective: from gamma_eff = dlnP/dlnrho of past
    // steps only (fed after update_thermodynamics below), 0 in the free-fall
    // phase.  adiabatic: the raw fit of the state's adiabatic index.
    const double f_gamma = !ff_gamma        ? 0.0
                           : ffg_effective ? ffg.step(nH, T_K, stdout, stderr)
                                           : fgamma_collapse(gamma);
    const std::optional<double> gamma_eff = ffg.gamma_eff();
    double t_eff = t_eff_collapse(t_ff, f_ret, f_gamma, ff_gamma);
    // ff_gamma, effective source: at most one estimator spacing in ln rho per
    // step, with this step's t_eff (f can change between steps, so the t_eff
    // of the previous step does not bound it).  Inactive at the default
    // dt_factor; see kGammaEffMaxDlnRhoPerStep.
    if (ffg_effective) dt = ff_gamma_dt_cap(dt, t_eff);

    double vD_H = std::sqrt(2.0 * kKB * T_K / kMp);
    double vD_H2 = std::sqrt(2.0 * kKB * T_K / (kMp * 2.0));
    double vD_HD = std::sqrt(2.0 * kKB * T_K / (kMp * 3.0));

    double lmbd_J = std::sqrt(kPi * kKB * T_K / (kGGrav * mu * kMp * rho));
    // Every column is one-sided, from the centre of the core (a sphere of
    // diameter lambda_J) to its edge: radius lambda_J / 2, or the length
    // v_D / (dv/dr) = 3 v_D t_eff over which the flow shifts a line by its
    // Doppler width (homologous collapse, dv/dr = 1 / (3 t_eff)).
    const double r_core = 0.5 * lmbd_J;
    double lsh_H = std::min(r_core, 3.0 * vD_H * t_eff);
    double lsh_H2 = std::min(r_core, 3.0 * vD_H2 * t_eff);
    double lsh_HD = std::min(r_core, 3.0 * vD_HD * t_eff);

    Nc_H = y[AppSp::H] * nH * lsh_H;
    Nc_H2 = y[AppSp::H2] * nH * lsh_H2;
    Nc_HD = y[AppSp::HD] * nH * lsh_HD;

    // ── Build shielding environment ───────────────────────────────────────
    arche::ChemShielding shield;
    shield.zeta = zeta0 * std::exp(-rho * r_core / cr_atten_col_dens);
    shield.Nc_H = Nc_H;
    shield.Nc_H2 = Nc_H2;
    shield.Nc_HD = Nc_HD;
    // The continuum depth is resolved inside chem_full_step from this column and the
    // opacity of each state it evaluates.
    shield.cnt_column = rho * r_core;
    shield.J_LW21 = jlw21;
    shield.lw_spectrum = lw_spectrum.shape;
    shield.lw_Tbb_K = lw_spectrum.T_bb_K;
    shield.Hm_photodetach = lw_spectrum.Hm_photodetach;  // PRIM_LW_SPECTRUM
#ifdef ARCHE_XRAY
    {
      // Beer-Lambert X-ray shielding:
      // tau_X = N_H^eff sigma_HI(E_X) + N_HeI sigma_HeI(E_X)
      //   [Inayoshi & Omukai 2011, MNRAS 416, 2748]
      // N_H^eff = (y_HI + 2*y_H2) * nH * L_sh,H, N_HeI = y_HeI * nH * L_sh,H
      //   H2 contribution included: sigma(H2) ~ 2*sigma(HI) at 300 eV
      const double Nc_H_eff = (y[AppSp::H] + 2.0 * y[AppSp::H2]) * nH * lsh_H;
      const double Nc_He = y[AppSp::He] * nH * lsh_H;
      const double tau_X = Nc_H_eff * arche::xray::sigma_HI_Verner96(E_X_eV) +
                           Nc_He * arche::xray::sigma_HeI_Verner96(E_X_eV);
      shield.zeta_X = zeta_X * std::exp(-tau_X);
    }
    shield.E_X_eV = E_X_eV;
#endif

    st.nH = nH;
    st.T_K = T_K;
    st.mu = mu;
    st.gamma = gamma;

    const auto y_prev = y;
    Clock::time_point t_bench;
    if (bench_fp) t_bench = Clock::now();
    const auto rates = AppChemFullStep(*cell, dt, params, shield, tbl);
    if (rates.solver_failed) {
      exit_reason = ExitReason::SolverFailed;
      break;
    }
    cons_tally.record(rates.conservation_projected, it, nH);
    if (bench_fp) {
      double wall_us =
          std::chrono::duration<double, std::micro>(Clock::now() - t_bench)
              .count();
      std::fprintf(bench_fp, "%d,%.6e,%.4f\n", it, nH, wall_us);
    }

    mu = st.mu;
    gamma = st.gamma;
    tau_cnt = rates.tau_cnt;

    const double Lambda_line = rates.Lambda_line;
    const double Lambda_H2 = rates.Lambda_H2;
    const double Lambda_HD = rates.Lambda_HD;
    const double Lambda_Lya = rates.Lambda_Lya;
    const double Lambda_gas = rates.Lambda_gas;
    const double Lambda_cnt = rates.Lambda_cnt;
    const double Lambda_ch = rates.Lambda_chem;
    const double Gamma_CR = rates.Gamma_CR;
    const double Lambda_net = rates.Lambda_net;

    t_chem = collapse_driver::compute_tchem<kNSp>(dt, y, y_prev);
    double Gamma_cmp = p / rho / t_eff;

    double MJ, B_cr;
    collapse_driver::compute_diagnostics(rho, lmbd_J, MJ, B_cr);

    double y_plus = AppChargePlus(y);
    double y_minus = AppChargeMinus(y);
    double y_sum = y_plus + y_minus;
    double charge_imbal =
        (y_sum > 0.0) ? std::abs(y_plus - y_minus) / y_sum : 0.0;

    // ── Output row (built every step, written every output_stride steps) ─
    {
      OutputRow& row = last_row;
      row = OutputRow{};
      row.step = it;
      row.y = y;
      row.nH = nH;
      row.T_K = T_K;
      row.rho = rho;
      row.Lambda_net = Lambda_net;
      row.Lambda_line = Lambda_line;
      row.Lambda_cnt = Lambda_cnt;
      row.Lambda_chem = Lambda_ch;
      row.Gamma_cmp = Gamma_cmp;
      row.Lambda_gas = Lambda_gas;
      row.Lambda_Lya = Lambda_Lya;
      row.Lambda_H2 = Lambda_H2;
      row.Lambda_HD = Lambda_HD;
      row.Gamma_CR = Gamma_CR;
      row.t_ff = t_ff;
      row.t_cool = t_cool;
      row.t_chem = t_chem;
      row.tau_cnt = tau_cnt;
      row.lmbd_J = lmbd_J;
      row.MJ = MJ;
      row.B_cr = B_cr;
      row.y_plus = y_plus;
      row.y_minus = y_minus;
      row.charge_imbal = charge_imbal;
      row.t = t;
      row.t_eff = t_eff;
      row.gamma_eff =
          gamma_eff ? *gamma_eff : std::numeric_limits<double>::quiet_NaN();
      row.f_gamma = f_gamma;
      last_row_step = it;
      if (it % output_stride == 0) h5rows.push_back(row);
    }

    // ── Update thermodynamic state ────────────────────────────────────────
    mH = collapse_driver::mass_per_h_of<AppSpecies>(y, mass_per_h);
    if (!collapse_driver::update_thermodynamics(
            dt, t_eff, Lambda_net, mu,
            arche::thermo::make_eos_composition<AppModel>(y, mH), rho, e, T_K,
            p, nH, t)) {
      exit_reason = ExitReason::NegEnergy;
      break;
    }
    if (ffg_effective) ffg.record(std::log(rho), std::log(p));

    t_cool = (Lambda_net != 0.0) ? e / std::abs(Lambda_net) : 1.0e50;
    dt = collapse_driver::compute_timestep(it, n_init_steps, t_cool, t_eff,
                                           t_chem, dt_factor, dt_factor_chem,
                                           dt_factor_init);

    // Stdout progress
    std::printf(
        "%7d %11.3E %11.3E %11.3E %11.3E %11.3E %11.3E"
        " %11.3E %11.3E %11.3E\n",
        it, y_e0, zeta0 / 1.0e-17, nH, T_K, y[AppSp::e], y[AppSp::H2], y_plus,
        y_minus, charge_imbal);

    jump_tally.record(it, nH, T_K_prev, T_K, e_prev, e);
    if (collapse_driver::check_exit(nH, T_K, e, nH_stop, T_K_prev, e_prev,
                                    exit_reason))
      break;
  }

  if (bench_fp) {
    std::fclose(bench_fp);
    bench_fp = nullptr;
  }

  // ── Exit status report ────────────────────────────────────────────────────
  std::string exit_label = "prim collapse CR" + cr_tag;
  int exit_code = collapse_driver::report_exit(exit_reason, exit_label.c_str());
  const char* exit_msg = collapse_driver::exit_message(exit_reason);
  const bool abnormal_end = exit_reason != ExitReason::Normal;
  int exit_row_step = 0;  // step of the last output row (0: no row)
  if (abnormal_end) {
    collapse_driver::report_exit_state(exit_label.c_str(), last_step, nH,
                                       T_K_prev, T_K, e_prev, e);
    // The last step is the evidence of an abnormal end: keep its row even
    // when it falls between output strides.  A failed chemistry step
    // (SolverFailed) builds no row and the state is rolled back, so the row
    // kept is that of the last step that succeeded (exit_row_step).
    if (last_row_step > 0 &&
        (h5rows.empty() || h5rows.back().step != last_row_step))
      h5rows.push_back(last_row);
    exit_row_step = (last_row_step > 0) ? last_row_step : 0;
  }
  collapse_driver::report_step_jumps(jump_tally);
  collapse_driver::report_conservation(cons_tally, cons_rows);

  // ── Write HDF5 file ───────────────────────────────────────────────────────
  std::string h5_path = out_dir + "/collapse_CR" + cr_tag + kOutputTag;
  if (!fret_tag.empty()) h5_path += "_fret" + fret_tag;
  if (!jlw_tag.empty()) h5_path += "_JLW" + jlw_tag;
  if (!zred_tag.empty()) h5_path += "_z" + zred_tag;
#ifdef ARCHE_XRAY
  if (!zx_tag.empty()) h5_path += "_ZX" + zx_tag;
#endif
  h5_path += ".h5";
  hid_t fid = H5Create(h5_path);
  if (fid < 0) {
    std::fprintf(stderr, "ERROR: cannot create %s\n", h5_path.c_str());
    std::exit(1);  // no output file: the run failed
  }
  WriteHdf5File(fid, cr_tag, h5rows, zeta0, f_ret_init, T_rad, zred, T_K0, y_e0,
                y_H2_init, y_HD_init, jlw21, fret_table_path, ff_gamma,
                ffg_effective);
  H5WriteIntAttr(fid, "exit_code", exit_code);
  H5WriteStrAttr(fid, "exit_message", std::string(exit_msg));
  // The state the loop held when it stopped: abnormal ends only, so the output
  // of a normal end keeps its attribute set.
  if (abnormal_end) {
    H5WriteIntAttr(fid, "exit_step", last_step);
    H5WriteIntAttr(fid, "exit_row_step", exit_row_step);
    H5WriteDblAttr(fid, "exit_nH", nH);
    H5WriteDblAttr(fid, "exit_T_K_prev", T_K_prev);
    H5WriteDblAttr(fid, "exit_T_K", T_K);
    H5WriteDblAttr(fid, "exit_e_prev", e_prev);
    H5WriteDblAttr(fid, "exit_e", e);
  }
  if (!collapse_driver::write_conservation_attrs(fid, cons_tally, cons_rows)) {
    std::fprintf(stderr,
                 "ERROR: could not write the conservation attributes to %s\n",
                 h5_path.c_str());
  }
#ifdef ARCHE_XRAY
  H5WriteDblAttr(fid, "zeta_X", zeta_X);
  H5WriteDblAttr(fid, "E_X_eV", E_X_eV);
#endif
  // ff_gamma_source: ff_gamma mode only.  A missing attribute reads as
  // adiabatic (files of earlier versions).  A failed write of the non-default
  // choice fails the run after closing the file.
  const bool ffg_source_attr_ok =
      !ff_gamma || H5WriteStrAttr(fid, "ff_gamma_source",
                                  ff_gamma_source_name(ff_gamma_source));
  if (ffg_effective) {
    ffg.summary(stdout, stderr);
    H5WriteIntAttr(fid, "ff_gamma_n_steps", static_cast<int>(ffg.n_steps()));
    H5WriteIntAttr(fid, "ff_gamma_n_unfilled",
                   static_cast<int>(ffg.n_unfilled()));
    H5WriteIntAttr(fid, "ff_gamma_n_free_fall",
                   static_cast<int>(ffg.n_free_fall()));
    H5WriteDblAttr(fid, "ff_gamma_free_fall_end_nH", ffg.free_fall_end_nH());
    H5WriteIntAttr(fid, "ff_gamma_n_capped", static_cast<int>(ffg.n_capped()));
    H5WriteIntAttr(fid, "ff_gamma_n_above_4_3",
                   static_cast<int>(ffg.n_above_4_3()));
    H5WriteIntAttr(fid, "ff_gamma_n_ranges_above_4_3",
                   static_cast<int>(ffg.ranges_above_4_3().size()));
    H5WriteStrAttr(fid, "ff_gamma_ranges_above_4_3",
                   FfGammaCollapse::ranges_text(
                       ffg.ranges_above_4_3(), ffg.ranges_above_4_3().size()));
    H5WriteIntAttr(fid, "ff_gamma_n_above_4_3_free_fall",
                   static_cast<int>(ffg.n_above_4_3_free_fall()));
    H5WriteStrAttr(fid, "ff_gamma_ranges_above_4_3_free_fall",
                   FfGammaCollapse::ranges_text(
                       ffg.ranges_above_4_3_free_fall(),
                       ffg.ranges_above_4_3_free_fall().size()));
    H5WriteIntAttr(fid, "ff_gamma_n_nonfinite_skipped",
                   static_cast<int>(ffg.n_nonfinite()));
  }
  // mass_per_h: written for a non-default choice only (missing = constant);
  // ic_y_He: only when PRIM_YHE moved He/H off the abundance set's value.
  const bool mass_per_h_attr_ok =
      collapse_driver::write_mass_per_h_attr(fid, mass_per_h);
  const bool yhe_changed = abund.yHe != arche::zero_metal::yHe;
  const bool yhe_attr_ok =
      !yhe_changed || H5WriteDblAttr(fid, "ic_y_He", abund.yHe);
  // ic_y_D: only when PRIM_YD moved D/H off the abundance set's value.
  const bool yd_changed = abund.yD != arche::zero_metal::yD;
  const bool yd_attr_ok =
      !yd_changed || H5WriteDblAttr(fid, "ic_y_D", abund.yD);
  // cont_emission: always written, the choice in effect (this model has no grains, so
  // model_default is abundances_tau). Files written before the default change carry it
  // only for abundances (missing there = lte_table).
  const char* cont_name = ContEmissionName(ContEmissionFromEnv());
  const bool cont_attr_ok = H5WriteStrAttr(fid, "cont_emission", cont_name);
  // cont_escape: always written, the law in effect (this model has no grains, so
  // model_default is smooth).  Files written before the default change carry it only for
  // smooth (missing there = step).
  const bool esc_smooth = ContEscapeFromEnv() != arche::ContEscape::step;
  const bool esc_attr_ok =
      H5WriteStrAttr(fid, "cont_escape", esc_smooth ? "smooth" : "step");
  // h2heat_ncr: likewise (missing = omukai2000); h2heat_cascade (cascade only)
  // records the sub-options, and a failed write fails the run like h2heat_ncr.
  const bool ncr_attr_ok =
      collapse_driver::write_h2heat_ncr_attr(fid, h2heat_ncr) &&
      collapse_driver::write_h2heat_cascade_attr(fid, h2heat_ncr,
                                                 h2heat_cascade);
  // lw_spectrum, Hm_photodetach: likewise (missing = flat).
  const bool lw_flat = lw_spectrum.shape == arche::LwSpectrum::Flat;
  const bool lw_attr_ok = collapse_driver::write_lw_spectrum_attr(fid, lw_spectrum);
  // lw_cross_shield: likewise (missing = wg11).
  const arche::LwCrossShield lw_cross =
      collapse_driver::lw_cross_shield_from_env("PRIM_LW_CROSS_SHIELD", false);
  const bool lwx_default = lw_cross == arche::LwCrossShield::wg11;
  const bool lwx_attr_ok = collapse_driver::write_lw_cross_shield_attr(fid, lw_cross);
  // photo_reverse_levels: likewise (missing = populations).
  const arche::PhotoReverseLevels pr_levels =
      collapse_driver::photo_reverse_levels_from_env("PRIM_PHOTO_REVERSE_LEVELS", false);
  const bool prl_default = pr_levels == arche::PhotoReverseLevels::populations;
  const bool prl_attr_ok =
      collapse_driver::write_photo_reverse_levels_attr(fid, pr_levels);
  // hd_cooling: written for every choice (missing = a file before the option).
  const arche::HdCooling hd_form =
      collapse_driver::hd_cooling_from_env("PRIM_HD_COOLING", false);
  const bool hdc_attr_ok = collapse_driver::write_hd_cooling_attr(fid, hd_form);
  // dplus_h2_rate: written only for the non-default choice (missing = ga08).
  const arche::DplusH2Rate dh_form =
      collapse_driver::dplus_h2_rate_from_env("PRIM_DPLUS_H2_RATE", false);
  const bool dh_default = dh_form == arche::DplusH2Rate::ga08;
  const bool dh_attr_ok = collapse_driver::write_dplus_h2_rate_attr(fid, dh_form);
  // A failed close may leave the attribute unflushed; for a non-default choice
  // that is the same failure as a failed write.
  const bool close_ok = H5Fclose(fid) >= 0;
  if (!cont_attr_ok || !close_ok)
    collapse_driver::fail_choice_attr(h5_path, "cont_emission", cont_name,
                                      "lte_table");
  if (!esc_attr_ok || !close_ok)
    collapse_driver::fail_choice_attr(h5_path, "cont_escape",
                                      esc_smooth ? "smooth" : "step",
                                      esc_smooth ? "step" : "smooth");
  if (ffg_effective && (!ffg_source_attr_ok || !close_ok))
    collapse_driver::fail_choice_attr(
        h5_path, "ff_gamma_source", ff_gamma_source_name(ff_gamma_source),
        ff_gamma_source_name(FfGammaSource::Adiabatic));
  if (!mass_per_h_attr_ok ||
      (!close_ok && mass_per_h != arche::MassPerH::Constant))
    collapse_driver::fail_choice_attr(
        h5_path, "mass_per_h", collapse_driver::mass_per_h_name(mass_per_h),
        collapse_driver::mass_per_h_name(arche::MassPerH::Constant));
  if (!yhe_attr_ok || (!close_ok && yhe_changed))
    collapse_driver::fail_choice_attr(h5_path, "ic_y_He", "PRIM_YHE",
                                      "the abundance set's He/H");
  if (!yd_attr_ok || (!close_ok && yd_changed))
    collapse_driver::fail_choice_attr(h5_path, "ic_y_D", "PRIM_YD",
                                      "the abundance set's D/H");
  if (!ncr_attr_ok ||
      (!close_ok && h2heat_ncr != arche::H2HeatNcr::Omukai2000))
    collapse_driver::fail_choice_attr(
        h5_path, "h2heat_ncr", arche::h2heat_ncr_name(h2heat_ncr),
        arche::h2heat_ncr_name(arche::H2HeatNcr::Omukai2000));
  if (!lw_attr_ok || (!close_ok && !lw_flat))
    collapse_driver::fail_choice_attr(
        h5_path, "lw_spectrum", arche::lw_spectrum_name(lw_spectrum.shape),
        arche::lw_spectrum_name(arche::LwSpectrum::Flat));
  if (!lwx_attr_ok || (!close_ok && !lwx_default))
    collapse_driver::fail_choice_attr(h5_path, "lw_cross_shield", "none", "wg11");
  if (!prl_attr_ok || (!close_ok && !prl_default))
    collapse_driver::fail_choice_attr(h5_path, "photo_reverse_levels", "lte",
                                      "populations");
  if (!hdc_attr_ok || !close_ok)
    collapse_driver::fail_choice_attr(
        h5_path, "hd_cooling",
        hd_form == arche::HdCooling::ncr ? "ncr" : "lipovka2005",
        "lipovka2005 (a file before the option)");
  if (!dh_attr_ok || (!close_ok && !dh_default))
    collapse_driver::fail_choice_attr(
        h5_path, "dplus_h2_rate", collapse_driver::dplus_h2_rate_name(dh_form),
        "ga08");

  std::printf("  -> %s  (%zu rows)\n", h5_path.c_str(), h5rows.size());
}

}  // namespace

// ─────────────────────────────────────────────────────────────────────────────
// Reads the settings and runs the collapse; the process exit status.
static int RunFromEnvironment() {
  // ── Chemistry table (compile-time default; overridable at runtime) ────────
  const char* env_chem_table = std::getenv("PRIM_CHEM_TABLE");
  const std::string chem_table = (env_chem_table && env_chem_table[0] != '\0')
                                     ? env_chem_table
                                     : PRIM_CHEM_TABLE;

  // ── Output directory ──────────────────────────────────────────────────────
  const char* env_out = std::getenv("PRIM_OUTDIR");
  std::string out_dir = env_out ? env_out : "results/prim/h5";
  std::filesystem::create_directories(out_dir);
  std::printf("Output directory: %s/\n", out_dir.c_str());

  // ── Build the reaction table (topology + partition functions) ─────────────
  auto tbl_owned =
      AppTableCreate(chem_table);  // PrimTablePtr/PrimMinimalTablePtr
  const AppTable& tbl = *tbl_owned;

  // ── Required: PRIM_ZETA0 [s^-1] ──────────────────────────────────────────
  const char* env_zeta0 = std::getenv("PRIM_ZETA0");
  if (!env_zeta0 || env_zeta0[0] == '\0') {
    std::fprintf(
        stderr,
        "ERROR: environment variable PRIM_ZETA0 is required\n"
        "       Set the CR ionization rate [s^-1], e.g.: PRIM_ZETA0=1e-17\n");
    return 1;
  }
  double zeta0 = kZeta0;
  if (!env_number::read("PRIM_ZETA0", zeta0, env_number::kNonNegative))
    return 1;

  std::string cr_tag = collapse_defaults::make_tag(env_zeta0, zeta0);

  // ── Optional: PRIM_REDSHIFT (cosmological redshift, default 0.0) ──────────
  // T_rad = kTCMB0 * (1 + z).  Affects H2/HD line cooling, continuum
  // cooling (T^4 - T_rad^4), molecular cooling CMB correction, and grain
  // temperature equilibrium.
  double zred = kZred;
  std::string zred_tag;  // empty → no suffix in filename
  const char* env_zred = std::getenv("PRIM_REDSHIFT");
  if (!env_number::read("PRIM_REDSHIFT", zred, env_number::kNonNegative))
    return 1;
  if (zred != 0.0) zred_tag = collapse_defaults::make_tag(env_zred, zred);
  const double T_rad = kTCMB0 * (1.0 + zred);

  // ── Optional: PRIM_FRET_TABLE (step-function f_ret table; overrides
  // PRIM_FF_RET) ── ASCII 2-col file: nH[cm^-3]  f_ret  (sorted by ascending
  // nH, '#' comments allowed)
  const char* env_fret_table = std::getenv("PRIM_FRET_TABLE");
  std::string fret_table_path;
  std::vector<double> fret_nH, fret_val;
  if (env_fret_table && env_fret_table[0] != '\0') {
    fret_table_path = env_fret_table;
    auto [nh, fv] =
        collapse_driver::LoadFretTable(fret_table_path, "PRIM_FRET_TABLE");
    fret_nH = std::move(nh);
    fret_val = std::move(fv);
  }

  // ── Optional: PRIM_FF_GAMMA (gamma-dependent collapse factor; highest
  // priority) ── When set (non-empty, non-"0"), uses t_eff = t_ff /
  // sqrt(1-f(γ))  [Higuchi+2018 Eq.5-7]. Overrides PRIM_FF_RET and
  // PRIM_FRET_TABLE.
  const char* env_ff_gamma = std::getenv("PRIM_FF_GAMMA");
  const bool ff_gamma =
      (env_ff_gamma && env_ff_gamma[0] != '\0' && env_ff_gamma[0] != '0');
  // ── Optional: PRIM_FF_GAMMA_SOURCE — γ of f(γ): adiabatic (default) or
  //    effective (collapse_dynamics.h).  Checked before the first step.
  FfGammaSource ff_gamma_source = FfGammaSource::Adiabatic;
  if (!resolve_ff_gamma_source("PRIM_FF_GAMMA_SOURCE",
                               std::getenv("PRIM_FF_GAMMA_SOURCE"), ff_gamma,
                               "PRIM_FF_GAMMA", ff_gamma_source, stderr))
    return 1;
  if (ff_gamma)
    std::printf("=== ff_gamma source: %s (PRIM_FF_GAMMA_SOURCE) ===\n",
                ff_gamma_source_name(ff_gamma_source));

  // ── Optional: PRIM_FF_RET (free-fall retardation factor, default 1.0) ────
  // f_ret > 1 slows the collapse; f_ret = 1 gives standard free-fall.
  // Ignored when PRIM_FRET_TABLE or PRIM_FF_GAMMA is set.
  const char* env_fret = std::getenv("PRIM_FF_RET");
  double f_ret = kFFRet;
  std::string fret_tag;  // empty → no suffix in filename
  if (ff_gamma) {
    // Gamma mode: tag "-gamma"; warn if other fret options were also supplied
    fret_tag = "-gamma";
    if (!fret_table_path.empty())
      std::fprintf(
          stderr,
          "WARNING: PRIM_FF_GAMMA is set; PRIM_FRET_TABLE='%s' is ignored\n",
          env_fret_table);
    if (env_fret && env_fret[0] != '\0')
      std::fprintf(
          stderr,
          "WARNING: PRIM_FF_GAMMA is set; PRIM_FF_RET='%s' is ignored\n",
          env_fret);
  } else if (!fret_table_path.empty()) {
    // Table mode: initial f_ret from first table entry; fixed tag "-step"
    // → output filename: collapse_CR<tag>_fret-step.h5
    f_ret = fret_val[0];
    fret_tag = "-step";
    if (env_fret && env_fret[0] != '\0')
      std::fprintf(
          stderr,
          "WARNING: PRIM_FRET_TABLE is set; PRIM_FF_RET='%s' is ignored\n",
          env_fret);
  } else if (env_fret && env_fret[0] != '\0') {
    if (!env_number::read("PRIM_FF_RET", f_ret, env_number::kPositive))
      return 1;
    if (f_ret != 1.0) {
      fret_tag = collapse_defaults::make_tag(env_fret, f_ret);
    }
  }

  // ── Optional: PRIM_JLW21 (Lyman-Werner intensity J_21, default 0.0) ──────
  // J_21 units: 10^-21 erg/s/cm^2/Hz/sr.  0.0 = no LW field (default).
  double jlw21 = kJLW21;
  const char* env_jlw21 = std::getenv("PRIM_JLW21");
  if (!env_number::read("PRIM_JLW21", jlw21, env_number::kNonNegative))
    return 1;
  // Tag: "." → "p"; zero → empty (no suffix)
  std::string jlw_tag;
  if (jlw21 != 0.0) {
    jlw_tag = collapse_defaults::make_tag(env_jlw21, jlw21);
  }

  // ── Optional: PRIM_ABUNDANCE_SET (default: solar) ───────────────────────
  const char* env_abund = std::getenv("PRIM_ABUNDANCE_SET");
  const std::string abundance_set =
      (env_abund && env_abund[0] != '\0') ? std::string(env_abund) : "solar";
  arche::abundance::PrimordialSet abund{};
  try {
    abund = arche::abundance::get_primordial_set(abundance_set);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 1;
  }
  // ── Optional: PRIM_YHE — initial He/H number ratio (default: the abundance
  //    set's 8.33e-2).  Checked before the first step.
  if (!collapse_driver::read_yhe_env("PRIM_YHE", abund.yHe)) return 1;
  // ── Optional: PRIM_YD — initial D/H number ratio (default: the abundance
  //    set's 2.58e-5).  Same reader as PRIM_YHE (finite, >= 0).  The constant
  //    mass per H nucleus ignores D (core/state.h), so no PRIM_MASS_PER_H check.
  if (!collapse_driver::read_yhe_env("PRIM_YD", abund.yD)) return 1;

  // ── Optional: PRIM_MASS_PER_H — mass per H nucleus: constant (default) or
  //    composition (core/state.h, MassPerH).  Checked before the first step.
  arche::MassPerH mass_per_h = arche::MassPerH::Constant;
  if (!collapse_driver::read_mass_per_h_env("PRIM_MASS_PER_H", mass_per_h))
    return 1;
  if (mass_per_h != arche::MassPerH::Constant)
    std::printf("=== mass per H nucleus: %s (PRIM_MASS_PER_H) ===\n",
                collapse_driver::mass_per_h_name(mass_per_h));
  if (!collapse_driver::check_yhe_mass_per_h("PRIM_YHE", "PRIM_MASS_PER_H",
                                             abund.yHe, arche::zero_metal::yHe,
                                             mass_per_h))
    return 1;

  // ── Optional: PRIM_H2HEAT_NCR — critical density of the H2 formation
  //    heating (cascade, the default = ChemParams{}, omukai2000, the default
  //    before, lique2015, lique2015_extrap, lique2015_l20;
  //    cooling/h2_formation_heating.h).  Checked before the first step.
  arche::H2HeatNcr h2heat_ncr = arche::ChemParams{}.h2heat_ncr;
  if (!collapse_driver::read_h2heat_ncr_env("PRIM_H2HEAT_NCR", h2heat_ncr))
    return 1;
  if (h2heat_ncr != arche::H2HeatNcr::Omukai2000)
    std::printf("=== H2 formation heating n_cr: %s (PRIM_H2HEAT_NCR) ===\n",
                arche::h2heat_ncr_name(h2heat_ncr));
  // PRIM_H2HEAT_CASCADE_* — sub-options of cascade (no grains in this app).
  arche::H2HeatCascade h2heat_cascade{};
  if (!collapse_driver::read_h2heat_cascade_env("PRIM", h2heat_ncr, false,
                                                h2heat_cascade))
    return 1;
  if (h2heat_ncr == arche::H2HeatNcr::Cascade)
    std::printf("=== H2 formation heating cascade: %s ===\n",
                arche::h2heat_cascade_description(h2heat_cascade).c_str());

  // ── Optional: PRIM_LW_SPECTRUM, PRIM_LW_TBB — spectral shape of the H-
  //    photodetachment (kinetics/lw_spectrum.h).  Checked before the first step.
  collapse_driver::LwSpectrumChoice lw_spectrum{};
  if (!collapse_driver::read_lw_spectrum_env("PRIM", lw_spectrum)) return 1;
  if (lw_spectrum.shape != arche::LwSpectrum::Flat)
    std::printf("=== LW spectrum: %s (PRIM_LW_SPECTRUM) ===\n",
                collapse_driver::lw_spectrum_description(lw_spectrum).c_str());

  // ── Optional: PRIM_XNH0 [cm^-3] (initial H number density) ──────────────
  double nH0 = kXnH0;
  if (!env_number::read("PRIM_XNH0", nH0, env_number::kPositive)) return 1;

  // ── Optional: PRIM_TK0 [K] (initial gas temperature) ─────────────────────
  double T_K0 = kTK0;
  if (!env_number::read("PRIM_TK0", T_K0, env_number::kPositive)) return 1;

  // ── Optional: PRIM_YE0 (initial electron / H+ fraction) ──────────────────
  double ye0 = kYe0;
  if (!env_number::read("PRIM_YE0", ye0, env_number::kBelowOne)) return 1;

  // ── Optional: PRIM_YH2 (initial H2 fraction) ─────────────────────────────
  double y_H2_init = kYH2;
  if (!env_number::read("PRIM_YH2", y_H2_init, env_number::kBelowHalf))
    return 1;

  // ── Optional: PRIM_YHD (initial HD fraction) ─────────────────────────────
  double y_HD_init = kYHD;
  if (!env_number::read("PRIM_YHD", y_HD_init, env_number::kNonNegative))
    return 1;

  // ── Optional: PRIM_OUTPUT_STRIDE (write every N-th step to HDF5) ─────────
  int output_stride = kOutputStride;  // default: 10
  if (!env_number::read_int("PRIM_OUTPUT_STRIDE", output_stride, 1)) return 1;

  // ── Optional: PRIM_MAX_ITER (maximum integration steps) ──────────────────
  int max_iter = kItMax;  // default: 1000000
  if (!env_number::read_int("PRIM_MAX_ITER", max_iter, 1)) return 1;

  // ── Optional: PRIM_CR_ATTEN_COL_DENS [g cm^-2] ──────────────────────────
  double cr_atten_col_dens = kCrAttenuColDens;
  if (!env_number::read("PRIM_CR_ATTEN_COL_DENS", cr_atten_col_dens,
                        env_number::kPositiveOrInf))
    return 1;

  // ── Optional: PRIM_DT_FACTOR ─────────────────────────────────────────────
  double dt_factor = kDtFactor;
  if (!env_number::read("PRIM_DT_FACTOR", dt_factor, env_number::kPositive))
    return 1;

  // ── Optional: PRIM_DT_FACTOR_CHEM ────────────────────────────────────────
  double dt_factor_chem = kDtFactorChem;
  if (!env_number::read("PRIM_DT_FACTOR_CHEM", dt_factor_chem,
                        env_number::kPositive))
    return 1;

  // ── Optional: PRIM_DT_FACTOR_INIT ────────────────────────────────────────
  double dt_factor_init = kDtFactorInit;
  if (!env_number::read("PRIM_DT_FACTOR_INIT", dt_factor_init,
                        env_number::kPositive))
    return 1;

  // ── Optional: PRIM_N_INIT_STEPS ──────────────────────────────────────────
  int n_init_steps = kNInitSteps;
  if (!env_number::read_int("PRIM_N_INIT_STEPS", n_init_steps, 0)) return 1;

  // ── Optional: PRIM_XNH_STOP [cm^-3] ──────────────────────────────────────
  double nH_stop = kXnHStop;
  if (!env_number::read("PRIM_XNH_STOP", nH_stop, env_number::kPositive))
    return 1;

#ifdef ARCHE_XRAY
  // ── Optional: PRIM_ZETA_X [s^-1] (X-ray primary photoionization rate) ─────
  // 0.0 = no X-ray field (default).  Optically thin; no self-shielding.
  double zeta_X = 0.0;
  const char* env_zeta_X = std::getenv("PRIM_ZETA_X");
  if (!env_number::read("PRIM_ZETA_X", zeta_X, env_number::kNonNegative))
    return 1;

  // ── Optional: PRIM_E_X_EV [eV] (representative X-ray photon energy) ──────
  double E_X_eV = 300.0;
  if (!env_number::read("PRIM_E_X_EV", E_X_eV, env_number::kIonizesH)) return 1;

  // Tag: "." → "p"; zero → empty (no suffix)
  std::string zx_tag;
  if (zeta_X != 0.0) {
    zx_tag = collapse_defaults::make_tag(env_zeta_X, zeta_X);
  }
#endif  // ARCHE_XRAY

  std::printf(
      "=== PRIM_ZETA0=%s  tag=%s  f_ret=%g  fret_tag=%s  ff_gamma=%d"
      "  PRIM_REDSHIFT=%g  T_rad=%g K"
      "  abund=%s"
      "  J_LW21=%g  nH0=%g"
      "  T_K0=%g  y_e0=%g  y_H2=%g  y_HD=%g"
      "  stride=%d  max_iter=%d"
      "  cr_col=%g  dt_factor=%g  dt_factor_chem=%g  dt_factor_init=%g"
      "  n_init=%d  nH_stop=%g"
#ifdef ARCHE_XRAY
      "  ZETA_X=%g  E_X_EV=%g"
#endif
      " ===\n",
      env_zeta0, cr_tag.c_str(), f_ret, fret_tag.c_str(),
      static_cast<int>(ff_gamma), zred, T_rad, abund.name, jlw21, nH0, T_K0,
      ye0, y_H2_init, y_HD_init, output_stride, max_iter, cr_atten_col_dens,
      dt_factor, dt_factor_chem, dt_factor_init, n_init_steps, nH_stop
#ifdef ARCHE_XRAY
      ,
      zeta_X, E_X_eV
#endif
  );
  if (!fret_table_path.empty() && !ff_gamma)
    std::printf("  fret_table: %s  (%zu rows)\n", fret_table_path.c_str(),
                fret_nH.size());
  const char* env_bench = std::getenv("PRIM_BENCH");
  const bool bench_mode =
      (env_bench && env_bench[0] != '\0' && env_bench[0] != '0');

  RunCollapse(ye0, T_K0, y_H2_init, y_HD_init, zeta0, nH0, cr_tag, f_ret,
              fret_tag, T_rad, zred, zred_tag, abund, tbl, out_dir, jlw21,
              jlw_tag, cr_atten_col_dens, fret_nH, fret_val, fret_table_path,
              dt_factor, dt_factor_chem, dt_factor_init, n_init_steps, nH_stop,
              output_stride, max_iter, ff_gamma, bench_mode, ff_gamma_source,
              mass_per_h, h2heat_ncr, h2heat_cascade, lw_spectrum
#ifdef ARCHE_XRAY
              ,
              zeta_X, E_X_eV, zx_tag
#endif
  );

  return 0;
}

// Whatever the readers above do not refuse but the library or the file system does
// (std::invalid_argument of chem_full_step, a missing table, an output directory that
// cannot be created) ends the run like any other invalid setting.
int main() {
  try {
    return RunFromEnvironment();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 1;
  }
}
