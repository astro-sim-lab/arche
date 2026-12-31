// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// main.cc — one-zone gravitational collapse (metal_grain network)
//
// Single case per run; parameters are read from environment variables:
//   METAL_ZETA0          — unattenuated CR ionization rate [s^-1]  (required)
//   METAL_Z_METAL        — metallicity [Z_sun]  (required)
//   METAL_OUTDIR         — output directory
//                          (optional, default: results/metal/h5)
//   METAL_FF_RET         — free-fall retardation factor
//                          (optional, default: 1.0)
//   METAL_FRET_TABLE     — 2-column ASCII file: nH[cm^-3]  f_ret
//                          step-function table.  Rows sorted by ascending nH;
//                          comments with '#' allowed.  If set, METAL_FF_RET is
//                          ignored.  fret_tag = "-step"
//                          → output: collapse_CR<cr>_Z<z>_fret-step.h5
//   METAL_FF_GAMMA       — gamma-dependent collapse factor
//                          (flag; set to 1 to enable)
//                          Uses t_eff = t_ff / sqrt(1−f(γ))  (Higuchi+2018
//                          Eq.5-7), γ chosen by METAL_FF_GAMMA_SOURCE; see
//                          collapse_dynamics.h.  Overrides METAL_FF_RET
//                          and METAL_FRET_TABLE.  fret_tag = "-gamma"
//                          → output: collapse_CR<cr>_Z<z>_fret-gamma.h5
//   METAL_FF_GAMMA_SOURCE — γ passed to f(γ) (optional, case-insensitive):
//                          adiabatic (default) = the adiabatic index of the
//                          EOS, f not limited; effective = dlnP/dlnρ along the
//                          trajectory, f in [0, 0.95], free fall until
//                          γ_eff < 1.  effective without METAL_FF_GAMMA, or an
//                          unknown name, stops the run before the first step
//                          (exit 1)
//   METAL_XNH0           — initial H number density [cm^-3]
//                          (optional, default: 0.1)
//   METAL_OUTPUT_STRIDE  — write every N-th step to HDF5
//                          (optional, default: 10)
//   METAL_MAX_ITER       — maximum integration steps
//                          (optional, default: 1000000)
//   METAL_CHEM_TABLE     — path to metal_grain.h5 chemistry table
//                          (optional, default: compile-time METAL_CHEM_TABLE)
//   METAL_JLW21          — Lyman-Werner radiation intensity J_21
//                          [10^-21 erg/s/cm^2/Hz/sr]
//                          (optional, default: 0.0 = no LW field)
//                          Activates H2/HD photodissociation and H-
//                          photodetachment.
//   METAL_LW_SPECTRUM    — spectral shape below 13.6 eV for the H-
//                          photodetachment (optional, case-insensitive): flat
//                          (default), powerlaw (nu^-1), blackbody (needs
//                          METAL_LW_TBB [K]).  J_LW21 stays the intensity at
//                          12.4 eV.  An unknown name, blackbody without
//                          METAL_LW_TBB, or METAL_LW_TBB without blackbody
//                          stops the run before the first step (exit 1)
//   METAL_CR_ATTEN_SECOND_FRAC — short-lived radionuclide fraction of the
//                                 unattenuated CR rate (optional, 0.076).
//   METAL_CR_METAL_BKGND — long-lived radionuclide rate per solar metallicity
//                          [s^-1] (optional, 1.4e-22).
//   METAL_SRA_RATE — optional scale of 7.6e-19 s^-1 for the short-lived term.
//   METAL_LRA_RATE — optional scale of 1.4e-22 Z s^-1 for the long-lived term.
//   A scale set with the coefficient of the same term (SRA_RATE with
//   CR_ATTEN_SECOND_FRAC, LRA_RATE with CR_METAL_BKGND) stops the run (exit 1).
//   Radionuclide rates follow Nakauchi et al. (2021), eqs. (13)-(14).
//   METAL_ABUNDANCE_SET  — abundance preset name
//                          (optional, default: solar)
//                          currently supported: solar, default
//   METAL_YHE            — initial He/H number ratio (optional, default: the
//                          preset's 8.33e-2); a finite value >= 0
//   METAL_MASS_PER_H     — mass per H nucleus (optional, case-insensitive):
//                          constant (default), composition.  Another name stops
//                          the run before the first step (exit 1)
//   METAL_GRAIN_BALANCE  — energy balance of the grain temperature (optional,
//                          case-insensitive): emitter_field (default),
//                          tgas_field (the default before); omukai2005 is
//                          disabled (cooling/cooling_grain.h).
//                          Another name stops the run before the first step
//                          (exit 1)
//   METAL_PHOTO_REVERSE_FIELD — radiation field of the photon-emitting reverse
//                          reactions (optional, case-insensitive): mix
//                          (default), tgas (the default before).  Another name
//                          stops the run before the first step (exit 1)
//   METAL_H2HEAT_NCR     — critical density of the H2 formation heating
//                          (optional, case-insensitive): cascade (default),
//                          omukai2000 (the default before), lique2015,
//                          lique2015_extrap, lique2015_l20.  Another name
//                          stops the run before the first step (exit 1)
//   METAL_H2HEAT_CASCADE_{SPLIT, GRAIN, GRAIN_WEIGHTS, HIGHV, ROT, XROT, LOWT}
//                        — sub-options of METAL_H2HEAT_NCR=cascade
//                          (docs/parameters.md).  An unknown name, malformed
//                          weights, or a non-default value without
//                          METAL_H2HEAT_NCR=cascade stops the run before the
//                          first step (exit 1)
//   METAL_WATER_CHAIN_RATES — coefficients of reactions 348, 377, 410 (H2 + O+,
//                          OH+, H2O+; optional, case-insensitive): default,
//                          rate22.  Another name stops the run before the
//                          first step (exit 1)
//
// HDF5 layout (root-level datasets):
//   y          (N_rows, N_sp) float64 — species abundances / nH (N_sp = 95;
//              44 for the minimal build)
//   nH        (N_rows,)   — H number density [cm^-3]
//   T_K        (N_rows,)   — gas temperature [K]
//   T_gr_K     (N_rows,)   — grain temperature [K]
//   rho        (N_rows,)   — mass density [g/cm^3]
//   Lambda_net  (N_rows,)   — net cooling [erg g^-1 s^-1]
//   Lambda_line (N_rows,)   — total line cooling
//   Lambda_cnt  (N_rows,)   — total continuum cooling (grain + gas)
//   Lambda_gr   (N_rows,)   — grain continuum cooling
//   Lambda_gas  (N_rows,)   — gas continuum cooling, from the tabulated mean
//              opacity (default) or, with METAL_CONT_EMISSION=abundances_tau,
//              at the cell's abundances (docs/output_schema.md)
//   Lambda_chem   (N_rows,)   — chemical cooling
//   Gamma_cmp   (N_rows,)   — compressional heating
//   Lambda_H2   (N_rows,)   — H2 line cooling
//   Lambda_HD   (N_rows,)   — HD line cooling
//   Lambda_Lya  (N_rows,)   — Lyman-alpha cooling
//   Lambda_CO   (N_rows,)   — CO line cooling
//   Lambda_OH   (N_rows,)   — OH line cooling
//   Lambda_H2O  (N_rows,)   — H2O line cooling
//   Lambda_CII  (N_rows,)   — CII line cooling
//   Lambda_CI   (N_rows,)   — CI line cooling
//   Lambda_OI   (N_rows,)   — OI line cooling
//   Gamma_CR    (N_rows,)   — CR ionization heating
//   t_ff       (N_rows,)   — true free-fall time [s]  (= t_eff / f_ret)
//   t_cool     (N_rows,)   — cooling time [s]
//   t_chem     (N_rows,)   — chemistry timescale [s]
//   tau_cnt    (N_rows,)   — continuum optical depth
//   lambda_J    (N_rows,)   — Jeans length [cm]
//   M_J        (N_rows,)   — Jeans mass [g], (pi/6) rho lambda_J^3
//                             (sphere of diameter lambda_J)
//   B_cr       (N_rows,)   — critical magnetic field [G],
//                             (4 pi G M_J rho / lambda_J)^(1/2)
//   y_plus     (N_rows,)   — total positive charge fraction
//   y_minus    (N_rows,)   — total negative charge fraction
//   charge_imbal (N_rows,) — |y+−y−|/(y++y−)
//   t, t_eff, gamma_eff, f_gamma (N_rows,) — METAL_FF_GAMMA mode with the
//              effective source only: elapsed time [s], collapse time t_eff
//              [s], γ_eff (NaN before its window fills), f used in t_eff
//   step       (N_rows,)   int32 — step number (every 10 steps)
//
//   Attributes (root):
//     f_ret        — free-fall retardation factor (initial value; 1.0 =
//     standard free-fall) f_ret_table  — path to f_ret step-function table file
//     (absent if not used) ff_collapse_mode — "gamma" when METAL_FF_GAMMA mode
//     is active (absent otherwise)
//     mass_per_h — "composition (...)" when METAL_MASS_PER_H=composition
//     (absent otherwise); ic_y_He — when METAL_YHE moved He/H off the preset
//     grain_balance — "<name> (...)" when METAL_GRAIN_BALANCE is not tgas_field
//     (the default emitter_field included; absent = tgas_field)
//     photo_reverse_field — "mix (...)" when METAL_PHOTO_REVERSE_FIELD=mix
//     (the default; absent = tgas)
//     h2heat_ncr — "<name> (...)" when METAL_H2HEAT_NCR is not omukai2000
//     (the default cascade included; absent = omukai2000)
//     h2heat_cascade — the sub-options and the sha256 of the tables when
//     METAL_H2HEAT_NCR=cascade (absent otherwise)
//     lw_cross_shield — "none" when METAL_LW_CROSS_SHIELD=none (absent otherwise = wg11)
//     photo_reverse_levels — "lte" when METAL_PHOTO_REVERSE_LEVELS=lte (absent
//     otherwise = populations)
//     hd_cooling — "ncr" (default) or "lipovka2005" (METAL_HD_COOLING); always written
//     (absent = a file written before the option, lipovka2005)
//     dplus_h2_rate — "constant", "langevin" or "faure2024" (METAL_DPLUS_H2_RATE) when
//     it is not ga08 (absent otherwise = ga08)
//     lw_spectrum, Hm_photodetach — the shape and the H- photodetachment
//     factor when METAL_LW_SPECTRUM is not flat (absent otherwise)
//     water_chain_rates — "rate22 (...)" when METAL_WATER_CHAIN_RATES=rate22
//     (absent otherwise = default)
//     fs_collision_coef — the five choices with their sources when one of
//     METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_* is not the default (absent
//     otherwise)
//     ff_gamma_source — "adiabatic" or "effective" (METAL_FF_GAMMA mode only;
//     absent in files of earlier versions = adiabatic)
//     ff_gamma_window_dex, ff_gamma_samples_per_window, ff_gamma_f_max,
//     ff_gamma_n_steps, ff_gamma_n_unfilled, ff_gamma_n_free_fall,
//     ff_gamma_free_fall_end_nH, ff_gamma_n_capped, ff_gamma_n_above_4_3,
//     ff_gamma_n_ranges_above_4_3, ff_gamma_ranges_above_4_3,
//     ff_gamma_n_above_4_3_free_fall, ff_gamma_ranges_above_4_3_free_fall,
//     ff_gamma_n_nonfinite_skipped — γ_eff estimator
//     settings and per-step record (FfGammaCollapse in collapse_dynamics.h);
//     METAL_FF_GAMMA mode with the effective source only

#include <hdf5.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "api/arche_api.h"  // non-template facade: MetalCell, chem_full_step_metal
#include "collapse_defaults.h"
#include "collapse_driver.h"
#include "collapse_dynamics.h"
#include "env_number.h"
#include "metal_ionization.h"
#include "core/hdf5_utils.h"
#include "solve/chemistry.h"  // kernel helpers still used: c_H2, detail::, xray::
#include <cstdlib>

// With METAL_SAHA_NT_TOL=<x> (x > 0), the solver
// takes the Saha regime above ChemParams::saha_threshold_nH even with cosmic rays when
// their estimated shift of y_e at the Saha state is at most x
// (ChemParams::saha_nonthermal_tol). Unset = the library default; 0 = never with zeta > 0.
static double SahaNonthermalTol() {
  static const double tol = env_number::from_env(
      "METAL_SAHA_NT_TOL", arche::ChemParams{}.saha_nonthermal_tol,
      env_number::kNonNegativeOrInf);
  return tol;
}

// METAL_USE_SAHA=0 solves the kinetic network by Newton
// at every density (ChemParams::use_saha); METAL_SAHA_NH=<nH> moves the Saha threshold
// (ChemParams::saha_threshold_nH, default 1e18 cm^-3).
static bool UseSaha() {
  static const bool on = [] {
    const char* e = std::getenv("METAL_USE_SAHA");
    return !(e != nullptr && std::string(e) == "0");
  }();
  return on;
}
// METAL_RTOL / METAL_ATOL / METAL_RTOL_T override the
// error-controlled integrator's weights (ChemParams::rtol / atol / rtol_T). Unset = the
// library defaults.
static double TolFromEnv(const char* name, double fallback) {
  return env_number::from_env(name, fallback, env_number::kPositive);
}

static double SahaThresholdNH() {
  static const double nh =
      env_number::from_env("METAL_SAHA_NH", 1.0e18, env_number::kPositive);
  return nh;
}

namespace {

// ─── compile-time network variant (full vs. compact "minimal") ───────────────
// Both builds drive their model through the libarche facade (api/arche_api.h):
// the full build uses Nakauchi2021 (MetalCell), the reduced build
// (-DARCHE_METAL_MINIMAL) uses the compact 44-species / 103+10-reaction
// Nakauchi2021_Minimal (MetalMinimalCell).  Each variant defines its species
// count (kNSp), species-index enum (AppSp), cell/state/step entry points,
// reaction-table type (AppTable) and creator, the charge/EOS reductions that
// differ by species set, plus the HDF5 `network` label, species list and an
// output-filename tag.
#ifdef ARCHE_METAL_MINIMAL
using AppCell = arche::MetalMinimalCell;
using AppTable = arche::MetalMinimalTable;
using AppCellPtr = arche::MetalMinimalCellPtr;
using AppTablePtr = arche::MetalMinimalTablePtr;
using AppSp = arche::metal_grain_minimal::Sp;
using AppSpecies = arche::metal_grain_minimal::Species;
using AppModel = arche::Nakauchi2021_Minimal;
constexpr int kNSp = arche::metal_grain_minimal::N_sp;  // 44
inline AppCellPtr AppCellCreateOwned() {
  return arche::metal_minimal_cell_create_owned();
}
inline arche::ChemStateMetalMinimal& AppCellState(AppCell& cell) {
  return arche::metal_minimal_cell_state(cell);
}
inline AppTablePtr AppTableCreate(const std::string& path) {
  return arche::load_metal_minimal_table_owned(path);
}
inline arche::ChemFullRates AppChemFullStep(AppCell& cell, double dt,
                                            const arche::ChemParams& params,
                                            const arche::ChemShielding& shield,
                                            const AppTable& tbl) {
  return arche::chem_full_step_metal_minimal(cell, dt, params, shield, tbl);
}
inline int AppTableNInvariants(const AppTable& tbl) {
  return arche::metal_minimal_table_n_invariants(tbl);
}
// Net positive / negative charge carried by the compact ion set (the same ions
// the compact Saha balances; no He++, higher C/O ions, K, Na or Gr2+).
inline double AppChargePlus(const std::array<double, kNSp>& y) {
  return y[AppSp::Hp] + y[AppSp::H2p] + y[AppSp::H3p] + y[AppSp::Hep] +
         y[AppSp::Dp] + y[AppSp::Cp] + y[AppSp::Op] + y[AppSp::OHp] +
         y[AppSp::H2Op] + y[AppSp::HCOp] + y[AppSp::H3Op] + y[AppSp::Lip] +
         y[AppSp::Mgp] + y[AppSp::Grp];
}
inline double AppChargeMinus(const std::array<double, kNSp>& y) {
  return y[AppSp::e] + y[AppSp::Hm] + y[AppSp::Grm] + 2.0 * y[AppSp::Gr2m];
}
constexpr const char* kNetworkLabel =
    "metal_grain_minimal N_sp=44 N_react=113 "
    "(Nakauchi2021 minimal: compact 44-species / 103+10-reaction network)";
constexpr const char* kOutputTag = "_min";
constexpr const char* kSpeciesCsv =
    "H,H2,e-,H+,H2+,H3+,H-,He,He+,D,HD,D+,"
    "C,CH,CH2,C+,O,O2,OH,CO,H2O,HCO,O+,OH+,H2O+,HCO+,H3O+,"
    "Li,Li+,Mg,Mg+,Gr,Gr+,Gr-,Gr2-,"
    "O(gr),OH(gr),CO(gr),H2O(gr),C(gr),"
    "C(s),O(s),Mg(s),Gr_v";
#else
using AppCell = arche::MetalCell;
using AppTable = arche::MetalTable;
using AppCellPtr = arche::MetalCellPtr;
using AppTablePtr = arche::MetalTablePtr;
using AppSp = arche::metal_grain::Sp;
using AppSpecies = arche::metal_grain::Species;
using AppModel = arche::Nakauchi2021;
constexpr int kNSp = arche::metal_grain::N_sp;  // 89
inline AppCellPtr AppCellCreateOwned() {
  return arche::metal_cell_create_owned();
}
inline arche::ChemStateMG& AppCellState(AppCell& cell) {
  return arche::metal_cell_state(cell);
}
inline AppTablePtr AppTableCreate(const std::string& path) {
  return arche::load_metal_table_owned(path);
}
inline arche::ChemFullRates AppChemFullStep(AppCell& cell, double dt,
                                            const arche::ChemParams& params,
                                            const arche::ChemShielding& shield,
                                            const AppTable& tbl) {
  return arche::chem_full_step_metal(cell, dt, params, shield, tbl);
}
inline int AppTableNInvariants(const AppTable& tbl) {
  return arche::metal_table_n_invariants(tbl);
}
inline double AppChargePlus(const std::array<double, kNSp>& y) {
  return y[3] + y[4] + y[5] + y[8] + y[10] + y[13] + y[14] + y[22] + y[23] +
         y[24] + y[25] + y[26] + y[27] + y[28] + y[39] + y[40] + y[41] + y[42] +
         y[43] + y[44] + y[45] + y[46] + y[47] + y[48] + y[49] + y[52] + y[54] +
         y[58] + y[60] + y[62] + y[64] + 2.0 * (y[9] + y[55] + y[65]) +
         3.0 * y[56];
}
inline double AppChargeMinus(const std::array<double, kNSp>& y) {
  return y[2] + y[6] + y[15] + y[53] + y[66] + 2.0 * y[67];
}
constexpr const char* kNetworkLabel = "metal_grain N_sp=95 N_react=1200";
constexpr const char* kOutputTag = "";
constexpr const char* kSpeciesCsv =
    "H,H2,e-,H+,H2+,H3+,H-,He,He+,He++,HeH+,"
    "D,HD,D+,HD+,D-,"
    "C,C2,CH,CH2,CH3,CH4,C+,C2+,CH+,CH2+,CH3+,CH4+,CH5+,"
    "O,O2,OH,CO,H2O,HCO,HO2,CO2,H2CO,H2O2,"
    "O+,O2+,OH+,CO+,H2O+,HCO+,O2H+,H3O+,H2CO+,HOCO+,H2COH+,"
    "Li,LiH,Li+,Li-,LiH+,Li++,Li+++,"
    "K,K+,Na,Na+,Mg,Mg+,"
    "Gr,Gr+,Gr2+,Gr-,Gr2-,"
    "H(gr),H(ch),H2(gr),D(gr),D(ch),HD(gr),"
    "O(gr),O2(gr),OH(gr),CO(gr),CO2(gr),H2O(gr),"
    "HO2(gr),H2O2(gr),HCO(gr),H2CO(gr),"
    "C(gr),CH(gr),CH2(gr),CH3(gr),CH4(gr),"
    "C(s),O(s),Mg(s),Na(s),K(s),Gr_v";
#endif

// Text of the root attribute water_chain_rates (METAL_WATER_CHAIN_RATES), written only
// for rate22.
constexpr const char* kWaterChainRate22Attr =
    "rate22 (UMIST RATE22 #3281 reaction 348, #3284 reaction 377, #3257 reaction "
    "410, applied at every temperature)";

// ─── physical constants (CGS) — from collapse_defaults.h ─────────────────────
using collapse_defaults::kGGrav;
using collapse_defaults::kKB;
using collapse_defaults::kMp;
using collapse_defaults::kPi;

// ─── CMB / integration control / exit — from collapse_defaults.h ─────────────
using collapse_defaults::ExitReason;
using collapse_defaults::kDtFactor;
using collapse_defaults::kDtFactorChem;
using collapse_defaults::kDtFactorInit;
using collapse_defaults::kNInitSteps;
using collapse_defaults::kTCMB0;
using collapse_defaults::kXnHStop;

// Effective CR desorption spike temperature [K]
constexpr double kTcrDesorp = 70.0;

// ─── MRN grain size distribution parameters ──────────────────────────────────
// Bipartite power-law: n(a) ∝ a^{-3.5} (a_min..a_mid), a^{-5.5} (a_mid..a_max)
constexpr double kGrAMin = arche::metal_grain::mrn_a_min;
constexpr double kGrAMid = arche::metal_grain::mrn_a_mid;
constexpr double kGrAMax = arche::metal_grain::mrn_a_max;
constexpr double kGrInd1 = arche::metal_grain::mrn_ind1;
constexpr double kGrInd2 = arche::metal_grain::mrn_ind2;
constexpr double kGrNorm = arche::metal_grain::mrn_norm_zsun;

// ─── Initial gas-phase element fractions ─────────────────────────────────────
// (1 - fraction) is initially locked in grain mantles
constexpr double kCgasFrac = arche::metal_grain::c_gas_frac_default;
constexpr double kOgasFrac = arche::metal_grain::o_gas_frac_default;
constexpr double kMggasFrac = arche::metal_grain::mg_gas_frac_default;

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
using collapse_defaults::kZmetal;
using collapse_defaults::kZred;

// ─────────────────────────────────────────────────────────────────────────────
// OutputRow — one record (every 10 steps) buffered before HDF5 write
// ─────────────────────────────────────────────────────────────────────────────
struct OutputRow {
  int step;
  std::array<double, kNSp> y;
  double nH, T_K, T_gr_K, rho;
  double Lambda_net, Lambda_line, Lambda_cnt, Lambda_gr, Lambda_gas;
  double Lambda_chem, Gamma_cmp;
  double Lambda_H2, Lambda_HD, Lambda_Lya;
  double Lambda_CO, Lambda_OH, Lambda_H2O;
  double Lambda_CII, Lambda_CI, Lambda_OI;
  double Gamma_CR;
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
                   const std::string& z_tag, const std::vector<OutputRow>& rows,
                   double zeta0, double Z_metal, double f_ret, double zeta_sra,
                   double zeta_lra, double T_rad, double zred, double T_K0_ic,
                   double y_e0_ic, double y_H2_ic, double y_HD_ic,
                   double jlw21 = 0.0, const std::string& fret_table_path = "",
                   bool ff_gamma = false, bool ff_gamma_effective = false) {
  const hsize_t N = static_cast<hsize_t>(rows.size());
  const hsize_t Nsp = static_cast<hsize_t>(kNSp);

  // ── Root attributes ───────────────────────────────────────────────────────
  {
    char desc[160];
    std::snprintf(desc, sizeof(desc), "metal_grain one-zone collapse CR%s Z%s",
                  cr_tag.c_str(), z_tag.c_str());
    H5WriteStrAttr(fid, "description", std::string(desc));
  }
  H5WriteIntAttr(fid, "schema_version", collapse_defaults::kOutputSchemaVersion);
  H5WriteStrAttr(fid, "cr_tag", cr_tag);
  H5WriteStrAttr(fid, "z_tag", z_tag);
  H5WriteDblAttr(fid, "zeta0_cgs", zeta0);
  H5WriteDblAttr(fid, "Z_metal", Z_metal);
  H5WriteDblAttr(fid, "f_ret", f_ret);
  H5WriteDblAttr(fid, "zeta_sra_cgs", zeta_sra);
  H5WriteDblAttr(fid, "zeta_lra_cgs", zeta_lra);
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
  dump1d("T_gr_K", [](const OutputRow& r) { return r.T_gr_K; });
  dump1d("rho", [](const OutputRow& r) { return r.rho; });
  dump1d("Lambda_net", [](const OutputRow& r) { return r.Lambda_net; });
  dump1d("Lambda_line", [](const OutputRow& r) { return r.Lambda_line; });
  dump1d("Lambda_cnt", [](const OutputRow& r) { return r.Lambda_cnt; });
  dump1d("Lambda_gr", [](const OutputRow& r) { return r.Lambda_gr; });
  dump1d("Lambda_gas", [](const OutputRow& r) { return r.Lambda_gas; });
  dump1d("Lambda_chem", [](const OutputRow& r) { return r.Lambda_chem; });
  dump1d("Gamma_cmp", [](const OutputRow& r) { return r.Gamma_cmp; });
  dump1d("Lambda_H2", [](const OutputRow& r) { return r.Lambda_H2; });
  dump1d("Lambda_HD", [](const OutputRow& r) { return r.Lambda_HD; });
  dump1d("Lambda_Lya", [](const OutputRow& r) { return r.Lambda_Lya; });
  dump1d("Lambda_CO", [](const OutputRow& r) { return r.Lambda_CO; });
  dump1d("Lambda_OH", [](const OutputRow& r) { return r.Lambda_OH; });
  dump1d("Lambda_H2O", [](const OutputRow& r) { return r.Lambda_H2O; });
  dump1d("Lambda_CII", [](const OutputRow& r) { return r.Lambda_CII; });
  dump1d("Lambda_CI", [](const OutputRow& r) { return r.Lambda_CI; });
  dump1d("Lambda_OI", [](const OutputRow& r) { return r.Lambda_OI; });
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
// Writes:  <out_dir>/collapse_CR<cr>_Z<z>.h5
//          <out_dir>/collapse_CR<cr>_Z<z>_fret<fr>.h5          (f_ret != 1.0)
//          <out_dir>/collapse_CR<cr>_Z<z>_fret<fr>_JLW<jlw>.h5  (+ J_LW21 != 0)
//          <out_dir>/collapse_CR<cr>_Z<z>_fret-gamma.h5        (ff_gamma mode)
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
    double zeta0, const std::string& cr_tag, double Z_metal,
    const std::string& z_tag, double f_ret_init, const std::string& fret_tag,
    double T_rad, double zred, const std::string& zred_tag,
    const arche::abundance::MetalSet& abund, const AppTable& tbl,
    const std::string& out_dir, double jlw21 = 0.0,
    const std::string& jlw_tag = "",
    const metal_ionization::Rates& ionization = {},
    double t_cr_desorp = kTcrDesorp,
    double nH0 = 1.0, double T_K0 = 1.0e2, double y_e0 = 1.0e-4,
    double y_H2_init = 6.0e-7, double y_HD_init = 4.0e-10,
    double c_gas_frac = kCgasFrac, double o_gas_frac = kOgasFrac,
    double mg_gas_frac = kMggasFrac, const std::vector<double>& fret_nH = {},
    const std::vector<double>& fret_val = {},
    const std::string& fret_table_path = "", double dt_factor = kDtFactor,
    double dt_factor_chem = kDtFactorChem,
    double dt_factor_init = kDtFactorInit, int n_init_steps = kNInitSteps,
    double nH_stop = kXnHStop, int output_stride = kOutputStride,
    int max_iter = kItMax, bool ff_gamma = false, bool bench_mode = false,
    FfGammaSource ff_gamma_source = FfGammaSource::Adiabatic,
    arche::MassPerH mass_per_h = arche::MassPerH::Constant,
    arche::GrainBalance grain_balance = arche::ChemParams{}.grain_balance,
    arche::PhotoReverseField photo_reverse_field =
        arche::ChemParams{}.photo_reverse_field,
    arche::H2HeatNcr h2heat_ncr = arche::ChemParams{}.h2heat_ncr,
    const arche::H2HeatCascade& h2heat_cascade = arche::H2HeatCascade{},
    const collapse_driver::LwSpectrumChoice& lw_spectrum = {},
    bool water_chain_rate22 = false,
    const arche::FsCollisionCoef& fs_coef = arche::FsCollisionCoef{}
#ifdef ARCHE_XRAY
    ,
    double zeta_X = 0.0, double E_X_eV = 300.0, const std::string& zx_tag = ""
#endif
) {
  // ── Metallicity-scaled abundances ─────────────────────────────────────────
  const double XC = abund.yC * Z_metal;
  const double XO = abund.yO * Z_metal;
#ifndef ARCHE_METAL_MINIMAL
  const double XKa = abund.yK * Z_metal;   // K / Na are absent from the compact
  const double XNa = abund.yNa * Z_metal;  // network
#endif
  const double XMg = abund.yMg * Z_metal;

  // ── Initial conditions ────────────────────────────────────────────────────
  const double nH1 = nH0;   // initial H number density [cm^-3]
  const double kT1 = T_K0;  // initial temperature [K]

  AppCellPtr cell = AppCellCreateOwned();
  auto& st = AppCellState(*cell);
  auto& y = st.y;

  const double y_H2 = y_H2_init;
  const double y_Dp = 0.0;
  const double y_HD = y_HD_init;
  const double y_Hp = y_e0;
  const double y_H = 1.0 - y_Hp - 2.0 * y_H2 - y_HD;
  if (y_H <= 0.0) {
    std::fprintf(stderr,
                 "ERROR: Invalid IC: y_H = 1 - y_e0(%.3g) - 2*y_H2(%.3g) - "
                 "y_HD(%.3g) = %.3g <= 0\n",
                 y_Hp, y_H2, y_HD, y_H);
    std::exit(1);
  }
  const double y_D = abund.yD - y_Dp - y_HD;

  // clang-format off
  y[AppSp::H] = y_H;                  // H
  y[AppSp::H2] = y_H2;                // H2
  y[AppSp::Hp] = y_Hp;                // H+
  y[AppSp::He] = abund.yHe;           // He
  y[AppSp::D] = y_D;                  // D
  y[AppSp::HD] = y_HD;                // HD
  y[AppSp::Dp] = y_Dp;                // D+
  y[AppSp::Lip] = abund.yLi;          // Li+
  y[AppSp::C] = XC * c_gas_frac;      // CI
  y[AppSp::O] = XO * o_gas_frac;      // OI
#ifndef ARCHE_METAL_MINIMAL
  y[AppSp::Kp] = 0.0;   // K+  (initially zero; absent from the compact network)
  y[AppSp::Nap] = 0.0;  // Na+ (initially zero; absent from the compact network)
#endif
  y[AppSp::Mgp] = XMg * mg_gas_frac;  // Mg+
  // clang-format on
  // e- = sum of positive ions
#ifdef ARCHE_METAL_MINIMAL
  y[AppSp::e] = y_Hp + y_Dp + abund.yLi + y[AppSp::Mgp];
#else
  y[AppSp::e] =
      y_Hp + y_Dp + abund.yLi + y[AppSp::Kp] + y[AppSp::Nap] + y[AppSp::Mgp];
#endif

  // Metals locked in the dust initially.  The library releases them as the grains
  // evaporate (solve/grain_evaporation.h).
  y[AppSp::C_s] = XC * (1.0 - c_gas_frac);
  y[AppSp::O_s] = XO * (1.0 - o_gas_frac);
  y[AppSp::Mg_s] = XMg * (1.0 - mg_gas_frac);
#ifndef ARCHE_METAL_MINIMAL
  y[AppSp::K_s] = XKa;  // K / Na are absent from the compact network
  y[AppSp::Na_s] = XNa;
#endif

  // Mass per H nucleus m_H / m_p (METAL_MASS_PER_H): the constant 1 + 4 * 8.33e-2,
  // or sum_i A_i y_i of y (the gas, the ices and the metals locked in the dust;
  // the grain charge states count 0), which the reactions and the grain release
  // conserve (recomputed after each step, as chem_full_step does at its start).
  double mH = collapse_driver::mass_per_h_of<AppSpecies>(y, mass_per_h);

  // MRN grain abundance per H nucleus: yGr = Z_metal * kGrNorm * m_H,const / <vol>.
  // kGrNorm is a grain volume per gram of gas of the reference composition
  // (m_H,const = kMassPerHConstant m_p), and Z_metal fixes the dust per H
  // nucleus as it fixes the metals (XC, XO, ... above), so y_Gr does not depend
  // on the cell's m_H (arche::dust_per_gram_factor).
  // Bipartite power-law: a^{-kGrInd1} (kGrAMin..kGrAMid), a^{-kGrInd2}
  // (kGrAMid..kGrAMax)
  double yGr = 0.0;
  if (Z_metal > 0.0) {
    double sum_ana = std::pow(kGrAMid, kGrInd1) *
                         (std::pow(kGrAMid, 1.0 - kGrInd1) -
                          std::pow(kGrAMin, 1.0 - kGrInd1)) /
                         (1.0 - kGrInd1) +
                     std::pow(kGrAMid, kGrInd2) *
                         (std::pow(kGrAMax, 1.0 - kGrInd2) -
                          std::pow(kGrAMid, 1.0 - kGrInd2)) /
                         (1.0 - kGrInd2);
    double ave_gr_vol = std::pow(kGrAMid, kGrInd1) *
                            (std::pow(kGrAMid, 4.0 - kGrInd1) -
                             std::pow(kGrAMin, 4.0 - kGrInd1)) /
                            (4.0 - kGrInd1) +
                        std::pow(kGrAMid, kGrInd2) *
                            (std::pow(kGrAMax, 4.0 - kGrInd2) -
                             std::pow(kGrAMid, 4.0 - kGrInd2)) /
                            (4.0 - kGrInd2);
    ave_gr_vol = (ave_gr_vol / sum_ana) * (4.0 * kPi / 3.0);
    yGr = Z_metal * kGrNorm * arche::kMassPerHConstant * kMp / ave_gr_vol;
  }
  y[AppSp::Gr] = yGr;  // Gr (neutral grain)

  // ── Thermodynamic state ───────────────────────────────────────────────────
  double rho = (mH * kMp) * nH1;
  double nH = nH1;
  double T_K = kT1;
  double p = (1.0 + abund.yHe) * nH1 * kKB * kT1;

  // Free-particle sums for the EOS.  The full network adds He++ (compact has
  // no He++ species); the += continues the same left-to-right fold.
  double mu_denom = y[AppSp::H] + y[AppSp::H2] + y[AppSp::e] + y[AppSp::Hp] +
                    y[AppSp::He] + y[AppSp::Hep];
  double mono =
      y[AppSp::H] + y[AppSp::e] + y[AppSp::Hp] + y[AppSp::He] + y[AppSp::Hep];
#ifndef ARCHE_METAL_MINIMAL
  mu_denom += y[AppSp::Hepp];
  mono += y[AppSp::Hepp];
#endif
  double mu = mH / mu_denom;
  double gamma =
      1.0 + mH /
                (mu * (1.5 * mono + arche::c_H2(T_K) * y[AppSp::H2]));
  double e = arche::thermo::specific_internal_energy(
      arche::thermo::make_eos_composition<AppModel>(y, mH), T_K);

  double T_gr_K = T_rad;
  // Grain volume at the initial grain temperature, relative to T -> 0: the start of
  // the running minimum the evaporation follows.
  y[AppSp::Gr_v] =
      arche::detail::vol_gr(rho, T_gr_K) / arche::detail::vol_gr(rho, 0.0);

  // ── Chemistry parameters ──────────────────────────────────────────────────
  arche::ChemParams params{};
  params.T_rad = T_rad;
  params.zeta = zeta0;
  params.saha_nonthermal_tol = SahaNonthermalTol();
  params.use_saha = UseSaha();
  params.saha_threshold_nH = SahaThresholdNH();
  params.rtol = TolFromEnv("METAL_RTOL", params.rtol);
  params.atol = TolFromEnv("METAL_ATOL", params.atol);
  params.rtol_T = TolFromEnv("METAL_RTOL_T", params.rtol_T);
  params.Z_metal = Z_metal;
  params.T_gr_K = T_gr_K;
  params.T_cr_desorp = t_cr_desorp;
  params.mass_per_h = mass_per_h;  // METAL_MASS_PER_H
  params.integrator = collapse_driver::integrator_from_env("METAL_INTEGRATOR");
  if (const char* emission = std::getenv("METAL_CONT_EMISSION"); emission && *emission) {
    const std::string_view choice(emission);
    if (choice == "abundances_tau") {
      params.cont_emission = arche::ContEmission::abundances_tau;
    } else if (choice != "lte_table") {
      std::fprintf(stderr, "ERROR: METAL_CONT_EMISSION must be lte_table or abundances_tau\n");
      std::exit(EXIT_FAILURE);
    }
  }
  params.cont_escape = collapse_driver::continuum_escape_from_env("METAL_CONT_ESCAPE");
  if (params.cont_escape == arche::ContEscape::smooth &&
      params.cont_emission != arche::ContEmission::abundances_tau) {
    std::fprintf(stderr, "ERROR: METAL_CONT_ESCAPE=smooth requires METAL_CONT_EMISSION=abundances_tau\n");
    std::exit(EXIT_FAILURE);
  }
  if (params.cont_emission == arche::ContEmission::abundances_tau &&
      (grain_balance != arche::GrainBalance::EmitterField ||
       photo_reverse_field != arche::PhotoReverseField::Mix)) {
    std::fprintf(stderr,
                 "ERROR: METAL_CONT_EMISSION=abundances_tau needs "
                 "METAL_GRAIN_BALANCE=emitter_field and "
                 "METAL_PHOTO_REVERSE_FIELD=mix\n");
    std::exit(1);
  }
  params.grain_balance = grain_balance;              // METAL_GRAIN_BALANCE
  params.lw_cross_shield =
      collapse_driver::lw_cross_shield_from_env("METAL_LW_CROSS_SHIELD");
  params.photo_reverse_levels =
      collapse_driver::photo_reverse_levels_from_env("METAL_PHOTO_REVERSE_LEVELS");
  params.hd_cooling = collapse_driver::hd_cooling_from_env("METAL_HD_COOLING");
  params.dplus_h2_rate =
      collapse_driver::dplus_h2_rate_from_env("METAL_DPLUS_H2_RATE");
  params.photo_reverse_field = photo_reverse_field;  // METAL_PHOTO_REVERSE_FIELD
  params.h2heat_ncr = h2heat_ncr;                    // METAL_H2HEAT_NCR
  params.h2heat_cascade = h2heat_cascade;            // METAL_H2HEAT_CASCADE_*
  params.water_chain_rate22 = water_chain_rate22;    // METAL_WATER_CHAIN_RATES
  params.fs_coef = fs_coef;  // METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_*

  // ── Scalar loop state ─────────────────────────────────────────────────────
  double t = 0.0;
  double dt = 1.0e-1;
  double t_chem = 1.0e-1;
  double t_cool = 0.0;
  double tau_cnt =
      0.0;  // continuum depth of the last step's end state (output)

  // Column densities
  double Nc_H = 0.0;
  double Nc_H2 = 0.0;
  double Nc_HD = 0.0;
  double Nc_CII = 0.0;
  double Nc_CI = 0.0;
  double Nc_OI = 0.0;
  double Nc_CO = 0.0;
  double Nc_H2O = 0.0;
  double Nc_OH = 0.0;

  // ── f_ret step-function table state ──────────────────────────────────────
  double f_ret = f_ret_init;
  int fret_idx = 0;
  const bool has_fret_tab = !fret_nH.empty();

  // ── HDF5 row buffer ───────────────────────────────────────────────────────
  std::vector<OutputRow> h5rows;
  h5rows.reserve(6000);

  std::printf("CR%s Z%s: zeta0=%g z=%g yGr=%g\n", cr_tag.c_str(), z_tag.c_str(),
              zeta0 / 1.0e-17, Z_metal, yGr);

  // ── Bench timing CSV ─────────────────────────────────────────────────────
  using Clock = std::chrono::high_resolution_clock;
  std::FILE* bench_fp = nullptr;
  if (bench_mode) {
    std::string bench_path =
        out_dir + "/bench_CR" + cr_tag + "_Z" + z_tag + ".csv";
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

    // ── Free-fall time & Jeans length ─────────────────────────────────────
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
    double lmbd_J = std::sqrt(kPi * kKB * T_K / (kGGrav * mu * kMp * rho));

    // ── Thermal velocities for column density ─────────────────────────────
    auto vD = [&](double mass_amu) {
      return std::sqrt(2.0 * kKB * T_K / (kMp * mass_amu));
    };
    // Every column is one-sided, from the centre of the core (a sphere of
    // diameter lambda_J) to its edge: radius lambda_J / 2, or the length
    // v_D / (dv/dr) = 3 v_D t_eff over which the flow shifts a line by its
    // Doppler width (homologous collapse, dv/dr = 1 / (3 t_eff)).
    const double r_core = 0.5 * lmbd_J;
    double lsh_H = std::min(r_core, 3.0 * vD(1.0) * t_eff);
    double lsh_H2 = std::min(r_core, 3.0 * vD(2.0) * t_eff);
    double lsh_HD = std::min(r_core, 3.0 * vD(3.0) * t_eff);
    double lsh_C = std::min(r_core, 3.0 * vD(12.0) * t_eff);
    double lsh_O = std::min(r_core, 3.0 * vD(16.0) * t_eff);
    double lsh_CO = std::min(r_core, 3.0 * vD(28.0) * t_eff);
    double lsh_H2O = std::min(r_core, 3.0 * vD(18.0) * t_eff);
    double lsh_OH = std::min(r_core, 3.0 * vD(17.0) * t_eff);

    Nc_H = y[AppSp::H] * nH * lsh_H;
    Nc_H2 = y[AppSp::H2] * nH * lsh_H2;
    Nc_HD = y[AppSp::HD] * nH * lsh_HD;
    Nc_CII = y[AppSp::Cp] * nH * lsh_C;  // C+
    Nc_CI = y[AppSp::C] * nH * lsh_C;    // C
    Nc_OI = y[AppSp::O] * nH * lsh_O;    // O
    Nc_CO = y[AppSp::CO] * nH * lsh_CO;
    Nc_H2O = y[AppSp::H2O] * nH * lsh_H2O;
    Nc_OH = y[AppSp::OH] * nH * lsh_OH;

    // ── Build shielding environment ───────────────────────────────────────
    arche::ChemShielding shield;
    shield.zeta = ionization.total(zeta0, rho * r_core, Z_metal);
    shield.Nc_H = Nc_H;
    shield.Nc_H2 = Nc_H2;
    shield.Nc_HD = Nc_HD;
    shield.Nc_CO = Nc_CO;
    shield.Nc_OH = Nc_OH;
    shield.Nc_H2O = Nc_H2O;
    shield.Nc_CII = Nc_CII;
    shield.Nc_CI = Nc_CI;
    shield.Nc_OI = Nc_OI;
    // The continuum depth (and with it the grain temperature) is resolved inside
    // chem_full_step from this column and the opacities of each state it evaluates.
    shield.cnt_column = rho * r_core;
    shield.J_LW21 = jlw21;
    shield.lw_spectrum = lw_spectrum.shape;
    shield.lw_Tbb_K = lw_spectrum.T_bb_K;
    shield.Hm_photodetach = lw_spectrum.Hm_photodetach;  // METAL_LW_SPECTRUM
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
    // Grain temperature is now returned; feed it back as the next step's
    // warm-start seed and keep the local copy for diagnostics/output.
    params.T_gr_K = rates.T_gr_K;
    tau_cnt = rates.tau_cnt;
    T_gr_K = params.T_gr_K;

    const double Lambda_line = rates.Lambda_line;
    const double Lambda_gr = rates.Lambda_gr;
    const double Lambda_gas_out = rates.Lambda_gas;
    const double Lambda_cnt = rates.Lambda_cnt;
    const double Lambda_ch = rates.Lambda_chem;
    const double Gamma_CR = rates.Gamma_CR;
    const double Lambda_net = rates.Lambda_net;

    t_chem = collapse_driver::compute_tchem<kNSp>(dt, y, y_prev);
    double Gamma_cmp = p / rho / t_eff;

    double MJ, B_cr;
    collapse_driver::compute_diagnostics(rho, lmbd_J, MJ, B_cr);

    // ── Charge accounting ─────────────────────────────────────────────────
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
      row.T_gr_K = T_gr_K;
      row.rho = rho;
      row.Lambda_net = Lambda_net;
      row.Lambda_line = Lambda_line;
      row.Lambda_cnt = Lambda_cnt;
      row.Lambda_gr = Lambda_gr;
      row.Lambda_gas = Lambda_gas_out;
      row.Lambda_chem = Lambda_ch;
      row.Gamma_cmp = Gamma_cmp;
      row.Lambda_H2 = rates.Lambda_H2;
      row.Lambda_HD = rates.Lambda_HD;
      row.Lambda_Lya = rates.Lambda_Lya;
      row.Lambda_CO = rates.Lambda_CO;
      row.Lambda_OH = rates.Lambda_OH;
      row.Lambda_H2O = rates.Lambda_H2O;
      row.Lambda_CII = rates.Lambda_CII;
      row.Lambda_CI = rates.Lambda_CI;
      row.Lambda_OI = rates.Lambda_OI;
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

    // ── Progress ──────────────────────────────────────────────────────────
    std::printf(
        "%7d %11.3E %11.3E %11.3E %11.3E %11.3E %11.3E"
        " %11.3E %11.3E %11.3E\n",
        it, zeta0 / 1.0e-17, Z_metal, nH, T_K, y[AppSp::e], y[AppSp::H2],
        y_plus, y_minus, charge_imbal);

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
  std::string exit_label = "metal collapse CR" + cr_tag + " Z" + z_tag;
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
  std::string h5_path = out_dir + "/collapse_CR" + cr_tag + "_Z" + z_tag;
  if (!fret_tag.empty()) h5_path += "_fret" + fret_tag;
  if (!jlw_tag.empty()) h5_path += "_JLW" + jlw_tag;
#ifdef ARCHE_XRAY
  if (!zx_tag.empty()) h5_path += "_ZX" + zx_tag;
#endif
  if (!zred_tag.empty()) h5_path += "_z" + zred_tag;
  h5_path += kOutputTag;  // "_min" for the compact metal variant
  h5_path += ".h5";
  hid_t fid = H5Create(h5_path);
  if (fid < 0) {
    std::fprintf(stderr, "ERROR: cannot create %s\n", h5_path.c_str());
    std::exit(1);  // no output file: the run failed
  }
  WriteHdf5File(fid, cr_tag, z_tag, h5rows, zeta0, Z_metal, f_ret_init,
                ionization.short_lived(zeta0), ionization.long_lived(Z_metal),
                T_rad, zred, T_K0, y_e0, y_H2_init,
                y_HD_init, jlw21, fret_table_path, ff_gamma, ffg_effective);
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
  // ic_y_He: only when METAL_YHE moved He/H off the abundance set's value.
  const bool mass_per_h_attr_ok =
      collapse_driver::write_mass_per_h_attr(fid, mass_per_h);
  // grain_balance, photo_reverse_field: likewise (missing = tgas_field, tgas).
  if (params.cont_emission == arche::ContEmission::abundances_tau &&
      !H5WriteStrAttr(fid, "cont_emission", "abundances_tau"))
    collapse_driver::fail_choice_attr(h5_path, "cont_emission", "abundances_tau", "lte_table");
  if (params.cont_emission == arche::ContEmission::abundances_tau ||
      params.cont_escape == arche::ContEscape::step) {
    const char* law = params.cont_escape == arche::ContEscape::step ? "step" : "smooth";
    if (!H5WriteStrAttr(fid, "cont_escape", law))
      collapse_driver::fail_choice_attr(h5_path, "cont_escape", law, "step");
  }
  const bool grain_balance_attr_ok =
      collapse_driver::write_grain_balance_attr(fid, grain_balance);
  const bool photo_reverse_attr_ok =
      collapse_driver::write_photo_reverse_field_attr(fid, photo_reverse_field);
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
      collapse_driver::lw_cross_shield_from_env("METAL_LW_CROSS_SHIELD", false);
  const bool lwx_default = lw_cross == arche::LwCrossShield::wg11;
  const bool lwx_attr_ok = collapse_driver::write_lw_cross_shield_attr(fid, lw_cross);
  // photo_reverse_levels: likewise (missing = populations).
  const arche::PhotoReverseLevels pr_levels =
      collapse_driver::photo_reverse_levels_from_env("METAL_PHOTO_REVERSE_LEVELS", false);
  const bool prl_default = pr_levels == arche::PhotoReverseLevels::populations;
  const bool prl_attr_ok =
      collapse_driver::write_photo_reverse_levels_attr(fid, pr_levels);
  // hd_cooling: written for every choice (missing = a file before the option).
  const arche::HdCooling hd_form =
      collapse_driver::hd_cooling_from_env("METAL_HD_COOLING", false);
  const bool hdc_attr_ok = collapse_driver::write_hd_cooling_attr(fid, hd_form);
  // dplus_h2_rate: written only for the non-default choice (missing = ga08).
  const arche::DplusH2Rate dh_form =
      collapse_driver::dplus_h2_rate_from_env("METAL_DPLUS_H2_RATE", false);
  const bool dh_default = dh_form == arche::DplusH2Rate::ga08;
  const bool dh_attr_ok = collapse_driver::write_dplus_h2_rate_attr(fid, dh_form);
  // water_chain_rates: written only for rate22; a missing attribute means default.
  const bool water_chain_attr_ok =
      !water_chain_rate22 ||
      H5WriteStrAttr(fid, "water_chain_rates", kWaterChainRate22Attr);
  // fs_collision_coef: likewise (missing = every default).
  const bool fs_coef_attr_ok =
      collapse_driver::write_fs_collision_coef_attr(fid, fs_coef);
  const bool yhe_changed = abund.yHe != arche::metal_grain::yHe;
  const bool yhe_attr_ok =
      !yhe_changed || H5WriteDblAttr(fid, "ic_y_He", abund.yHe);
  // A failed close may leave the attribute unflushed; for a non-default choice
  // that is the same failure as a failed write.
  const bool close_ok = H5Fclose(fid) >= 0;
  if (ffg_effective && (!ffg_source_attr_ok || !close_ok))
    collapse_driver::fail_choice_attr(
        h5_path, "ff_gamma_source", ff_gamma_source_name(ff_gamma_source),
        ff_gamma_source_name(FfGammaSource::Adiabatic));
  if (!mass_per_h_attr_ok ||
      (!close_ok && mass_per_h != arche::MassPerH::Constant))
    collapse_driver::fail_choice_attr(
        h5_path, "mass_per_h", collapse_driver::mass_per_h_name(mass_per_h),
        collapse_driver::mass_per_h_name(arche::MassPerH::Constant));
  if (!grain_balance_attr_ok ||
      (!close_ok && grain_balance != arche::GrainBalance::TgasField))
    collapse_driver::fail_choice_attr(
        h5_path, "grain_balance", arche::grain_balance_name(grain_balance),
        arche::grain_balance_name(arche::GrainBalance::TgasField));
  if (!photo_reverse_attr_ok ||
      (!close_ok && photo_reverse_field != arche::PhotoReverseField::Tgas))
    collapse_driver::fail_choice_attr(
        h5_path, "photo_reverse_field",
        arche::photo_reverse_field_name(photo_reverse_field),
        arche::photo_reverse_field_name(arche::PhotoReverseField::Tgas));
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
  if (water_chain_rate22 && (!water_chain_attr_ok || !close_ok))
    collapse_driver::fail_choice_attr(h5_path, "water_chain_rates",
                                      kWaterChainRate22Attr, "default");
  if (!fs_coef_attr_ok ||
      (!close_ok && !arche::fs_collision_coef_is_default(fs_coef)))
    collapse_driver::fail_fs_collision_coef_attr(h5_path, fs_coef);
  if (!yhe_attr_ok || (!close_ok && yhe_changed))
    collapse_driver::fail_choice_attr(h5_path, "ic_y_He", "METAL_YHE",
                                      "the abundance set's He/H");

  std::printf("  -> %s  (%zu rows)\n", h5_path.c_str(), h5rows.size());
}

}  // namespace

// ─────────────────────────────────────────────────────────────────────────────
// Reads the settings and runs the collapse; the process exit status.
static int RunFromEnvironment() {
  // ── Chemistry table (compile-time default; overridable at runtime) ────────
  const char* env_chem_table = std::getenv("METAL_CHEM_TABLE");
  std::string chem_table = (env_chem_table && env_chem_table[0] != '\0')
                               ? env_chem_table
                               : METAL_CHEM_TABLE;

  // ── Output directory ──────────────────────────────────────────────────────
  const char* env_out = std::getenv("METAL_OUTDIR");
  std::string out_dir = env_out ? env_out : "results/metal/h5";
  std::filesystem::create_directories(out_dir);
  std::printf("Output directory: %s/\n", out_dir.c_str());

  // ── Load reaction table from HDF5 (via facade; opaque handle) ─────────────
  AppTablePtr tbl = AppTableCreate(chem_table);

  // ── Required: METAL_ZETA0 [s^-1] ─────────────────────────────────────────
  const char* env_zeta0 = std::getenv("METAL_ZETA0");
  if (!env_zeta0 || env_zeta0[0] == '\0') {
    std::fprintf(
        stderr,
        "ERROR: environment variable METAL_ZETA0 is required\n"
        "       Set the CR ionization rate [s^-1], e.g.: METAL_ZETA0=1e-17\n");
    return 1;
  }
  double zeta0 = kZeta0;
  if (!env_number::read("METAL_ZETA0", zeta0, env_number::kNonNegative))
    return 1;

  // ── Required: METAL_Z_METAL [Z_sun] ──────────────────────────────────────
  const char* env_z = std::getenv("METAL_Z_METAL");
  if (!env_z || env_z[0] == '\0') {
    std::fprintf(
        stderr,
        "ERROR: environment variable METAL_Z_METAL is required\n"
        "       Set the metallicity [Z_sun], e.g.: METAL_Z_METAL=1e-3\n");
    return 1;
  }
  double Z_metal = kZmetal;
  if (!env_number::read("METAL_Z_METAL", Z_metal, env_number::kNonNegative))
    return 1;

  std::string cr_tag = collapse_defaults::make_tag(env_zeta0, zeta0);
  std::string z_tag = collapse_defaults::make_tag(env_z, Z_metal);

  // ── Optional: METAL_REDSHIFT (cosmological redshift, default 0.0) ─────────
  // T_rad = kTCMB0 * (1 + z).  Affects line/continuum/molecular cooling,
  // grain temperature equilibrium, and initial grain temperature.
  double zred = kZred;
  std::string zred_tag;  // empty → no suffix in filename
  const char* env_zred = std::getenv("METAL_REDSHIFT");
  if (!env_number::read("METAL_REDSHIFT", zred, env_number::kNonNegative))
    return 1;
  if (zred != 0.0) zred_tag = collapse_defaults::make_tag(env_zred, zred);
  const double T_rad = kTCMB0 * (1.0 + zred);

  // ── Optional: METAL_FRET_TABLE (step-function f_ret table; overrides
  // METAL_FF_RET) ─ ASCII 2-col file: nH[cm^-3]  f_ret  (sorted by ascending
  // nH, '#' comments allowed)
  const char* env_fret_table = std::getenv("METAL_FRET_TABLE");
  std::string fret_table_path;
  std::vector<double> fret_nH, fret_val;
  if (env_fret_table && env_fret_table[0] != '\0') {
    fret_table_path = env_fret_table;
    auto [nh, fv] =
        collapse_driver::LoadFretTable(fret_table_path, "METAL_FRET_TABLE");
    fret_nH = std::move(nh);
    fret_val = std::move(fv);
  }

  // ── Optional: METAL_FF_GAMMA (gamma-dependent collapse factor; highest
  // priority) ── When set (non-empty, non-"0"), uses t_eff = t_ff /
  // sqrt(1-f(γ))  [Higuchi+2018 Eq.5-7]. Overrides METAL_FF_RET and
  // METAL_FRET_TABLE.
  const char* env_ff_gamma = std::getenv("METAL_FF_GAMMA");
  const bool ff_gamma =
      (env_ff_gamma && env_ff_gamma[0] != '\0' && env_ff_gamma[0] != '0');
  // ── Optional: METAL_FF_GAMMA_SOURCE — γ of f(γ): adiabatic (default) or
  //    effective (collapse_dynamics.h).  Checked before the first step.
  FfGammaSource ff_gamma_source = FfGammaSource::Adiabatic;
  if (!resolve_ff_gamma_source("METAL_FF_GAMMA_SOURCE",
                               std::getenv("METAL_FF_GAMMA_SOURCE"), ff_gamma,
                               "METAL_FF_GAMMA", ff_gamma_source, stderr))
    return 1;
  if (ff_gamma)
    std::printf("=== ff_gamma source: %s (METAL_FF_GAMMA_SOURCE) ===\n",
                ff_gamma_source_name(ff_gamma_source));

  // ── Optional: METAL_FF_RET (free-fall retardation factor, default 1.0) ───
  // f_ret > 1 slows the collapse; f_ret = 1 gives standard free-fall.
  // Ignored when METAL_FRET_TABLE or METAL_FF_GAMMA is set.
  const char* env_fret = std::getenv("METAL_FF_RET");
  double f_ret = kFFRet;
  std::string fret_tag;  // empty → no suffix in filename
  if (ff_gamma) {
    // Gamma mode: tag "-gamma"; warn if other fret options were also supplied
    fret_tag = "-gamma";
    if (!fret_table_path.empty())
      std::fprintf(
          stderr,
          "WARNING: METAL_FF_GAMMA is set; METAL_FRET_TABLE='%s' is ignored\n",
          env_fret_table);
    if (env_fret && env_fret[0] != '\0')
      std::fprintf(
          stderr,
          "WARNING: METAL_FF_GAMMA is set; METAL_FF_RET='%s' is ignored\n",
          env_fret);
  } else if (!fret_table_path.empty()) {
    // Table mode: initial f_ret from first table entry; fixed tag "-step"
    // → output filename: collapse_CR<cr>_Z<z>_fret-step.h5
    f_ret = fret_val[0];
    fret_tag = "-step";
    if (env_fret && env_fret[0] != '\0')
      std::fprintf(
          stderr,
          "WARNING: METAL_FRET_TABLE is set; METAL_FF_RET='%s' is ignored\n",
          env_fret);
  } else if (env_fret && env_fret[0] != '\0') {
    if (!env_number::read("METAL_FF_RET", f_ret, env_number::kPositive))
      return 1;
    if (f_ret != 1.0) {
      fret_tag = collapse_defaults::make_tag(env_fret, f_ret);
    }
  }

  // ── Optional: METAL_JLW21 (Lyman-Werner intensity J_21, default 0.0) ─────
  // J_21 units: 10^-21 erg/s/cm^2/Hz/sr.  0.0 = no LW field (default).
  double jlw21 = kJLW21;
  const char* env_jlw21 = std::getenv("METAL_JLW21");
  if (!env_number::read("METAL_JLW21", jlw21, env_number::kNonNegative))
    return 1;
  // Tag: "." → "p"; zero → empty (no suffix)
  std::string jlw_tag;
  if (jlw21 != 0.0) {
    jlw_tag = collapse_defaults::make_tag(env_jlw21, jlw21);
  }

  // ── Optional: METAL_ABUNDANCE_SET (default: solar) ──────────────────────
  const char* env_abund = std::getenv("METAL_ABUNDANCE_SET");
  const std::string abundance_set =
      (env_abund && env_abund[0] != '\0') ? std::string(env_abund) : "solar";
  arche::abundance::MetalSet abund{};
  try {
    abund = arche::abundance::get_metal_set(abundance_set);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 1;
  }
  // ── Optional: METAL_YHE — initial He/H number ratio (default: the abundance
  //    set's 8.33e-2).  Checked before the first step.
  if (!collapse_driver::read_yhe_env("METAL_YHE", abund.yHe)) return 1;

  // ── Optional: METAL_MASS_PER_H — mass per H nucleus: constant (default) or
  //    composition (core/state.h, MassPerH).  Checked before the first step.
  arche::MassPerH mass_per_h = arche::MassPerH::Constant;
  if (!collapse_driver::read_mass_per_h_env("METAL_MASS_PER_H", mass_per_h))
    return 1;
  if (mass_per_h != arche::MassPerH::Constant)
    std::printf("=== mass per H nucleus: %s (METAL_MASS_PER_H) ===\n",
                collapse_driver::mass_per_h_name(mass_per_h));
  if (!collapse_driver::check_yhe_mass_per_h("METAL_YHE", "METAL_MASS_PER_H",
                                             abund.yHe, arche::metal_grain::yHe,
                                             mass_per_h))
    return 1;

  // ── Optional: METAL_GRAIN_BALANCE — energy balance of the grain temperature
  //    (emitter_field, the default = ChemParams{}, tgas_field, the default
  //    before; omukai2005 disabled; cooling/cooling_grain.h).  Checked before the first
  //    step.
  arche::GrainBalance grain_balance = arche::ChemParams{}.grain_balance;
  if (!collapse_driver::read_grain_balance_env("METAL_GRAIN_BALANCE",
                                               grain_balance))
    return 1;
  if (grain_balance != arche::GrainBalance::TgasField)
    std::printf("=== grain energy balance: %s (METAL_GRAIN_BALANCE) ===\n",
                arche::grain_balance_name(grain_balance));

  // ── Optional: METAL_PHOTO_REVERSE_FIELD — radiation field of the
  //    photon-emitting reverse reactions (mix, the default = ChemParams{},
  //    tgas, the default before; kinetics/photo_reverse_field.h).  Checked
  //    before the first step.
  arche::PhotoReverseField photo_reverse_field =
      arche::ChemParams{}.photo_reverse_field;
  if (!collapse_driver::read_photo_reverse_field_env(
          "METAL_PHOTO_REVERSE_FIELD", photo_reverse_field))
    return 1;
  if (photo_reverse_field != arche::PhotoReverseField::Tgas)
    std::printf(
        "=== photon reverse field: %s (METAL_PHOTO_REVERSE_FIELD) ===\n",
        arche::photo_reverse_field_name(photo_reverse_field));

  // ── Optional: METAL_H2HEAT_NCR — critical density of the H2 formation
  //    heating (cascade, the default = ChemParams{}, omukai2000, the default
  //    before, lique2015, lique2015_extrap, lique2015_l20;
  //    cooling/h2_formation_heating.h).  Checked before the first step.
  arche::H2HeatNcr h2heat_ncr = arche::ChemParams{}.h2heat_ncr;
  if (!collapse_driver::read_h2heat_ncr_env("METAL_H2HEAT_NCR", h2heat_ncr))
    return 1;
  if (h2heat_ncr != arche::H2HeatNcr::Omukai2000)
    std::printf("=== H2 formation heating n_cr: %s (METAL_H2HEAT_NCR) ===\n",
                arche::h2heat_ncr_name(h2heat_ncr));
  // METAL_H2HEAT_CASCADE_* — sub-options of cascade.  Both networks form H2
  // on grains, so GRAIN and GRAIN_WEIGHTS are read by both.
  arche::H2HeatCascade h2heat_cascade{};
  if (!collapse_driver::read_h2heat_cascade_env("METAL", h2heat_ncr, true,
                                                h2heat_cascade))
    return 1;
  if (h2heat_ncr == arche::H2HeatNcr::Cascade)
    std::printf("=== H2 formation heating cascade: %s ===\n",
                arche::h2heat_cascade_description(h2heat_cascade).c_str());

  // ── Optional: METAL_LW_SPECTRUM, METAL_LW_TBB — spectral shape of the H-
  //    photodetachment (kinetics/lw_spectrum.h).  Checked before the first step.
  collapse_driver::LwSpectrumChoice lw_spectrum{};
  if (!collapse_driver::read_lw_spectrum_env("METAL", lw_spectrum)) return 1;
  if (lw_spectrum.shape != arche::LwSpectrum::Flat)
    std::printf("=== LW spectrum: %s (METAL_LW_SPECTRUM) ===\n",
                collapse_driver::lw_spectrum_description(lw_spectrum).c_str());

  // ── Optional: METAL_WATER_CHAIN_RATES — reactions 348, 377, 410: default or
  //    rate22 (models/metal_grain/reaction_metal.h apply_water_chain_rate22).
  //    Checked before the first step.
  bool water_chain_rate22 = false;
  if (const char* env_wc = std::getenv("METAL_WATER_CHAIN_RATES");
      env_wc && env_wc[0] != '\0' &&
      !arche::parse_water_chain_rates(env_wc, water_chain_rate22)) {
    std::fprintf(stderr, "ERROR: METAL_WATER_CHAIN_RATES='%s' is not one of %s\n",
                 env_wc, arche::kWaterChainRatesNames);
    return 1;
  }
  if (water_chain_rate22)
    std::printf(
        "=== reactions 348, 377, 410: rate22 (METAL_WATER_CHAIN_RATES=rate22) ===\n");

  // ── Optional: METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_H2_COEF,
  //    METAL_FS_ELECTRON_COEF, METAL_FS_HE — collision coefficients of the
  //    O I and C I fine-structure cooling (cooling/fs_collision_coef.h).
  //    Checked before the first step.
  arche::FsCollisionCoef fs_coef{};
  if (!collapse_driver::read_fs_collision_coef_env(fs_coef)) return 1;
  if (!arche::fs_collision_coef_is_default(fs_coef))
    std::printf("=== O I / C I collision coefficients: %s ===\n",
                arche::fs_collision_coef_description(fs_coef, false).c_str());

  // ── Optional: METAL_XNH0 [cm^-3] (initial H number density) ─────────────
  double nH0 = kXnH0;
  if (!env_number::read("METAL_XNH0", nH0, env_number::kPositive)) return 1;

  // ── Optional: METAL_TK0 [K] (initial gas temperature) ────────────────────
  double T_K0 = kTK0;
  if (!env_number::read("METAL_TK0", T_K0, env_number::kPositive)) return 1;

  // ── Optional: METAL_YE0 (initial electron / H+ fraction) ─────────────────
  double ye0 = kYe0;
  if (!env_number::read("METAL_YE0", ye0, env_number::kBelowOne)) return 1;

  // ── Optional: METAL_YH2 (initial H2 fraction) ────────────────────────────
  double y_H2_init = kYH2;
  if (!env_number::read("METAL_YH2", y_H2_init, env_number::kBelowHalf))
    return 1;

  // ── Optional: METAL_YHD (initial HD fraction) ────────────────────────────
  double y_HD_init = kYHD;
  if (!env_number::read("METAL_YHD", y_HD_init, env_number::kNonNegative))
    return 1;

  // ── Optional: METAL_OUTPUT_STRIDE (write every N-th step to HDF5) ────────
  int output_stride = kOutputStride;  // default: 10
  if (!env_number::read_int("METAL_OUTPUT_STRIDE", output_stride, 1)) return 1;

  // ── Optional: METAL_MAX_ITER (maximum integration steps) ─────────────────
  int max_iter = kItMax;  // default: 1000000
  if (!env_number::read_int("METAL_MAX_ITER", max_iter, 1)) return 1;

  metal_ionization::Rates ionization;
  if (!metal_ionization::parse_env(ionization)) return 1;

  // ── Optional: METAL_T_CR_DES [K] (advanced) ─────────────────────────────
  double t_cr_desorp = kTcrDesorp;
  if (!env_number::read("METAL_T_CR_DES", t_cr_desorp, env_number::kPositive))
    return 1;

  // ── Optional: METAL_C_GAS_FRAC / METAL_O_GAS_FRAC / METAL_MG_GAS_FRAC ───
  double c_gas_frac = kCgasFrac;
  double o_gas_frac = kOgasFrac;
  double mg_gas_frac = kMggasFrac;

  if (!env_number::read("METAL_C_GAS_FRAC", c_gas_frac, env_number::kFraction))
    return 1;
  if (!env_number::read("METAL_O_GAS_FRAC", o_gas_frac, env_number::kFraction))
    return 1;
  if (!env_number::read("METAL_MG_GAS_FRAC", mg_gas_frac,
                        env_number::kFraction))
    return 1;

  // ── Optional: METAL_DT_FACTOR / METAL_DT_FACTOR_CHEM / METAL_DT_FACTOR_INIT
  // / METAL_N_INIT_STEPS ─
  double dt_factor = kDtFactor;
  double dt_factor_chem = kDtFactorChem;
  double dt_factor_init = kDtFactorInit;
  int n_init_steps = kNInitSteps;

  if (!env_number::read("METAL_DT_FACTOR", dt_factor, env_number::kPositive))
    return 1;
  if (!env_number::read("METAL_DT_FACTOR_CHEM", dt_factor_chem,
                        env_number::kPositive))
    return 1;
  if (!env_number::read("METAL_DT_FACTOR_INIT", dt_factor_init,
                        env_number::kPositive))
    return 1;
  if (!env_number::read_int("METAL_N_INIT_STEPS", n_init_steps, 0)) return 1;

  // ── Optional: METAL_XNH_STOP [cm^-3] ─────────────────────────────────────
  double nH_stop = kXnHStop;
  if (!env_number::read("METAL_XNH_STOP", nH_stop, env_number::kPositive))
    return 1;

#ifdef ARCHE_XRAY
  // ── Optional: METAL_ZETA_X [s^-1] (X-ray primary photoionization rate) ────
  double zeta_X = 0.0;
  const char* env_zeta_X = std::getenv("METAL_ZETA_X");
  if (!env_number::read("METAL_ZETA_X", zeta_X, env_number::kNonNegative))
    return 1;

  // ── Optional: METAL_E_X_EV [eV] (representative X-ray photon energy) ──────
  double E_X_eV = 300.0;
  if (!env_number::read("METAL_E_X_EV", E_X_eV, env_number::kIonizesH))
    return 1;

  std::string zx_tag;
  if (zeta_X != 0.0) {
    zx_tag = collapse_defaults::make_tag(env_zeta_X, zeta_X);
  }
#endif  // ARCHE_XRAY

  std::printf(
      "=== METAL_ZETA0=%s  METAL_Z_METAL=%s"
      "  cr_tag=%s  z_tag=%s  f_ret=%g  fret_tag=%s  ff_gamma=%d"
      "  METAL_REDSHIFT=%g  T_rad=%g K"
      "  abund=%s"
      "  J_LW21=%g  nH0=%g"
      "  T_K0=%g  y_e0=%g  y_H2=%g  y_HD=%g"
      "  stride=%d  max_iter=%d"
      "  cr_col=%g"
      "  zeta_sra=%g s^-1  zeta_lra=%g s^-1"
      "  Cgas=%g Ogas=%g Mggas=%g  T_cr_des=%g"
      "  dt_factor=%g dt_factor_chem=%g dt_factor_init=%g n_init=%d nH_stop=%g"
#ifdef ARCHE_XRAY
      "  ZETA_X=%g  E_X_EV=%g"
#endif
      " ===\n",
      env_zeta0, env_z, cr_tag.c_str(), z_tag.c_str(), f_ret, fret_tag.c_str(),
      static_cast<int>(ff_gamma), zred, T_rad, abund.name, jlw21, nH0, T_K0,
      ye0, y_H2_init, y_HD_init, output_stride, max_iter, ionization.cr_column,
      ionization.short_lived(zeta0), ionization.long_lived(Z_metal),
      c_gas_frac,
      o_gas_frac, mg_gas_frac, t_cr_desorp, dt_factor, dt_factor_chem,
      dt_factor_init, n_init_steps, nH_stop
#ifdef ARCHE_XRAY
      ,
      zeta_X, E_X_eV
#endif
  );
  if (!fret_table_path.empty() && !ff_gamma)
    std::printf("  fret_table: %s  (%zu rows)\n", fret_table_path.c_str(),
                fret_nH.size());
  const char* env_bench = std::getenv("METAL_BENCH");
  const bool bench_mode =
      (env_bench && env_bench[0] != '\0' && env_bench[0] != '0');

  RunCollapse(zeta0, cr_tag, Z_metal, z_tag, f_ret, fret_tag, T_rad, zred,
              zred_tag, abund, *tbl, out_dir, jlw21, jlw_tag, ionization,
              t_cr_desorp, nH0, T_K0, ye0, y_H2_init, y_HD_init, c_gas_frac,
              o_gas_frac, mg_gas_frac, fret_nH, fret_val, fret_table_path,
              dt_factor, dt_factor_chem, dt_factor_init, n_init_steps, nH_stop,
              output_stride, max_iter, ff_gamma, bench_mode, ff_gamma_source,
              mass_per_h, grain_balance, photo_reverse_field, h2heat_ncr,
              h2heat_cascade, lw_spectrum, water_chain_rate22, fs_coef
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
