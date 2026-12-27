// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// main.cc — standalone metal-grain chemistry demo using chem_full_step()
//
// Demonstrates the chem_full_step() API for the metal-grain (95-species)
// network in isolation, without gravitational-collapse hydrodynamics.
//
// The gas cell is held at fixed density and temperature (isochoric,
// isothermal) so the focus is on the chemistry / cooling API.
//
// In a 3-D fluid code the caller would:
//   - compute zeta from an attenuation model or ray-tracing
//   - supply all column densities from column integration (TreeCol, Sobolev,
//   etc.)
//   - supply the continuum shielding column rho*L (cnt_column)
//   - update T_gr_K from the previous step's params.T_gr_K
//
// Here we approximate column densities as n × L_Jeans (same as the
// 1-D collapse app) purely for illustration.
//
// Environment variables:
//   METAL_ZETA0     — unattenuated CR ionization rate [s^-1] (required)
//   METAL_Z_METAL   — metallicity [Z_sun]             (required)
//   METAL_CHEM_TABLE — path to metal_grain.h5 chemistry table  (optional,
//                       default: compile-time METAL_CHEM_TABLE)
//   METAL_XNH       — H number density [cm^-3]        (optional, default: 1e4)
//   METAL_T_K       — gas temperature [K]              (optional, default:
//   100.0) METAL_YE0       — initial electron / H+ fraction  (optional,
//   default: 1e-4) METAL_YH2       — initial H2 fraction (optional, default:
//   6e-7) METAL_YHD       — initial HD fraction              (optional,
//   default: 4e-10) METAL_NSTEPS    — number of integration steps (optional,
//   default: 200) METAL_DT        — time step [s]                    (optional,
//   default: 1e10) METAL_CR_ATTEN_COL_DENS   — CR attenuation column density [g
//   cm^-2]
//                                (optional, default: 96.0, must be > 0)
//   METAL_CR_ATTEN_SECOND_FRAC — short-lived radionuclide fraction of the
//                                 unattenuated CR rate (optional, 0.076).
//   METAL_CR_METAL_BKGND — long-lived radionuclide rate per solar metallicity
//                          [s^-1] (optional, 1.4e-22).
//   METAL_SRA_RATE — optional scale of 7.6e-19 s^-1 for the short-lived term.
//   METAL_LRA_RATE — optional scale of 1.4e-22 Z s^-1 for the long-lived term.
//   A scale set with the coefficient of the same term (SRA_RATE with
//   CR_ATTEN_SECOND_FRAC, LRA_RATE with CR_METAL_BKGND) stops the run (exit 1).
//   Radionuclide rates follow Nakauchi et al. (2021), eqs. (13)-(14).
//   METAL_C_GAS_FRAC          — initial C gas fraction (optional, default:
//   0.28, [0,1]) METAL_O_GAS_FRAC          — initial O gas fraction (optional,
//   default: 0.54, [0,1]) METAL_MG_GAS_FRAC         — initial Mg gas
//   fraction(optional, default: 0.02, [0,1]) METAL_T_CR_DES            —
//   effective CR desorption spike temperature [K]
//                                (optional, default: 70.0, must be > 0)
//   METAL_REDSHIFT            — cosmological redshift z (optional, default:
//   0.0) METAL_JLW21               — LW intensity J_21       (optional,
//   default: 0.0) METAL_ABUNDANCE_SET       — abundance preset name (optional,
//   default: solar)
//                                currently supported: solar, default
//   METAL_GRAIN_BALANCE       — not read: the demo uses tgas_field (the
//                                default before emitter_field) and stops on
//                                any other value
//   METAL_PHOTO_REVERSE_FIELD — not read: the demo uses tgas (the default
//                                before mix) and stops on any other value
//   METAL_H2HEAT_NCR, METAL_H2HEAT_CASCADE_* — not read: the demo uses
//                                omukai2000 (the default before cascade) and
//                                stops on any other value
//   METAL_LW_SPECTRUM, METAL_LW_TBB — not read: the demo uses the flat
//                        spectrum (the default) and stops on any other value
//   METAL_WATER_CHAIN_RATES   — not read: the demo uses default and stops
//                                on any other value
//   METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_* — not read: the demo uses
//                                the defaults and stops on any other value

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "api/arche_api.h"  // non-template facade: MetalCell, chem_full_step_metal
#include "cooling/cooling_grain.h"  // parse_grain_balance
#include "cooling/fs_collision_coef.h"  // parse_fs_choice
#include "cooling/h2_formation_heating.h"  // parse_h2heat_ncr
#include "kinetics/lw_spectrum.h"  // parse_lw_spectrum
#include "kinetics/photo_reverse_field.h"  // parse_photo_reverse_field
#include "metal_ionization.h"
#include "solve/chemistry.h"  // kernel helper still used directly: c_H2

int main() {
  constexpr double kTcrDesorp = 70.0;
  constexpr double kCgasFrac = arche::metal_grain::c_gas_frac_default;
  constexpr double kOgasFrac = arche::metal_grain::o_gas_frac_default;
  constexpr double kMggasFrac = arche::metal_grain::mg_gas_frac_default;

  // ── METAL_GRAIN_BALANCE: not read by this demo ─────────────────────────────
  // The demo always uses the grain energy balance tgas_field
  // (cooling/cooling_grain.h), the default before emitter_field; it sets it in
  // params below, as ChemParams{} has emitter_field.  It stops on an invalid
  // or another value instead of ignoring the variable.
  if (const char* env_gb = std::getenv("METAL_GRAIN_BALANCE");
      env_gb && env_gb[0] != '\0') {
    arche::GrainBalance gb = arche::GrainBalance::TgasField;
    if (!arche::parse_grain_balance(env_gb, gb)) {
      std::fprintf(stderr, "ERROR: METAL_GRAIN_BALANCE='%s' is not one of %s\n",
                   env_gb, arche::kGrainBalanceNames);
      return 1;
    }
    if (gb != arche::GrainBalance::TgasField) {
      std::fprintf(stderr,
                   "ERROR: metal_chem does not read METAL_GRAIN_BALANCE='%s'; "
                   "it uses tgas_field only.  Unset the variable or run "
                   "metal_collapse\n",
                   env_gb);
      return 1;
    }
  }

  // ── METAL_PHOTO_REVERSE_FIELD: not read by this demo ───────────────────────
  // The demo always uses the field tgas of the photon-emitting reverse
  // reactions (kinetics/photo_reverse_field.h), the default before mix; it
  // sets it in params below.  As for METAL_GRAIN_BALANCE, it stops on an
  // invalid or another value.
  if (const char* env_pr = std::getenv("METAL_PHOTO_REVERSE_FIELD");
      env_pr && env_pr[0] != '\0') {
    arche::PhotoReverseField pr = arche::PhotoReverseField::Tgas;
    if (!arche::parse_photo_reverse_field(env_pr, pr)) {
      std::fprintf(stderr,
                   "ERROR: METAL_PHOTO_REVERSE_FIELD='%s' is not one of tgas, "
                   "mix\n",
                   env_pr);
      return 1;
    }
    if (pr != arche::PhotoReverseField::Tgas) {
      std::fprintf(stderr,
                   "ERROR: metal_chem does not read "
                   "METAL_PHOTO_REVERSE_FIELD='%s'; it uses tgas only.  Unset "
                   "the variable or run metal_collapse\n",
                   env_pr);
      return 1;
    }
  }

  // ── METAL_WATER_CHAIN_RATES: not read by this demo ─────────────────────────
  // The demo always uses the default coefficients of reactions 348, 377, 410
  // (models/metal_grain/reaction_metal.h).  As for METAL_GRAIN_BALANCE, it
  // stops on an invalid or a non-default value.
  if (const char* env_wc = std::getenv("METAL_WATER_CHAIN_RATES");
      env_wc && env_wc[0] != '\0') {
    bool rate22 = false;
    if (!arche::parse_water_chain_rates(env_wc, rate22)) {
      std::fprintf(stderr,
                   "ERROR: METAL_WATER_CHAIN_RATES='%s' is not one of %s\n",
                   env_wc, arche::kWaterChainRatesNames);
      return 1;
    }
    if (rate22) {
      std::fprintf(stderr,
                   "ERROR: metal_chem does not read "
                   "METAL_WATER_CHAIN_RATES='%s'; it uses default only.  Unset "
                   "the variable or run metal_collapse\n",
                   env_wc);
      return 1;
    }
  }

  // ── METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_*: not read by this demo ───
  // The demo always uses the default collision coefficients of the O I and
  // C I fine-structure cooling (cooling/fs_collision_coef.h).  As for
  // METAL_GRAIN_BALANCE, it stops on an invalid or a non-default value.
  {
    bool fs_ok = true;
    auto reject = [&fs_ok](const char* var, auto def) {
      const char* env = std::getenv(var);
      if (!env || env[0] == '\0') return;
      auto v = def;
      if (!arche::parse_fs_choice(env, v)) {
        std::fprintf(stderr, "ERROR: %s='%s' is not one of %s\n", var, env,
                     arche::fs_choice_names<decltype(def)>().c_str());
        fs_ok = false;
      } else if (v != def) {
        std::fprintf(stderr,
                     "ERROR: metal_chem does not read %s='%s'; it uses %s "
                     "only.  Unset the variable or run metal_collapse\n",
                     var, env, arche::fs_choice_name(def));
        fs_ok = false;
      }
    };
    const arche::FsCollisionCoef d{};
    reject("METAL_OI_H_COEF", d.oi_h);
    reject("METAL_CI_H_COEF", d.ci_h);
    reject("METAL_FS_H2_COEF", d.h2);
    reject("METAL_FS_ELECTRON_COEF", d.electron);
    reject("METAL_FS_HE", d.he);
    if (!fs_ok) return 1;
  }

  // ── METAL_H2HEAT_NCR: not read by this demo ─────────────────────────────────
  // The demo always uses the critical density omukai2000 of the H2 formation
  // heating (cooling/h2_formation_heating.h), the default before cascade; it
  // sets it in params below.  It stops on an invalid or another value instead
  // of ignoring the variable.
  if (const char* env_ncr = std::getenv("METAL_H2HEAT_NCR");
      env_ncr && env_ncr[0] != '\0') {
    arche::H2HeatNcr ncr = arche::H2HeatNcr::Omukai2000;
    if (!arche::parse_h2heat_ncr(env_ncr, ncr)) {
      std::fprintf(stderr, "ERROR: METAL_H2HEAT_NCR='%s' is not one of %s\n",
                   env_ncr, arche::kH2HeatNcrNames);
      return 1;
    }
    if (ncr != arche::H2HeatNcr::Omukai2000) {
      std::fprintf(stderr,
                   "ERROR: metal_chem does not read METAL_H2HEAT_NCR='%s'; it "
                   "uses omukai2000 only.  Unset the variable or run "
                   "metal_collapse\n",
                   env_ncr);
      return 1;
    }
  }
  // METAL_H2HEAT_CASCADE_*: not read either (they belong to cascade).
  for (const char* key : {"SPLIT", "GRAIN", "GRAIN_WEIGHTS", "HIGHV", "ROT",
                          "XROT", "LOWT"}) {
    const std::string var = std::string("METAL_H2HEAT_CASCADE_") + key;
    if (const char* env = std::getenv(var.c_str()); env && env[0] != '\0') {
      std::fprintf(stderr,
                   "ERROR: metal_chem does not read %s='%s'; unset the variable "
                   "or run metal_collapse\n",
                   var.c_str(), env);
      return 1;
    }
  }
  // METAL_LW_SPECTRUM, METAL_LW_TBB: not read either (kinetics/lw_spectrum.h);
  // the demo uses the flat spectrum.
  if (const char* env = std::getenv("METAL_LW_SPECTRUM"); env && env[0] != '\0') {
    arche::LwSpectrum shape = arche::LwSpectrum::Flat;
    if (!arche::parse_lw_spectrum(env, shape) ||
        shape != arche::LwSpectrum::Flat) {
      std::fprintf(stderr,
                   "ERROR: metal_chem does not read METAL_LW_SPECTRUM='%s'; it uses "
                   "flat only.  Unset the variable or run metal_collapse\n",
                   env);
      return 1;
    }
  }
  if (const char* env = std::getenv("METAL_LW_TBB"); env && env[0] != '\0') {
    std::fprintf(stderr,
                 "ERROR: metal_chem does not read METAL_LW_TBB='%s'; unset the "
                 "variable or run metal_collapse\n",
                 env);
    return 1;
  }

  // ── Chemistry table (HDF5) ────────────────────────────────────────────────
  const char* env_table = std::getenv("METAL_CHEM_TABLE");
  const std::string chem_table =
      (env_table && env_table[0] != '\0') ? env_table : METAL_CHEM_TABLE;

  // ── Required: METAL_ZETA0 ─────────────────────────────────────────────────
  const char* env_zeta0 = std::getenv("METAL_ZETA0");
  if (!env_zeta0 || env_zeta0[0] == '\0') {
    std::fprintf(
        stderr, "ERROR: METAL_ZETA0 is required. Example: METAL_ZETA0=1e-17\n");
    return 1;
  }
  double zeta0 = 0.0;
  try {
    zeta0 = std::stod(env_zeta0);
  } catch (...) {
    std::fprintf(stderr, "ERROR: METAL_ZETA0='%s' is not a valid number\n",
                 env_zeta0);
    return 1;
  }

  // ── Required: METAL_Z_METAL ───────────────────────────────────────────────
  const char* env_z = std::getenv("METAL_Z_METAL");
  if (!env_z || env_z[0] == '\0') {
    std::fprintf(
        stderr,
        "ERROR: METAL_Z_METAL is required. Example: METAL_Z_METAL=1e-3\n");
    return 1;
  }
  double Z_metal = 0.0;
  try {
    Z_metal = std::stod(env_z);
  } catch (...) {
    std::fprintf(stderr, "ERROR: METAL_Z_METAL='%s' is not a valid number\n",
                 env_z);
    return 1;
  }

  // ── Optional parameters ───────────────────────────────────────────────────
  double nH = 1.0e4;
  double T_K = 100.0;
  int nstep = 200;
  double dt = 1.0e10;

  auto getenv_dbl = [](const char* name, double def) -> double {
    const char* s = std::getenv(name);
    if (!s || s[0] == '\0') return def;
    try {
      return std::stod(s);
    } catch (...) {
      return def;
    }
  };
  auto getenv_int = [](const char* name, int def) -> int {
    const char* s = std::getenv(name);
    if (!s || s[0] == '\0') return def;
    try {
      return std::stoi(s);
    } catch (...) {
      return def;
    }
  };

  nH = getenv_dbl("METAL_XNH", nH);
  if (!(nH > 0.0) || !std::isfinite(nH)) {
    std::fprintf(stderr, "ERROR: METAL_XNH must be finite and positive, got %g\n", nH);
    return 1;
  }
  T_K = getenv_dbl("METAL_T_K", T_K);
  nstep = getenv_int("METAL_NSTEPS", nstep);
  dt = getenv_dbl("METAL_DT", dt);
  double zred = getenv_dbl("METAL_REDSHIFT", 0.0);
  double jlw21 = getenv_dbl("METAL_JLW21", 0.0);

  metal_ionization::Rates ionization;
  double t_cr_desorp = kTcrDesorp;
  double c_gas_frac = kCgasFrac;
  double o_gas_frac = kOgasFrac;
  double mg_gas_frac = kMggasFrac;

  if (!metal_ionization::parse_env(ionization)) return 1;

  const char* env_tcr = std::getenv("METAL_T_CR_DES");
  if (env_tcr && env_tcr[0] != '\0') {
    try {
      t_cr_desorp = std::stod(env_tcr);
    } catch (...) {
      std::fprintf(stderr, "ERROR: METAL_T_CR_DES='%s' is not a valid number\n",
                   env_tcr);
      return 1;
    }
    if (!(t_cr_desorp > 0.0)) {
      std::fprintf(stderr, "ERROR: METAL_T_CR_DES must be > 0, got %s\n",
                   env_tcr);
      return 1;
    }
  }

  auto parse_fraction = [](const char* key, double& v) -> bool {
    const char* s = std::getenv(key);
    if (!s || s[0] == '\0') return true;
    try {
      v = std::stod(s);
    } catch (...) {
      std::fprintf(stderr, "ERROR: %s='%s' is not a valid number\n", key, s);
      return false;
    }
    if (v < 0.0 || v > 1.0) {
      std::fprintf(stderr, "ERROR: %s must be in [0,1], got %s\n", key, s);
      return false;
    }
    return true;
  };
  if (!parse_fraction("METAL_C_GAS_FRAC", c_gas_frac)) return 1;
  if (!parse_fraction("METAL_O_GAS_FRAC", o_gas_frac)) return 1;
  if (!parse_fraction("METAL_MG_GAS_FRAC", mg_gas_frac)) return 1;
  if (zred < 0.0) {
    std::fprintf(stderr, "ERROR: METAL_REDSHIFT must be >= 0, got %g\n", zred);
    return 1;
  }
  if (jlw21 < 0.0) {
    std::fprintf(stderr, "ERROR: METAL_JLW21 must be >= 0, got %g\n", jlw21);
    return 1;
  }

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

  // ── Load reaction tables ──────────────────────────────────────────────────
  arche::MetalTablePtr tbl = arche::load_metal_table_owned(chem_table);

  // ── Physical constants ────────────────────────────────────────────────────
  constexpr double kKB = arche::phys::k_B;
  constexpr double kMp = arche::phys::m_p;
  constexpr double kPi = arche::phys::pi;
  constexpr double kGGrav = arche::phys::G;

  // ── Initial conditions (metal-grain network, 95 species) ─────────────────
  arche::MetalCellPtr cell = arche::metal_cell_create_owned();
  arche::ChemStateMG& st = arche::metal_cell_state(*cell);
  auto& y = st.y;

  const double XC = abund.yC * Z_metal;
  const double XO = abund.yO * Z_metal;
  const double XMg = abund.yMg * Z_metal;

  const double y_H2 = getenv_dbl("METAL_YH2", 6.0e-7);
  const double y_Hp = getenv_dbl("METAL_YE0", 1.0e-4);
  const double y_Dp = 0.0;
  const double y_HD = getenv_dbl("METAL_YHD", 4.0e-10);
  const double y_H = 1.0 - y_Hp - 2.0 * y_H2 - y_HD;
  if (y_H <= 0.0) {
    std::fprintf(stderr,
                 "ERROR: Invalid IC: y_H = 1 - y_e0(%.3g) - 2*y_H2(%.3g) - "
                 "y_HD(%.3g) = %.3g <= 0\n",
                 y_Hp, y_H2, y_HD, y_H);
    return 1;
  }
  y[0] = y_H;                              // H
  y[1] = y_H2;                             // H2
  y[3] = y_Hp;                             // H+
  y[7] = abund.yHe;                        // He
  y[11] = abund.yD - y_Dp - y_HD;          // D
  y[12] = y_HD;                            // HD
  y[13] = y_Dp;                            // D+
  y[52] = abund.yLi;                       // Li+
  y[16] = XC * c_gas_frac;                 // CI
  y[29] = XO * o_gas_frac;                 // OI
  y[62] = XMg * mg_gas_frac;               // Mg+
  y[2] = y_Hp + y_Dp + abund.yLi + y[62];  // e-

  const double rho = (1.0 + 4.0 * abund.yHe) * kMp * nH;
  double mu = (1.0 + 4.0 * abund.yHe) /
              (y[0] + y[1] + y[2] + y[3] + y[7] + y[8] + y[9]);
  double gamma =
      1.0 + (1.0 + 4.0 * abund.yHe) /
                (mu * (1.5 * (y[0] + y[2] + y[3] + y[7] + y[8] + y[9]) +
                       arche::c_H2(T_K) * y[1]));

  st.nH = nH;
  st.T_K = T_K;
  st.mu = mu;
  st.gamma = gamma;

  // ── Chemistry parameters ──────────────────────────────────────────────────
  arche::ChemParams params{};
  params.T_rad = 2.725 * (1.0 + zred);
  params.Z_metal = Z_metal;
  params.T_gr_K = params.T_rad;  // initial grain temperature = CMB temperature
  params.T_cr_desorp = t_cr_desorp;
  // The demo keeps the earlier choices (ChemParams{} has Cascade, EmitterField
  // and Mix).
  params.h2heat_ncr = arche::H2HeatNcr::Omukai2000;
  params.grain_balance = arche::GrainBalance::TgasField;
  params.photo_reverse_field = arche::PhotoReverseField::Tgas;

  // ── Print header ──────────────────────────────────────────────────────────
  std::printf(
      "# metal-grain chemistry demo:"
      " nH=%g cm^-3  T_K=%g K  Z=%g Zsun  zeta0=%g s^-1"
      "  y_e0=%g  y_H2=%g  y_HD=%g  cr_col=%g"
      "  zeta_sra=%g s^-1  zeta_lra=%g s^-1"
      "  Cgas=%g Ogas=%g Mggas=%g  T_cr_des=%g  abund=%s"
      "  zred=%g  T_rad=%g  J_LW21=%g\n",
      nH, T_K, Z_metal, zeta0, y_Hp, y_H2, y_HD, ionization.cr_column,
      ionization.short_lived(zeta0), ionization.long_lived(Z_metal),
      c_gas_frac,
      o_gas_frac, mg_gas_frac, t_cr_desorp, abund.name, zred, params.T_rad,
      jlw21);
  std::printf(
      "# %5s  %10s  %11s  %11s  %11s  %10s"
      "  %11s  %11s  %11s  %11s\n",
      "step", "t [s]", "y[H]", "y[H2]", "y[CO]", "T_gr[K]", "L_line", "L_cnt",
      "L_gr", "Gam_CR");
  std::printf(
      "# %5s  %10s  %11s  %11s  %11s  %10s"
      "  %11s  %11s  %11s  %11s\n",
      "-----", "----------", "-----------", "-----------", "-----------",
      "----------", "-----------", "-----------", "-----------", "-----------");

  double t = 0.0;

  // ── Integration loop ──────────────────────────────────────────────────────
  for (int it = 1; it <= nstep; ++it) {
    // Jeans length (isothermal estimate)
    const double lmbd_J =
        std::sqrt(kPi * kKB * T_K / (kGGrav * mu * kMp * rho));

    // One-sided column densities, from the centre of a core of diameter
    // lambda_J to its edge (radius lambda_J / 2, or 3 v_D t over which the flow
    // shifts a line by its Doppler width).
    // NOTE: in a 3-D fluid code these come from column integration.
    const double r_core = 0.5 * lmbd_J;
    auto Nc = [&](int idx, double mass_amu) -> double {
      const double vD = std::sqrt(2.0 * kKB * T_K / (kMp * mass_amu));
      const double lsh =
          std::min(r_core, 3.0 * vD * 1.0e13);  // 1e13 s ~ t_Hubble
      return y[idx] * nH * lsh;
    };

    arche::ChemShielding shield;
    shield.zeta = ionization.total(zeta0, rho * r_core, Z_metal);
    shield.Nc_H = Nc(0, 1.0);
    shield.Nc_H2 = Nc(1, 2.0);
    shield.Nc_HD = Nc(12, 3.0);
    shield.Nc_CO = Nc(32, 28.0);
    shield.Nc_OH = Nc(31, 17.0);
    shield.Nc_H2O = Nc(33, 18.0);
    shield.Nc_CII = Nc(22, 12.0);
    shield.Nc_CI = Nc(16, 12.0);
    shield.Nc_OI = Nc(29, 16.0);
    shield.J_LW21 = jlw21;
    shield.cnt_column = rho * r_core;  // continuum depth = opacity * column

    st.nH = nH;  // fixed (isothermal/isochoric demo)
    st.T_K = T_K;
    st.mu = mu;
    st.gamma = gamma;

    const auto rates =
        arche::chem_full_step_metal(*cell, dt, params, shield, *tbl);

    mu = st.mu;
    gamma = st.gamma;
    // Grain temperature is now returned (not written into params); feed it
    // back as the next step's warm-start seed.
    params.T_gr_K = rates.T_gr_K;

    // Print
    std::printf(
        "  %5d  %10.3E  %11.4E  %11.4E  %11.4E  %10.3E"
        "  %11.4E  %11.4E  %11.4E  %11.4E\n",
        it, t, y[0], y[1], y[32], params.T_gr_K, rates.Lambda_line,
        rates.Lambda_cnt, rates.Lambda_gr, rates.Gamma_CR);

    t += dt;
  }

  return 0;
}
