// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// main.cc — standalone primordial chemistry demo using chem_full_step()
//
// Demonstrates the chem_full_step() API for the zero-metal (primordial)
// network in isolation, without gravitational-collapse hydrodynamics.
//
// The gas cell is held at fixed density and temperature (isochoric,
// isothermal) so the focus is on the chemistry / cooling API.
//
// In a 3-D fluid code the caller would:
//   - compute zeta from an attenuation model or ray-tracing
//   - supply Nc_H/H2/HD from column integration (TreeCol, Sobolev, etc.)
//   - supply the continuum shielding column rho*L (cnt_column)
//
// Here we approximate column densities as n × L_Jeans (same as the
// 1-D collapse app) purely for illustration.
//
// Environment variables:
//   PRIM_ZETA0       — CR ionization rate [s^-1]                    (required)
//   PRIM_CHEM_TABLE  — path to primordial.h5 chemistry table (optional,
//                       default: compile-time PRIM_CHEM_TABLE)
//   PRIM_XNH      — H number density [cm^-3]         (optional, default: 1e4)
//   PRIM_T_K      — gas temperature [K]               (optional, default:
//   100.0) PRIM_YE0      — initial electron / H+ fraction    (optional,
//   default: 1e-4) PRIM_YH2      — initial H2 fraction               (optional,
//   default: 6e-7) PRIM_YHD      — initial HD fraction               (optional,
//   default: 4e-10) PRIM_NSTEPS   — number of integration steps (optional,
//   default: 200) PRIM_DT       — time step [s]                     (optional,
//   default: 1e10) PRIM_CR_ATTEN_COL_DENS — CR attenuation column density scale
//   [g cm^-2]
//                              (optional, default: 96.0, must be > 0)
//   PRIM_REDSHIFT — cosmological redshift z            (optional, default: 0.0)
//   PRIM_JLW21    — LW intensity J_21                  (optional, default: 0.0)
//   PRIM_ABUNDANCE_SET — abundance preset name         (optional, default:
//   solar)
//                        currently supported: solar, default
//   PRIM_H2HEAT_NCR, PRIM_H2HEAT_CASCADE_* — not read: the demo uses
//                        omukai2000 (the default before cascade) and stops on
//                        any other value
//   PRIM_LW_SPECTRUM, PRIM_LW_TBB — not read: the demo uses the flat
//                        spectrum (the default) and stops on any other value

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "api/arche_api.h"  // non-template facade: PrimCell, chem_full_step_prim
#include "collapse_defaults.h"
#include "cooling/h2_formation_heating.h"  // parse_h2heat_ncr
#include "kinetics/lw_spectrum.h"  // parse_lw_spectrum
#include "solve/chemistry.h"  // kernel helper still used directly: c_H2

int main() {
  // ── PRIM_H2HEAT_NCR: not read by this demo ─────────────────────────────────
  // The demo always uses the critical density omukai2000 of the H2 formation
  // heating (cooling/h2_formation_heating.h), the default before cascade; it
  // sets it in params below, as ChemParams{} has cascade.  It stops on an
  // invalid or another value instead of ignoring the variable.
  if (const char* env_ncr = std::getenv("PRIM_H2HEAT_NCR");
      env_ncr && env_ncr[0] != '\0') {
    arche::H2HeatNcr ncr = arche::H2HeatNcr::Omukai2000;
    if (!arche::parse_h2heat_ncr(env_ncr, ncr)) {
      std::fprintf(stderr, "ERROR: PRIM_H2HEAT_NCR='%s' is not one of %s\n",
                   env_ncr, arche::kH2HeatNcrNames);
      return 1;
    }
    if (ncr != arche::H2HeatNcr::Omukai2000) {
      std::fprintf(stderr,
                   "ERROR: prim_chem does not read PRIM_H2HEAT_NCR='%s'; it "
                   "uses omukai2000 only.  Unset the variable or run "
                   "prim_collapse\n",
                   env_ncr);
      return 1;
    }
  }
  // PRIM_H2HEAT_CASCADE_*: not read either (they belong to cascade).
  for (const char* key : {"SPLIT", "GRAIN", "GRAIN_WEIGHTS", "HIGHV", "ROT",
                          "XROT", "LOWT"}) {
    const std::string var = std::string("PRIM_H2HEAT_CASCADE_") + key;
    if (const char* env = std::getenv(var.c_str()); env && env[0] != '\0') {
      std::fprintf(stderr,
                   "ERROR: prim_chem does not read %s='%s'; unset the variable "
                   "or run prim_collapse\n",
                   var.c_str(), env);
      return 1;
    }
  }
  // PRIM_LW_SPECTRUM, PRIM_LW_TBB: not read either (kinetics/lw_spectrum.h);
  // the demo uses the flat spectrum.
  if (const char* env = std::getenv("PRIM_LW_SPECTRUM"); env && env[0] != '\0') {
    arche::LwSpectrum shape = arche::LwSpectrum::Flat;
    if (!arche::parse_lw_spectrum(env, shape) ||
        shape != arche::LwSpectrum::Flat) {
      std::fprintf(stderr,
                   "ERROR: prim_chem does not read PRIM_LW_SPECTRUM='%s'; it uses "
                   "flat only.  Unset the variable or run prim_collapse\n",
                   env);
      return 1;
    }
  }
  if (const char* env = std::getenv("PRIM_LW_TBB"); env && env[0] != '\0') {
    std::fprintf(stderr,
                 "ERROR: prim_chem does not read PRIM_LW_TBB='%s'; unset the "
                 "variable or run prim_collapse\n",
                 env);
    return 1;
  }

  // ── Chemistry table (HDF5) ────────────────────────────────────────────────
  const char* env_table = std::getenv("PRIM_CHEM_TABLE");
  const std::string chem_table =
      (env_table && env_table[0] != '\0') ? env_table : PRIM_CHEM_TABLE;

  // ── Required: PRIM_ZETA0 ─────────────────────────────────────────────────
  const char* env_zeta0 = std::getenv("PRIM_ZETA0");
  if (!env_zeta0 || env_zeta0[0] == '\0') {
    std::fprintf(stderr,
                 "ERROR: PRIM_ZETA0 is required. Example: PRIM_ZETA0=1e-17\n");
    return 1;
  }
  double zeta0 = 0.0;
  try {
    zeta0 = std::stod(env_zeta0);
  } catch (...) {
    std::fprintf(stderr, "ERROR: PRIM_ZETA0='%s' is not a valid number\n",
                 env_zeta0);
    return 1;
  }

  // ── Optional parameters ───────────────────────────────────────────────────
  double nH = 1.0e4;   // H number density [cm^-3]
  double T_K = 100.0;  // gas temperature [K]
  int nstep = 200;
  double dt = 1.0e10;  // time step [s]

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

  nH = getenv_dbl("PRIM_XNH", nH);
  T_K = getenv_dbl("PRIM_T_K", T_K);
  nstep = getenv_int("PRIM_NSTEPS", nstep);
  dt = getenv_dbl("PRIM_DT", dt);
  double zred = getenv_dbl("PRIM_REDSHIFT", 0.0);
  double jlw21 = getenv_dbl("PRIM_JLW21", 0.0);

  double cr_atten_col_dens = collapse_defaults::kCrAttenuColDens;
  const char* env_cr_col = std::getenv("PRIM_CR_ATTEN_COL_DENS");
  if (env_cr_col && env_cr_col[0] != '\0') {
    try {
      cr_atten_col_dens = std::stod(env_cr_col);
    } catch (...) {
      std::fprintf(stderr,
                   "ERROR: PRIM_CR_ATTEN_COL_DENS='%s' is not a valid number\n",
                   env_cr_col);
      return 1;
    }
    if (!(cr_atten_col_dens > 0.0)) {
      std::fprintf(stderr,
                   "ERROR: PRIM_CR_ATTEN_COL_DENS must be > 0, got %s\n",
                   env_cr_col);
      return 1;
    }
  }
  if (zred < 0.0) {
    std::fprintf(stderr, "ERROR: PRIM_REDSHIFT must be >= 0, got %g\n", zred);
    return 1;
  }
  if (jlw21 < 0.0) {
    std::fprintf(stderr, "ERROR: PRIM_JLW21 must be >= 0, got %g\n", jlw21);
    return 1;
  }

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

  // ── Load reaction tables ──────────────────────────────────────────────────
  arche::PrimTablePtr tbl = arche::load_prim_table_owned(chem_table);

  // ── Physical constants ────────────────────────────────────────────────────
  constexpr double kKB = arche::phys::k_B;
  constexpr double kMp = arche::phys::m_p;
  constexpr double kPi = arche::phys::pi;
  constexpr double kGGrav = arche::phys::G;

  // ── Primordial initial conditions ─────────────────────────────────────────
  arche::PrimCellPtr cell = arche::prim_cell_create_owned();
  arche::ChemStateZM& st = arche::prim_cell_state(*cell);
  auto& y = st.y;

  const double y_H2 = getenv_dbl("PRIM_YH2", 6.0e-7);
  const double y_Hp = getenv_dbl("PRIM_YE0", 1.0e-4);
  const double y_Dp = 0.0;
  const double y_HD = getenv_dbl("PRIM_YHD", 4.0e-10);
  const double y_H = 1.0 - y_Hp - 2.0 * y_H2 - y_HD;
  if (y_H <= 0.0) {
    std::fprintf(stderr,
                 "ERROR: Invalid IC: y_H = 1 - y_e0(%.3g) - 2*y_H2(%.3g) - "
                 "y_HD(%.3g) = %.3g <= 0\n",
                 y_Hp, y_H2, y_HD, y_H);
    return 1;
  }
  y[0] = y_H;                      // H
  y[1] = y_H2;                     // H2
  y[3] = y_Hp;                     // H+
  y[7] = abund.yHe;                // He
  y[11] = abund.yD - y_Dp - y_HD;  // D
  y[12] = y_HD;                    // HD
  y[13] = y_Dp;                    // D+
  y[18] = abund.yLi;               // Li+
  y[2] = y_Hp + y_Dp + abund.yLi;  // e-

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
  params.T_rad = 2.725 * (1.0 + zred);  // CMB temperature [K]
  // The demo keeps the single-step n_cr (ChemParams{} has Cascade).
  params.h2heat_ncr = arche::H2HeatNcr::Omukai2000;

  // ── Print header ──────────────────────────────────────────────────────────
  std::printf(
      "# primordial chemistry demo: nH=%g cm^-3  T_K=%g K  zeta0=%g s^-1"
      "  y_e0=%g  y_H2=%g  y_HD=%g  cr_col=%g  zred=%g  T_rad=%g  J_LW21=%g\n",
      nH, T_K, zeta0, y_Hp, y_H2, y_HD, cr_atten_col_dens, zred, params.T_rad,
      jlw21);
  std::printf("# abundance_set=%s\n", abund.name);
  std::printf("# %5s  %10s  %11s  %11s  %11s  %11s  %11s  %11s  %11s\n", "step",
              "t [s]", "y[H]", "y[H2]", "y[e-]", "L_line", "L_cnt", "L_ch",
              "Gam_CR");
  std::printf("# %5s  %10s  %11s  %11s  %11s  %11s  %11s  %11s  %11s\n",
              "-----", "----------", "-----------", "-----------",
              "-----------", "-----------", "-----------", "-----------",
              "-----------");

  double t = 0.0;

  // ── Integration loop ──────────────────────────────────────────────────────
  for (int it = 1; it <= nstep; ++it) {
    // Jeans length (isothermal estimate)
    const double lmbd_J =
        std::sqrt(kPi * kKB * T_K / (kGGrav * mu * kMp * rho));

    // One-sided column densities, from the centre of a core of diameter
    // lambda_J to its edge (radius lambda_J / 2).
    // NOTE: in a 3-D fluid code these come from column integration.
    const double r_core = 0.5 * lmbd_J;
    const double Nc_H = y[0] * nH * r_core;
    const double Nc_H2 = y[1] * nH * r_core;
    const double Nc_HD = y[12] * nH * r_core;

    // Build shielding environment (caller-supplied in a real fluid code)
    arche::ChemShielding shield;
    shield.zeta = zeta0 * std::exp(-rho * r_core / cr_atten_col_dens);
    shield.Nc_H = Nc_H;
    shield.Nc_H2 = Nc_H2;
    shield.Nc_HD = Nc_HD;
    shield.J_LW21 = jlw21;
    shield.cnt_column = rho * r_core;  // continuum depth = opacity * column

    st.nH = nH;  // fixed (isothermal/isochoric demo)
    st.T_K = T_K;
    st.mu = mu;
    st.gamma = gamma;

    const auto rates =
        arche::chem_full_step_prim(*cell, dt, params, shield, *tbl);

    mu = st.mu;
    gamma = st.gamma;

    // Print
    std::printf(
        "  %5d  %10.3E  %11.4E  %11.4E  %11.4E"
        "  %11.4E  %11.4E  %11.4E  %11.4E\n",
        it, t, y[0], y[1], y[2], rates.Lambda_line, rates.Lambda_cnt,
        rates.Lambda_chem, rates.Gamma_CR);

    t += dt;
  }

  return 0;
}
