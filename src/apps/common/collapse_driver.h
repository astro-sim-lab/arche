// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// collapse_driver.h — shared utilities for one-zone collapse apps
//
// Extracts duplicated logic from collapse_primordial and collapse_metal_grain
// into reusable inline functions.  Both apps include this header and call
// these helpers within their model-specific RunCollapse routines.
// ---------------------------------------------------------------------------
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "collapse_defaults.h"
#include "cooling/cooling_grain.h"  // GrainBalance names and descriptions
#include "cooling/fs_collision_coef.h"  // FsCollisionCoef names
#include "cooling/h2_formation_cascade.h"  // H2HeatCascade names and parsers
#include "cooling/h2_formation_heating.h"  // H2HeatNcr names and parser
#include "core/hdf5_utils.h"
#include "env_number.h"
#include "kinetics/lw_spectrum.h"  // LwSpectrum, hminus_photodetach_factor
#include "kinetics/photo_reverse_field.h"  // PhotoReverseField names
#include "core/species_composition.h"  // composition::mass_number_per_h
#include "core/state.h"                // arche::MassPerH
#include "thermo/eos.h"                // EosComposition, T from e

namespace collapse_driver {

using collapse_defaults::ExitReason;
using collapse_defaults::kGGrav;
using collapse_defaults::kKB;
using collapse_defaults::kMaxStepDlog10;
using collapse_defaults::kMp;
using collapse_defaults::kPi;

// ---------------------------------------------------------------------------
// LoadFretTable — read a 2-column ASCII table: nH[cm^-3]  f_ret
//
// Format: rows sorted by ascending nH, f_ret > 0; lines starting with '#' are
// comments, blank lines are skipped.  Any other line ends the process with an ERROR
// line and exit status 1.
// The returned vectors have equal length >= 1.
// The step-function convention: f_ret[i] applies while nH < nH[i+1].
// f_ret[last] applies for all nH >= nH[last].
// ---------------------------------------------------------------------------
inline std::pair<std::vector<double>, std::vector<double>> LoadFretTable(
    const std::string& path, const char* env_label) {
  std::ifstream fin(path);
  if (!fin.is_open()) {
    std::fprintf(stderr, "ERROR: cannot open %s '%s'\n", env_label,
                 path.c_str());
    std::exit(1);
  }
  std::vector<double> nH_tab, fret_tab;
  std::string line;
  for (int row = 1; std::getline(fin, line); ++row) {
    const std::size_t first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') continue;
    std::istringstream ss(line);
    double nH, fr;
    if (!(ss >> nH >> fr) || !(fr > 0.0) ||
        (!nH_tab.empty() && nH < nH_tab.back())) {
      std::fprintf(stderr,
                   "ERROR: %s '%s' line %d: expected two numbers, nH (ascending) "
                   "and f_ret (> 0)\n",
                   env_label, path.c_str(), row);
      std::exit(1);
    }
    nH_tab.push_back(nH);
    fret_tab.push_back(fr);
  }
  if (nH_tab.empty()) {
    std::fprintf(stderr, "ERROR: %s '%s' contains no valid rows\n", env_label,
                 path.c_str());
    std::exit(1);
  }
  return {nH_tab, fret_tab};
}

// ---------------------------------------------------------------------------
// update_fret — advance f_ret step-function when nH crosses next threshold
// ---------------------------------------------------------------------------
inline void update_fret(int& fret_idx, double& f_ret, double nH,
                        const std::vector<double>& fret_nH,
                        const std::vector<double>& fret_val) {
  while (fret_idx + 1 < static_cast<int>(fret_nH.size()) &&
         nH >= fret_nH[fret_idx + 1]) {
    ++fret_idx;
    f_ret = fret_val[fret_idx];
  }
}

// ---------------------------------------------------------------------------
// compute_tchem — chemistry timescale: min_i( y_i / |Δy_i / Δt| )
// ---------------------------------------------------------------------------
template <int N_sp>
inline double compute_tchem(double dt, const std::array<double, N_sp>& y,
                            const std::array<double, N_sp>& y_prev) {
  double t_chem = 1.0e50;
  for (int i = 0; i < N_sp; ++i) {
    const double dy = std::abs(y[i] - y_prev[i]);
    if (y[i] > 1.0e-30 && dy > 1.0e-40)
      t_chem = std::min(t_chem, dt * y[i] / dy);
  }
  return std::max(t_chem, dt);
}

// ---------------------------------------------------------------------------
// compute_diagnostics — Jeans mass and critical magnetic field
//
// lambda_J is the diameter of the core (Omukai 2000, ApJ 534, 809, Sect. 2.1;
// Nakauchi et al. 2021, MNRAS 502, 3394, Sect. 2).  M_J is the mass of a
// uniform sphere of diameter lambda_J, (4 pi/3) rho (lambda_J/2)^3 =
// (pi/6) rho lambda_J^3, and B_cr is eq. 43 of Nakauchi et al. 2021 with this
// M_J, (4 pi G M_J rho / lambda_J)^(1/2) (docs/physics/01_collapse_dynamics.md,
// Sect. 1.1.5).
// ---------------------------------------------------------------------------
inline void compute_diagnostics(double rho, double lmbd_J, double& MJ,
                                double& B_cr) {
  MJ = (kPi / 6.0) * rho * lmbd_J * lmbd_J * lmbd_J;
  B_cr = std::sqrt(4.0 * kPi * kGGrav * MJ * rho / lmbd_J);
}

// ---------------------------------------------------------------------------
// compute_timestep — dt update for next iteration
// ---------------------------------------------------------------------------
inline double compute_timestep(int it, int n_init_steps, double t_cool,
                               double t_eff, double t_chem, double dt_factor,
                               double dt_factor_chem, double dt_factor_init) {
  if (it <= n_init_steps) return dt_factor_init * t_eff;
  return std::min(dt_factor * std::min(t_cool, t_eff), dt_factor_chem * t_chem);
}

// ---------------------------------------------------------------------------
// update_thermodynamics — advance density, energy, temperature, pressure
//
// Computes drho and de from the current state, then updates rho, e, T_K, p,
// nH in place.  Returns false if e goes non-positive (caller should break).
// eos is the composition after the chemistry step, with m_H / m_p
// (eos.mass_factor_per_h_nucleus; nH = rho / (m_H m_p), mass_per_h_of).  T_K is
// the root of thermo::specific_internal_energy(eos, T_K) = e, searched in
// [1, 1e12] K (thermo::temperature_from_specific_internal_energy).
// ---------------------------------------------------------------------------
inline bool update_thermodynamics(double dt, double t_eff, double Lambda_net,
                                  double mu,
                                  const arche::thermo::EosComposition& eos,
                                  double& rho, double& e, double& T_K,
                                  double& p, double& nH, double& t) {
  double drho = dt * rho / t_eff;
  double de = -Lambda_net * dt + drho * p / (rho * rho);
  rho += drho;
  e += de;
  if (e <= 0.0) return false;
  T_K = arche::thermo::temperature_from_specific_internal_energy(eos, e);
  p = rho * kKB * T_K / (mu * kMp);
  nH = rho / (eos.mass_factor_per_h_nucleus * kMp);
  t += dt;
  return true;
}

// ---------------------------------------------------------------------------
// exit_code / exit_message — map ExitReason to numeric code and string
// ---------------------------------------------------------------------------
inline int to_exit_code(ExitReason reason) {
  switch (reason) {
    case ExitReason::Normal:
      return 0;
    case ExitReason::MaxIter:
      return 1;
    case ExitReason::NegEnergy:
      return 3;
    case ExitReason::NonFinite:
      return 4;
    case ExitReason::SolverFailed:
      return 5;
    case ExitReason::NonPhysical:
      return 6;
    default:
      return -1;
  }
}

inline const char* exit_message(ExitReason reason) {
  switch (reason) {
    case ExitReason::Normal:
      return "Normal: nH reached nH_stop";
    case ExitReason::MaxIter:
      return "Abnormal: max_iter reached";
    case ExitReason::NegEnergy:
      return "Abnormal: internal energy e <= 0";
    case ExitReason::NonFinite:
      return "Abnormal: NaN/Inf in nH, T_K or e";
    case ExitReason::SolverFailed:
      return "Abnormal: chem_full_step returned solver_failed";
    case ExitReason::NonPhysical:
      return "Abnormal: non-physical step (T_K <= 0, or T_K or e jumped by "
             "more than kMaxStepDlog10 dex)";
    default:
      return "Unknown";
  }
}

// ---------------------------------------------------------------------------
// report_exit — print exit status and return exit code
// ---------------------------------------------------------------------------
inline int report_exit(ExitReason reason, const char* label) {
  const int code = to_exit_code(reason);
  const char* msg = exit_message(reason);
  std::printf("=== EXIT code=%d: %s ===\n", code, msg);
  // Only Normal (nH ceiling) is an expected end of a collapse.
  if (reason != ExitReason::Normal)
    std::fprintf(stderr, "WARNING [%s]: %s\n", label, msg);
  return code;
}

// ---------------------------------------------------------------------------
// step_dlog10 — |log10(x / x_prev)| of one step [dex]; NaN when either value is
// not a positive finite number.  A NaN fails every `>` comparison, so it never
// trips the jump test or the tally.  check_exit screens the current values
// first; the previous values passed that screen a step earlier, except the
// initial state, which is not screened.
// ---------------------------------------------------------------------------
inline double step_dlog10(double x_prev, double x) {
  if (!(x_prev > 0.0) || !(x > 0.0) || !std::isfinite(x_prev) ||
      !std::isfinite(x))
    return std::numeric_limits<double>::quiet_NaN();
  return std::abs(std::log10(x / x_prev));
}

// ---------------------------------------------------------------------------
// check_exit — check exit conditions; returns true + sets reason if should exit
//
// nH, T_K, e are the state after the step; T_K_prev, e_prev the state before
// it.  Tests, in this order:
//   1. NonFinite    nH, T_K, e or nH_stop is NaN or +/-Inf
//   2. NegEnergy    e <= 0
//   3. NonPhysical  T_K <= 0, or |dlog10 T_K| or |dlog10 e| > kMaxStepDlog10
//   4. Normal       nH > nH_stop
// ---------------------------------------------------------------------------
// ORDER MATTERS.  Every test that marks a broken state comes before the
// expected end, because report_exit() does not warn for Normal.
//
// The finiteness test comes FIRST.  IEEE-754 makes `+Inf > x` true for any
// finite x, so a run whose state has diverged to +Inf would satisfy
// `nH > nH_stop` and be reported as a NORMAL end of the collapse.  NaN escapes
// the other way: `NaN > x` is false.  The same trap applies to `e`:
// `NaN <= 0.0` and `+Inf <= 0.0` are both false, so a non-finite internal
// energy would not be caught by the NegEnergy test either.
//
// A state can also be finite and still broken.  T_K, the EOS root at e, moves
// with the composition at fixed e, and if the same step crosses nH_stop a
// jump would be a silent Normal end.  The one-step jump test catches it first.
inline bool check_exit(double nH, double T_K, double e, double nH_stop,
                       double T_K_prev, double e_prev, ExitReason& reason) {
  if (!std::isfinite(nH) || !std::isfinite(T_K) || !std::isfinite(e) ||
      !std::isfinite(nH_stop)) {
    reason = ExitReason::NonFinite;
    return true;
  }
  if (e <= 0.0) {
    reason = ExitReason::NegEnergy;
    return true;
  }
  if (T_K <= 0.0 || step_dlog10(T_K_prev, T_K) > kMaxStepDlog10 ||
      step_dlog10(e_prev, e) > kMaxStepDlog10) {
    reason = ExitReason::NonPhysical;
    return true;
  }
  if (nH > nH_stop) {
    reason = ExitReason::Normal;
    return true;
  }
  return false;
}

// ---------------------------------------------------------------------------
// StepJumpTally — the largest one-step change of log10 T_K and log10 e in a
// run, printed after the exit line.  It shows how far a run stayed below
// kMaxStepDlog10, so the margin of the NonPhysical test can be read from any
// run's stdout.  Record every step that reaches check_exit.
// ---------------------------------------------------------------------------
struct StepJumpTally {
  double max_dlog10_T = 0.0;  // [dex]
  int step_T = -1;
  double nH_T = -1.0;         // density after that step [cm^-3]
  double max_dlog10_e = 0.0;  // [dex]
  int step_e = -1;
  double nH_e = -1.0;  // [cm^-3]

  void record(int step, double nH, double T_K_prev, double T_K, double e_prev,
              double e) {
    const double dT = step_dlog10(T_K_prev, T_K);
    const double de = step_dlog10(e_prev, e);
    if (dT > max_dlog10_T) {
      max_dlog10_T = dT;
      step_T = step;
      nH_T = nH;
    }
    if (de > max_dlog10_e) {
      max_dlog10_e = de;
      step_e = step;
      nH_e = nH;
    }
  }
};

inline void report_step_jumps(const StepJumpTally& tally) {
  std::printf(
      "step jump: max |dlog10 T_K| = %.3e dex (step %d, nH = %.3e cm^-3), "
      "max |dlog10 e| = %.3e dex (step %d, nH = %.3e cm^-3); NonPhysical "
      "limit %.3g dex\n",
      tally.max_dlog10_T, tally.step_T, tally.nH_T, tally.max_dlog10_e,
      tally.step_e, tally.nH_e, kMaxStepDlog10);
}

// ---------------------------------------------------------------------------
// report_exit_state — for an abnormal end, print the state before and after
// the last step to stderr (the HDF5 file gets the same values as attributes
// and the step's output row; see docs/output_schema.md).
// ---------------------------------------------------------------------------
inline void report_exit_state(const char* label, int step, double nH,
                              double T_K_prev, double T_K, double e_prev,
                              double e) {
  std::fprintf(stderr,
               "WARNING [%s]: last step %d: nH = %.6e cm^-3, T_K %.6e -> "
               "%.6e K (%.3e dex), e %.6e -> %.6e erg/g (%.3e dex)\n",
               label, step, nH, T_K_prev, T_K, step_dlog10(T_K_prev, T_K),
               e_prev, e, step_dlog10(e_prev, e));
}

// ---------------------------------------------------------------------------
// ConservationTally — run-level summary of the element/charge projection
//
// Why this exists: a projection that never fires is invisible in the output.
// This tally puts the number of projected steps into the run's own stdout and
// output file.
//
// Read the counts together with rows (= n_invariants).  chem_full_step_*()
// rejects an internal step whose projection declines and fails the call when it
// cannot complete, and the loop then breaks before record() is reached; so in a
// collapse app every recorded step is projected (n_projected == n_steps).  With
// rows == 0 every call fails on the first step.  An unprojected recorded step
// would mean that chem_full_step_*() reported success without projecting.
//
// ⚠ rows is the CONFIGURED count, not the count enforced on a step.  The
// projection weights each species by its own abundance, so a row whose carrier
// species are all zero contributes nothing and is dropped from that step's
// solve while the step still counts as projected.  That is correct — the row
// owes nothing — but it means rows == 11 with n_projected == n_steps does not
// assert that eleven rows carried a non-zero total on every step.  This tally
// does NOT detect a row that is wrongly inactive for the whole run; only a
// decline of the entire solve.
// ---------------------------------------------------------------------------
struct ConservationTally {
  // Counters are int because the collapse loop bound max_iter is int, so the
  // step count cannot exceed it.
  int n_steps = 0;                     // steps whose chemistry solve succeeded
  int n_projected = 0;                 // of which the projection was applied to
  int first_unprojected_step = -1;     // -1 = every step was projected
  double first_unprojected_nH = -1.0;  // [cm^-3]; -1 = every step was projected

  // Record one step whose chemistry solve succeeded.  nH [cm^-3] is the density
  // the step entered with.  Call this after the solver_failed check: a failed
  // step is rolled back and never enters the trajectory, and exit_code = 5
  // already reports it.
  //
  // Note the exact denominator: recording happens right after the kernel, so a
  // step whose LATER thermodynamic update fails (e <= 0, exit_code = 3) is
  // still counted here.  n_steps is "chemistry steps solved", which can exceed
  // the number of steps that completed the whole loop body by one.
  void record(bool projected, int step, double nH) {
    ++n_steps;
    if (projected) {
      ++n_projected;
      return;
    }
    if (first_unprojected_step < 0) {
      first_unprojected_step = step;
      first_unprojected_nH = nH;
    }
  }
};

// ---------------------------------------------------------------------------
// report_conservation — print the one-line projection summary to stdout
//
// run_collapse.sh does not tee or redirect stdout, so this line is not kept by
// the pipeline; write_conservation_attrs() is what survives with the data.
//
// A run that solved no steps at all prints "projected=0/0 (0.0%)" with
// first_unprojected=none.  That is the empty set, not a healthy run.
// ---------------------------------------------------------------------------
inline void report_conservation(const ConservationTally& t, int n_invariants) {
  const double pct =
      t.n_steps > 0 ? 100.0 * static_cast<double>(t.n_projected) / t.n_steps
                    : 0.0;
  if (t.first_unprojected_step < 0) {
    std::printf(
        "=== CONSERVATION rows=%d projected=%d/%d (%.1f%%)"
        " first_unprojected=none ===\n",
        n_invariants, t.n_projected, t.n_steps, pct);
  } else {
    std::printf(
        "=== CONSERVATION rows=%d projected=%d/%d (%.1f%%)"
        " first_unprojected=step %d at nH=%.4E cm^-3 ===\n",
        n_invariants, t.n_projected, t.n_steps, pct, t.first_unprojected_step,
        t.first_unprojected_nH);
  }
}

// ---------------------------------------------------------------------------
// write_conservation_attrs — record the summary as HDF5 FILE ATTRIBUTES
//
// Attributes, not datasets: a run-level summary needs no per-step column, and
// as attributes they leave every dataset name, shape and value unchanged.
//
// Written next to exit_code / exit_message by both collapse apps, so the two
// apps cannot drift apart on attribute names.
// ---------------------------------------------------------------------------
// Returns false if any of the five attributes could not be written.  An
// instrument whose own persistence can fail without saying so would reproduce
// the failure mode it exists to catch, so the status is returned rather than
// left to HDF5's stderr diagnostic.
inline bool write_conservation_attrs(hid_t fid, const ConservationTally& t,
                                     int n_invariants) {
  bool ok = h5utils::H5WriteIntAttr(fid, "conservation_rows", n_invariants);
  ok &= h5utils::H5WriteIntAttr(fid, "conservation_steps_total", t.n_steps);
  ok &= h5utils::H5WriteIntAttr(fid, "conservation_steps_projected",
                                t.n_projected);
  ok &= h5utils::H5WriteIntAttr(fid, "conservation_first_unprojected_step",
                                t.first_unprojected_step);
  ok &= h5utils::H5WriteDblAttr(fid, "conservation_first_unprojected_nH",
                                t.first_unprojected_nH);
  return ok;
}

// ---------------------------------------------------------------------------
// fail_choice_attr — stop the run after the root attribute `attr`, which
// records the non-default choice `value`, could not be written (or the
// following H5Fclose failed).  The output file, already closed, lacks the
// record of the choice and would read as a run with `default_value`; it has
// no other use, so it is removed and the process exits with code 1.
// ---------------------------------------------------------------------------
[[noreturn]] inline void fail_choice_attr(const std::string& h5_path,
                                          const char* attr, const char* value,
                                          const char* default_value) {
  const bool removed = std::remove(h5_path.c_str()) == 0;
  if (removed)
    std::fprintf(stderr,
                 "ERROR: could not write the %s attribute (%s) to %s; the "
                 "file does not record the choice, so it was removed\n",
                 attr, value, h5_path.c_str());
  else
    std::fprintf(stderr,
                 "ERROR: could not write the %s attribute (%s) to %s; the "
                 "file does not record the choice, and could not be removed: "
                 "do not read it as a run with %s\n",
                 attr, value, h5_path.c_str(), default_value);
  std::exit(1);
}

// ---------------------------------------------------------------------------
// read_fs_collision_coef_env — the collision coefficients of the O I and C I
// fine-structure cooling (cooling/fs_collision_coef.h) from METAL_OI_H_COEF,
// METAL_CI_H_COEF, METAL_FS_H2_COEF, METAL_FS_ELECTRON_COEF and METAL_FS_HE.
// An unset or empty variable leaves its field at its value (the caller passes
// the defaults).  Every variable is checked; an unknown name writes an error
// to stderr and the function returns false, and the caller then stops before
// the first step.
// ---------------------------------------------------------------------------
template <class E>
inline bool read_fs_choice_env(const char* var, E& out) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return true;
  if (arche::parse_fs_choice(env, out)) return true;
  std::fprintf(stderr, "ERROR: %s='%s' is not one of %s\n", var, env,
               arche::fs_choice_names<E>().c_str());
  return false;
}

inline bool read_fs_collision_coef_env(arche::FsCollisionCoef& out) {
  bool ok = read_fs_choice_env("METAL_OI_H_COEF", out.oi_h);
  ok = read_fs_choice_env("METAL_CI_H_COEF", out.ci_h) && ok;
  ok = read_fs_choice_env("METAL_FS_H2_COEF", out.h2) && ok;
  ok = read_fs_choice_env("METAL_FS_ELECTRON_COEF", out.electron) && ok;
  ok = read_fs_choice_env("METAL_FS_HE", out.he) && ok;
  return ok;
}

// ---------------------------------------------------------------------------
// write_fs_collision_coef_attr — root attribute fs_collision_coef (all five
// choices with their sources), written only when one of them is not the
// default, so that the default output keeps its attribute set; a missing
// attribute means the defaults.  Returns false if the write failed.
// ---------------------------------------------------------------------------
inline bool write_fs_collision_coef_attr(hid_t fid,
                                         const arche::FsCollisionCoef& f) {
  if (arche::fs_collision_coef_is_default(f)) return true;
  return h5utils::H5WriteStrAttr(fid, "fs_collision_coef",
                                 arche::fs_collision_coef_description(f));
}

// fail_fs_collision_coef_attr — fail_choice_attr for
// write_fs_collision_coef_attr.
[[noreturn]] inline void fail_fs_collision_coef_attr(
    const std::string& h5_path, const arche::FsCollisionCoef& f) {
  fail_choice_attr(
      h5_path, "fs_collision_coef",
      arche::fs_collision_coef_description(f, false).c_str(),
      arche::fs_collision_coef_description(arche::FsCollisionCoef{}, false)
          .c_str());
}

// ---------------------------------------------------------------------------
// Mass per H nucleus (arche::MassPerH, core/state.h) of the collapse apps.
//
// mass_per_h_name — the name of a choice: constant, composition.
// read_mass_per_h_env — the choice from the environment variable `var`
//   (PRIM_MASS_PER_H or METAL_MASS_PER_H), case-insensitive.  Unset or empty
//   leaves `out` at its value (the caller passes Constant).  An unknown name
//   writes an error to stderr and returns false; the caller then stops before
//   the first step.
// mass_per_h_of — m_H / m_p of the composition y under the choice m: the value
//   chem_full_step computes at its start (thermo::mass_factor_per_h_nucleus).
// write_mass_per_h_attr — root attribute mass_per_h, written only for a
//   non-default choice so that the default output keeps its attribute set; a
//   missing attribute means constant.  Returns false if the write failed.
// ---------------------------------------------------------------------------
inline const char* mass_per_h_name(arche::MassPerH m) {
  return m == arche::MassPerH::Composition ? "composition" : "constant";
}

inline bool read_mass_per_h_env(const char* var, arche::MassPerH& out) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return true;
  std::string v(env);
  for (char& c : v)
    if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
  if (v == "constant") {
    out = arche::MassPerH::Constant;
  } else if (v == "composition") {
    out = arche::MassPerH::Composition;
  } else {
    std::fprintf(stderr,
                 "ERROR: %s='%s' is not one of constant, composition\n", var,
                 env);
    return false;
  }
  return true;
}

// integrator_from_env — ChemParams::integrator from the environment variable `var`
//   (case-insensitive "be" / "backward_euler" or "bdf2"; unset or empty = the
//   default backward Euler).  Another value writes an error to stderr and ends the
//   process with status 1; the applications call it before the first step.  A
//   non-default choice is announced on stdout.
inline arche::Integrator integrator_from_env(const char* var) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return arche::Integrator::BackwardEuler;
  std::string v(env);
  for (char& c : v)
    if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
  if (v == "be" || v == "backward_euler") return arche::Integrator::BackwardEuler;
  if (v == "bdf2") {
    std::printf("=== integrator: bdf2 (%s) ===\n", var);
    return arche::Integrator::BackwardEulerBDF2;
  }
  std::fprintf(stderr, "ERROR: %s='%s' is not one of be, bdf2\n", var, env);
  std::exit(1);
}

// lw_cross_shield_from_env — ChemParams::lw_cross_shield from the environment
//   variable `var` (PRIM_LW_CROSS_SHIELD or METAL_LW_CROSS_SHIELD): "wg11" or unset /
//   empty = the default (H I shields H2 and HD, H2 shields HD; Wolcott-Green & Haiman
//   2011), "none" = self-shielding only.  Another value writes an error to stderr and
//   ends the process with status 1; the applications call it before the first step.
//   "none" is announced on stdout when `announce`.
inline arche::LwCrossShield lw_cross_shield_from_env(const char* var,
                                                     bool announce = true) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0' || std::string(env) == "wg11")
    return arche::LwCrossShield::wg11;
  if (std::string(env) == "none") {
    if (announce) std::printf("=== LW cross-shielding: none (%s) ===\n", var);
    return arche::LwCrossShield::none;
  }
  std::fprintf(stderr, "ERROR: %s='%s' is not one of wg11, none\n", var, env);
  std::exit(1);
}

// hd_cooling_from_env — ChemParams::hd_cooling from the environment variable `var`
//   (PRIM_HD_COOLING or METAL_HD_COOLING): "ncr" or unset / empty = the default
//   (interpolation between the low-density limit and the LTE limit of Coppola et
//   al. 2011), "lipovka2005" = the Lipovka et al. (2005) eq. 4 form at
//   every T (the form before the option).  Another value writes an error to stderr
//   and ends the process with status 1; the applications call it before the first
//   step.  "lipovka2005" is announced on stdout when `announce`.
inline arche::HdCooling hd_cooling_from_env(const char* var, bool announce = true) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0' || std::string(env) == "ncr")
    return arche::HdCooling::ncr;
  if (std::string(env) == "lipovka2005") {
    if (announce) std::printf("=== HD cooling: lipovka2005 (%s) ===\n", var);
    return arche::HdCooling::lipovka2005;
  }
  std::fprintf(stderr, "ERROR: %s='%s' is not one of ncr, lipovka2005\n", var, env);
  std::exit(1);
}

// dplus_h2_rate_from_env — ChemParams::dplus_h2_rate from the environment variable
//   `var` (PRIM_DPLUS_H2_RATE or METAL_DPLUS_H2_RATE): "ga08" or unset / empty = the
//   default (Glover & Abel 2008 No. 39), "constant" = 1.6e-9, "langevin" = 2.1e-9,
//   "faure2024" = 1.5e-9 cm^3 s^-1.  Another value writes an error to stderr and ends
//   the process with status 1; the applications call it before the first step.  A
//   choice other than ga08 is announced on stdout when `announce`.
inline arche::DplusH2Rate dplus_h2_rate_from_env(const char* var,
                                                 bool announce = true) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0' || std::string(env) == "ga08")
    return arche::DplusH2Rate::ga08;
  const std::string v(env);
  arche::DplusH2Rate r;
  if (v == "constant") r = arche::DplusH2Rate::constant;
  else if (v == "langevin") r = arche::DplusH2Rate::langevin;
  else if (v == "faure2024") r = arche::DplusH2Rate::faure2024;
  else {
    std::fprintf(stderr, "ERROR: %s='%s' is not one of ga08, constant, langevin, faure2024\n",
                 var, env);
    std::exit(1);
  }
  if (announce) std::printf("=== D+ + H2 rate: %s (%s) ===\n", env, var);
  return r;
}

template <class Set>
inline double mass_per_h_of(const std::array<double, Set::N>& y,
                            arche::MassPerH m) {
  return m == arche::MassPerH::Composition
             ? arche::composition::mass_number_per_h<Set>(y)
             : arche::kMassPerHConstant;
}

inline arche::ContEscape continuum_escape_from_env(const char* name) {
  const char* value = std::getenv(name);
  if (!value || !*value) return arche::ContEscape::model_default;
  const std::string_view choice(value);
  if (choice == "step") return arche::ContEscape::step;
  if (choice == "smooth") return arche::ContEscape::smooth;
  std::fprintf(stderr, "ERROR: %s='%s' must be step or smooth\n", name, value);
  std::exit(EXIT_FAILURE);
}

inline bool write_mass_per_h_attr(hid_t fid, arche::MassPerH m) {
  if (m == arche::MassPerH::Constant) return true;
  return h5utils::H5WriteStrAttr(
      fid, "mass_per_h",
      "composition (m_H = m_p sum_i A_i y_i, A_i the nucleons of species i)");
}

// ---------------------------------------------------------------------------
// read_grain_balance_env — the grain energy balance from environment variable
// `var` (METAL_GRAIN_BALANCE).  Unset or empty leaves `out` at its value (the
// caller passes ChemParams{}.grain_balance, EmitterField).  An unknown name
// writes an error to stderr and returns false; the caller then stops before the first step.
// ---------------------------------------------------------------------------
inline bool read_grain_balance_env(const char* var, arche::GrainBalance& out) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return true;
  if (arche::parse_grain_balance(env, out)) return true;
  std::fprintf(stderr, "ERROR: %s='%s' is not one of %s\n", var, env,
               arche::kGrainBalanceNames);
  return false;
}

// ---------------------------------------------------------------------------
// write_grain_balance_attr — root attribute grain_balance, written only for a
// choice other than TgasField (the default before EmitterField), so that a run
// with tgas_field keeps the attribute set of the earlier output; a missing
// attribute means tgas_field.  The default, EmitterField, writes it.  Returns
// false if the write failed.
// ---------------------------------------------------------------------------
inline bool write_grain_balance_attr(hid_t fid, arche::GrainBalance b) {
  if (b == arche::GrainBalance::TgasField) return true;
  return h5utils::H5WriteStrAttr(fid, "grain_balance",
                                 std::string(arche::grain_balance_name(b)) +
                                     " (" +
                                     arche::grain_balance_description(b) + ")");
}

// ---------------------------------------------------------------------------
// read_photo_reverse_field_env — the radiation field of the photon-emitting
// reverse reactions from environment variable `var`
// (METAL_PHOTO_REVERSE_FIELD).  Unset or empty leaves `out` at its value (the
// caller passes ChemParams{}.photo_reverse_field, Mix).  An unknown name writes
// an error to stderr and returns false; the caller then stops before the first step.
// ---------------------------------------------------------------------------
inline bool read_photo_reverse_field_env(const char* var,
                                         arche::PhotoReverseField& out) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return true;
  if (arche::parse_photo_reverse_field(env, out)) return true;
  std::fprintf(stderr, "ERROR: %s='%s' is not one of tgas, mix\n", var, env);
  return false;
}

// ---------------------------------------------------------------------------
// write_photo_reverse_field_attr — root attribute photo_reverse_field, written
// only for a choice other than Tgas (the default before Mix), so that a run
// with tgas keeps the attribute set of the earlier output; a missing attribute
// means tgas.  The default, Mix, writes it.  Returns false if the write
// failed.
// ---------------------------------------------------------------------------
inline bool write_photo_reverse_field_attr(hid_t fid,
                                           arche::PhotoReverseField f) {
  if (f == arche::PhotoReverseField::Tgas) return true;
  return h5utils::H5WriteStrAttr(
      fid, "photo_reverse_field",
      std::string(arche::photo_reverse_field_name(f)) + " (" +
          arche::photo_reverse_field_description(f) + ")");
}

// ---------------------------------------------------------------------------
// read_h2heat_ncr_env — the critical density of the H2 formation heating from
// environment variable `var` (PRIM_H2HEAT_NCR or METAL_H2HEAT_NCR).  Unset or
// empty leaves `out` at its value (the caller passes ChemParams{}.h2heat_ncr,
// Cascade).  An unknown name writes an error to stderr and returns false; the caller then stops
// before the first step.
// ---------------------------------------------------------------------------
inline bool read_h2heat_ncr_env(const char* var, arche::H2HeatNcr& out) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return true;
  if (arche::parse_h2heat_ncr(env, out)) return true;
  std::fprintf(stderr, "ERROR: %s='%s' is not one of %s\n", var, env,
               arche::kH2HeatNcrNames);
  return false;
}

// ---------------------------------------------------------------------------
// read_h2heat_cascade_env — the sub-options of h2heat_ncr = cascade from the
// environment variables <prefix>_H2HEAT_CASCADE_{SPLIT, GRAIN, GRAIN_WEIGHTS,
// HIGHV, ROT, XROT, LOWT} (prefix PRIM or METAL).  Unset or empty leaves a
// field at its default.  Errors (written to stderr; the caller stops before
// the first step): an unknown name or malformed weights; a non-default value
// while h2heat_ncr is not cascade; GRAIN_WEIGHTS without GRAIN = mix, or
// GRAIN = mix without GRAIN_WEIGHTS; a non-default GRAIN or any GRAIN_WEIGHTS
// when the model has no grains (has_grain = false).
// ---------------------------------------------------------------------------
inline bool read_h2heat_cascade_env(const char* prefix, arche::H2HeatNcr ncr,
                                    bool has_grain, arche::H2HeatCascade& out) {
  const std::string pre = std::string(prefix) + "_H2HEAT_CASCADE_";
  const bool cascade = (ncr == arche::H2HeatNcr::Cascade);
  bool ok = true;
  auto get = [](const std::string& var) -> const char* {
    const char* env = std::getenv(var.c_str());
    return (env && env[0] != '\0') ? env : nullptr;
  };
  // One enumerated sub-option: parse, then reject a non-default value
  // outside the cascade choice.
  auto one = [&](const char* key, auto& field, const char* names) {
    const std::string var = pre + key;
    const char* env = get(var);
    if (!env) return;
    auto v = field;
    if (!arche::parse_h2heat_cascade(env, v)) {
      std::fprintf(stderr, "ERROR: %s='%s' is not one of %s\n", var.c_str(),
                   env, names);
      ok = false;
      return;
    }
    if (!cascade && v != field) {
      std::fprintf(stderr,
                   "ERROR: %s='%s' needs %s_H2HEAT_NCR=cascade (it is %s)\n",
                   var.c_str(), env, prefix, arche::h2heat_ncr_name(ncr));
      ok = false;
      return;
    }
    field = v;
  };
  one("SPLIT", out.split, "nascent, present, nascent_xrot");
  one("GRAIN", out.grain, "silicate, icy, carbonaceous, mix");
  one("HIGHV", out.highv, "copy_v3, scale_v");
  one("ROT", out.rot, "lte, jmax");
  one("XROT", out.xrot, "cooling, zero, one");
  one("LOWT", out.lowt, "fix, extrap");
  const std::string wvar = pre + "GRAIN_WEIGHTS";
  if (const char* env = get(wvar)) {
    std::array<double, 3> w{};
    if (!arche::parse_h2heat_cascade_weights(env, w)) {
      std::fprintf(stderr,
                   "ERROR: %s='%s' is not of the form "
                   "silicate:W,icy:W,carbonaceous:W (each W >= 0, at least "
                   "one item, sum 1 within 1e-12)\n",
                   wvar.c_str(), env);
      ok = false;
    } else if (!cascade || out.grain != arche::H2HeatCascadeGrain::Mix) {
      std::fprintf(stderr,
                   "ERROR: %s='%s' needs %s_H2HEAT_NCR=cascade and "
                   "%sGRAIN=mix\n",
                   wvar.c_str(), env, prefix, pre.c_str());
      ok = false;
    } else {
      out.grain_weights = w;
    }
  } else if (ok && cascade && out.grain == arche::H2HeatCascadeGrain::Mix) {
    std::fprintf(stderr, "ERROR: %sGRAIN=mix needs %s\n", pre.c_str(),
                 wvar.c_str());
    ok = false;
  }
  if (ok && !has_grain &&
      (out.grain != arche::H2HeatCascadeGrain::Silicate || get(wvar))) {
    std::fprintf(stderr,
                 "ERROR: %sGRAIN / %s are not read by this model (no grains); "
                 "unset them\n",
                 pre.c_str(), wvar.c_str());
    ok = false;
  }
  return ok;
}

// ---------------------------------------------------------------------------
// write_h2heat_ncr_attr — root attribute h2heat_ncr, written only for a
// choice other than Omukai2000 (the default before Cascade), so that a run
// with omukai2000 keeps the attribute set of the earlier output; a missing
// attribute means omukai2000.  The default, Cascade, writes it.  Returns false
// if the write failed.
// ---------------------------------------------------------------------------
inline bool write_h2heat_ncr_attr(hid_t fid, arche::H2HeatNcr c) {
  if (c == arche::H2HeatNcr::Omukai2000) return true;
  return h5utils::H5WriteStrAttr(fid, "h2heat_ncr",
                                 std::string(arche::h2heat_ncr_name(c)) + " (" +
                                     arche::h2heat_ncr_description(c) + ")");
}

// ---------------------------------------------------------------------------
// write_h2heat_cascade_attr — root attribute h2heat_cascade (sub-options and
// the sha256 of the tables), written only for h2heat_ncr = cascade.  Returns
// false if the write failed.
// ---------------------------------------------------------------------------
inline bool write_h2heat_cascade_attr(hid_t fid, arche::H2HeatNcr ncr,
                                      const arche::H2HeatCascade& c) {
  if (ncr != arche::H2HeatNcr::Cascade) return true;
  return h5utils::H5WriteStrAttr(fid, "h2heat_cascade",
                                 arche::h2heat_cascade_description(c));
}

// ---------------------------------------------------------------------------
// LW spectral shape of the collapse apps (kinetics/lw_spectrum.h).
//
// LwSpectrumChoice — the shape, the black-body temperature (blackbody only)
//   and the H- photodetachment factor it gives (ChemShielding::Hm_photodetach).
// read_lw_spectrum_env — the shape from <prefix>_LW_SPECTRUM (flat, powerlaw,
//   blackbody; case-insensitive) and T_bb [K] from <prefix>_LW_TBB (prefix PRIM
//   or METAL).  Unset or empty leaves the default (flat).  Errors (written to
//   stderr; the caller stops before the first step): an unknown name;
//   blackbody without <prefix>_LW_TBB; <prefix>_LW_TBB without blackbody; a
//   T_bb that is not a number in [kLwTbbMin, kLwTbbMax].
// lw_spectrum_description — one line for stdout and the HDF5 attribute.
// write_lw_spectrum_attr — root attributes lw_spectrum (the description) and
//   Hm_photodetach, written only for a shape other than flat so that the
//   default output keeps its attribute set; missing attributes mean flat
//   (Hm_photodetach = 1).  Returns false if a write failed.
// ---------------------------------------------------------------------------
struct LwSpectrumChoice {
  arche::LwSpectrum shape = arche::LwSpectrum::Flat;
  double T_bb_K = 0.0;
  double Hm_photodetach = 1.0;
};

inline bool read_lw_spectrum_env(const char* prefix, LwSpectrumChoice& out) {
  const std::string svar = std::string(prefix) + "_LW_SPECTRUM";
  const std::string tvar = std::string(prefix) + "_LW_TBB";
  const char* senv = std::getenv(svar.c_str());
  const char* tenv = std::getenv(tvar.c_str());
  if (senv && senv[0] == '\0') senv = nullptr;
  if (tenv && tenv[0] == '\0') tenv = nullptr;
  LwSpectrumChoice c;
  if (senv && !arche::parse_lw_spectrum(senv, c.shape)) {
    std::fprintf(stderr, "ERROR: %s='%s' is not one of %s\n", svar.c_str(),
                 senv, arche::kLwSpectrumNames);
    return false;
  }
  const bool bb = c.shape == arche::LwSpectrum::Blackbody;
  if (bb && !tenv) {
    std::fprintf(stderr, "ERROR: %s=blackbody needs %s [K]\n", svar.c_str(),
                 tvar.c_str());
    return false;
  }
  if (!bb && tenv) {
    std::fprintf(stderr, "ERROR: %s='%s' needs %s=blackbody\n", tvar.c_str(),
                 tenv, svar.c_str());
    return false;
  }
  if (bb) {
    double v = std::numeric_limits<double>::quiet_NaN();
    try {
      std::size_t pos = 0;
      v = std::stod(tenv, &pos);
      if (tenv[pos] != '\0') v = std::numeric_limits<double>::quiet_NaN();
    } catch (const std::exception&) {
    }
    if (!(v >= arche::kLwTbbMin && v <= arche::kLwTbbMax)) {
      std::fprintf(stderr,
                   "ERROR: %s='%s' is not a temperature in [%g, %g] K\n",
                   tvar.c_str(), tenv, arche::kLwTbbMin, arche::kLwTbbMax);
      return false;
    }
    c.T_bb_K = v;
  }
  c.Hm_photodetach = arche::hminus_photodetach_factor(c.shape, c.T_bb_K);
  out = c;
  return true;
}

inline std::string lw_spectrum_description(const LwSpectrumChoice& c) {
  char buf[256];
  switch (c.shape) {
    case arche::LwSpectrum::Flat:
      std::snprintf(buf, sizeof buf,
                    "flat (J_nu independent of nu, 0.74-13.6 eV; "
                    "Hm_photodetach = 1)");
      break;
    case arche::LwSpectrum::PowerLaw:
      std::snprintf(buf, sizeof buf,
                    "powerlaw (J_nu proportional to nu^-1 below 13.6 eV, "
                    "J_LW21 at 12.4 eV; Hm_photodetach = %.6g)",
                    c.Hm_photodetach);
      break;
    case arche::LwSpectrum::Blackbody:
      std::snprintf(buf, sizeof buf,
                    "blackbody (J_nu proportional to B_nu(T_bb), T_bb = %.6g "
                    "K, below 13.6 eV, J_LW21 at 12.4 eV; Hm_photodetach = "
                    "%.6g)",
                    c.T_bb_K, c.Hm_photodetach);
      break;
  }
  return buf;
}

inline bool write_lw_spectrum_attr(hid_t fid, const LwSpectrumChoice& c) {
  if (c.shape == arche::LwSpectrum::Flat) return true;
  return h5utils::H5WriteStrAttr(fid, "lw_spectrum",
                                 lw_spectrum_description(c)) &&
         h5utils::H5WriteDblAttr(fid, "Hm_photodetach", c.Hm_photodetach);
}

// photo_reverse_levels_from_env — ChemParams::photo_reverse_levels from the
//   environment variable `var` (PRIM_PHOTO_REVERSE_LEVELS or
//   METAL_PHOTO_REVERSE_LEVELS): "populations" or unset / empty = the default (the
//   case-B photon reverse weighted by the H(n) populations), "lte" = every level at
//   LTE (the coefficients before the option).  Another value writes an error to
//   stderr and ends the process with status 1; the applications call it before the
//   first step.  "lte" is announced on stdout when `announce`.
inline arche::PhotoReverseLevels photo_reverse_levels_from_env(
    const char* var, bool announce = true) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0' || std::string(env) == "populations")
    return arche::PhotoReverseLevels::populations;
  if (std::string(env) == "lte") {
    if (announce) std::printf("=== case-B photon reverse: lte levels (%s) ===\n", var);
    return arche::PhotoReverseLevels::lte;
  }
  std::fprintf(stderr, "ERROR: %s='%s' is not one of populations, lte\n", var, env);
  std::exit(1);
}

// write_photo_reverse_levels_attr — root attribute photo_reverse_levels = "lte",
//   written only for the non-default choice (missing = populations).  Returns false
//   if the write failed.
inline bool write_photo_reverse_levels_attr(hid_t fid, arche::PhotoReverseLevels c) {
  if (c == arche::PhotoReverseLevels::populations) return true;
  return h5utils::H5WriteStrAttr(fid, "photo_reverse_levels", "lte");
}

// write_hd_cooling_attr — root attribute hd_cooling = "ncr" or "lipovka2005", written
//   for every choice: files written before the option have no attribute and used the
//   lipovka2005 coefficient, so a missing attribute cannot stand for the new default.
//   Returns false if the write failed.
inline bool write_hd_cooling_attr(hid_t fid, arche::HdCooling c) {
  return h5utils::H5WriteStrAttr(
      fid, "hd_cooling", c == arche::HdCooling::ncr ? "ncr" : "lipovka2005");
}

// dplus_h2_rate_name — "ga08", "constant", "langevin" or "faure2024".
inline const char* dplus_h2_rate_name(arche::DplusH2Rate r) {
  switch (r) {
    case arche::DplusH2Rate::constant: return "constant";
    case arche::DplusH2Rate::langevin: return "langevin";
    case arche::DplusH2Rate::faure2024: return "faure2024";
    case arche::DplusH2Rate::ga08: break;
  }
  return "ga08";
}

// write_dplus_h2_rate_attr — root attribute dplus_h2_rate, written only for the
//   non-default choice (missing = ga08).  Returns false if the write failed.
inline bool write_dplus_h2_rate_attr(hid_t fid, arche::DplusH2Rate r) {
  if (r == arche::DplusH2Rate::ga08) return true;
  return h5utils::H5WriteStrAttr(fid, "dplus_h2_rate", dplus_h2_rate_name(r));
}

// write_lw_cross_shield_attr — root attribute lw_cross_shield = "none", written only
//   for the non-default choice (missing = wg11).  Returns false if the write failed.
inline bool write_lw_cross_shield_attr(hid_t fid, arche::LwCrossShield c) {
  if (c == arche::LwCrossShield::wg11) return true;
  return h5utils::H5WriteStrAttr(fid, "lw_cross_shield", "none");
}

// ---------------------------------------------------------------------------
// read_yhe_env — the initial He/H number ratio from the environment variable
// `var` (PRIM_YHE or METAL_YHE).  Unset or empty leaves `yHe` at its value (the
// abundance set's).  A value that is not a finite number >= 0 writes an error
// to stderr and returns false.
// ---------------------------------------------------------------------------
inline bool read_yhe_env(const char* var, double& yHe) {
  return env_number::read(var, yHe, env_number::kNonNegative);
}

// ---------------------------------------------------------------------------
// check_yhe_mass_per_h — a He/H off the abundance set's (`yhe_var`) together
// with mass_per_h = Constant (`mass_var`) is rejected: the constant m_H assumes
// He/H = 8.33e-2, so rho = n_H m_H, e <-> T and every per-mass rate would
// disagree with the y of the run (by 1.3 % in m_H for He/H = 0.0789).  Writes
// an error to stderr and returns false; the caller then stops before the first
// step.
// ---------------------------------------------------------------------------
inline bool check_yhe_mass_per_h(const char* yhe_var, const char* mass_var,
                                 double yHe, double yHe_set,
                                 arche::MassPerH m) {
  if (m != arche::MassPerH::Constant || yHe == yHe_set) return true;
  std::fprintf(stderr,
               "ERROR: %s=%.17g differs from the abundance set's He/H %.17g, "
               "which %s=constant assumes; set %s=composition\n",
               yhe_var, yHe, yHe_set, mass_var, mass_var);
  return false;
}

}  // namespace collapse_driver
