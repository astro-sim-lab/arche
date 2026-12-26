// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// exit_classification_gate.cc — CTest gate for collapse_driver::check_exit
//
// THE BUGS THIS LOCKS OUT
//   (a) Non-finite state reported as a normal end.  check_exit used to test
//   the density ceiling BEFORE testing finiteness:
//       if (nH > nH_stop)      -> Normal
//       if (!isfinite(nH) || !isfinite(T_K)) -> NonFinite
//       if (e <= 0.0)          -> NegEnergy
//   IEEE-754 makes `+Inf > x` true for every finite x, so a run that diverged
//   to +Inf in nH satisfied the ceiling test and was reported as a NORMAL
//   end of the collapse.  report_exit() emits no warning for Normal, so the
//   failure was silent.  NaN went the other way (`NaN > x` is false) and
//   was already classified correctly — only the infinities leaked.
//   `e` leaked in both directions: `NaN <= 0.0` and `+Inf <= 0.0` are both
//   false, so a non-finite internal energy was not caught at all.
//   Observed in the field twice: the 2026-07-22 record ("T≈51,703 K reported as
//   the 1e5 K ceiling") and the 2026-08-06 FUV runs (reported "T ceiling", real
//   T_max 50,191 K and 82,777 K).
//
//   (b) Finite but broken state reported as a normal end.  After a chemistry
//   step returned abundances far outside their physical range, T_K moved by
//   many decades in one step while staying finite (e.g. 3.6e4 K -> 9.5e10 K,
//   or 5.1e4 K -> 563 K -> 9.7e14 K), and the run, when the same step crossed
//   nH_stop, ended as Normal without a warning.  The one-step jump test
//   (|dlog10 T_K| or |dlog10 e| > kMaxStepDlog10 -> NonPhysical) now comes
//   before the ceiling.
//
//   The exit table has no temperature ceiling: code 2 is unused, and a smooth
//   step above 1e5 K does not end the run.
//
// SUB-CHECKS
//   (1) negative tests: 3 state variables x {NaN, +Inf, -Inf} = 9 injections,
//       every one must classify as NonFinite;
//   (2) the caller-supplied ceiling nH_stop is screened too (3 injections);
//   (3) ordering regression for (a): +Inf in nH or T_K must NOT be Normal;
//   (4) healthy paths classify as before (Normal / NegEnergy / no-exit), and a
//       smooth state above 1e5 K does not exit;
//   (5) NonPhysical: jump threshold boundary in T_K and e (both signs),
//       T_K <= 0, and the recorded field cases;
//   (6) ordering for (b): a jump in the same step as the nH_stop crossing is
//       NonPhysical; NegEnergy and NonFinite still win.
//   (7) step_dlog10: NaN for NaN, Inf, zero or negative input; a finite
//       number of dex otherwise (including a ratio that overflows).
//   (8) to_exit_code: 0, 1, 3, 4, 5, 6 for the six reasons; code 2 is unused.
//
// DETECTION POWER (negative control)
//   Measured 2026-08-06 for (a): replaying sub-check (1) against the OLD
//   ordering (which also had a temperature ceiling) fails 5 of 9 (nH=+Inf ->
//   Normal, T_K=+Inf -> the ceiling, e=NaN and e=+Inf -> no-exit, e=-Inf ->
//   NegEnergy).
//   Measured 2026-10-11 for (b): compiling this file against the previous
//   check_exit (no jump test) failed every case that expects NonPhysical.
//
// Header-only and data-free.  Run directly: ./exit_classification_gate

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "collapse_driver.h"

namespace {

using collapse_defaults::ExitReason;
using collapse_defaults::kMaxStepDlog10;
using collapse_driver::check_exit;

int g_failures = 0;

const char* reason_name(ExitReason r) {
  switch (r) {
    case ExitReason::Normal:       return "Normal";
    case ExitReason::MaxIter:      return "MaxIter";
    case ExitReason::NegEnergy:    return "NegEnergy";
    case ExitReason::NonFinite:    return "NonFinite";
    case ExitReason::SolverFailed: return "SolverFailed";
    case ExitReason::NonPhysical:  return "NonPhysical";
    default:                       return "Unknown";
  }
}

// Expect check_exit(...) == want_exit, and (when it exits) reason == want.
// expect_step gives the state before the step; expect uses a step that left
// T_K and e unchanged, so only the ceilings and screens are exercised.
void expect_step(const std::string& label, double nH, double T_K_prev,
                 double T_K, double e_prev, double e, double nH_stop,
                 bool want_exit, ExitReason want) {
  ExitReason got = ExitReason::MaxIter;  // sentinel: never produced by check_exit
  const bool exited = check_exit(nH, T_K, e, nH_stop, T_K_prev, e_prev, got);

  bool ok = (exited == want_exit);
  if (ok && want_exit) ok = (got == want);

  if (!ok) {
    ++g_failures;
    std::printf("  FAIL %-46s -> exit=%d reason=%s (want exit=%d reason=%s)\n",
                label.c_str(), static_cast<int>(exited), reason_name(got),
                static_cast<int>(want_exit), reason_name(want));
  } else {
    std::printf("  ok   %-46s -> %s\n", label.c_str(),
                exited ? reason_name(got) : "no-exit");
  }
}

void expect(const std::string& label, double nH, double T_K, double e,
            double nH_stop, bool want_exit, ExitReason want) {
  expect_step(label, nH, T_K, T_K, e, e, nH_stop, want_exit, want);
}

// step_dlog10 must return a number in dex, or NaN for any input that is not a
// positive finite pair.  NaN fails every `>`, so such states never reach the
// jump test (check_exit screens them first).
void expect_dlog10(const std::string& label, double x_prev, double x,
                   bool want_nan, double want_value) {
  const double got = collapse_driver::step_dlog10(x_prev, x);
  bool ok = want_nan ? std::isnan(got)
                     : (std::isfinite(got) &&
                        std::abs(got - want_value) <= 1.0e-12);
  if (!ok) ++g_failures;
  std::printf("  %s %-46s -> %.6e dex\n", ok ? "ok  " : "FAIL", label.c_str(),
              got);
}

}  // namespace

int main() {
  const double qnan = std::numeric_limits<double>::quiet_NaN();
  const double pinf = std::numeric_limits<double>::infinity();
  const double ninf = -std::numeric_limits<double>::infinity();

  // A healthy mid-collapse state, well inside every ceiling.
  const double nH_ok = 1.0e6;
  const double T_ok = 500.0;
  const double e_ok = 1.0e10;
  const double stop_ok = 1.0e23;

  std::printf("exit_classification_gate\n");
  std::printf("  nH_stop = %.3e cm^-3, jump limit = %.3g dex\n\n", stop_ok,
              kMaxStepDlog10);

  // ── (1) 9 injections: 3 state variables x {NaN, +Inf, -Inf} ──────────────
  std::printf("(1) non-finite state variables must classify as NonFinite\n");
  const struct { const char* name; double v; } bad[] = {
      {"NaN", qnan}, {"+Inf", pinf}, {"-Inf", ninf}};

  for (const auto& b : bad) {
    expect(std::string("nH  = ") + b.name, b.v, T_ok, e_ok, stop_ok, true,
           ExitReason::NonFinite);
    expect(std::string("T_K = ") + b.name, nH_ok, b.v, e_ok, stop_ok, true,
           ExitReason::NonFinite);
    expect(std::string("e   = ") + b.name, nH_ok, T_ok, b.v, stop_ok, true,
           ExitReason::NonFinite);
  }

  // ── (2) the caller-supplied ceiling is screened too ──────────────────────
  std::printf("\n(2) non-finite nH_stop must classify as NonFinite\n");
  for (const auto& b : bad)
    expect(std::string("nH_stop = ") + b.name, nH_ok, T_ok, e_ok, b.v, true,
           ExitReason::NonFinite);

  // ── (3) ordering regression — the exact shape of the original bug ────────
  std::printf("\n(3) ordering regression (the bug this gate locks out)\n");
  // The first returned Normal before the fix; the second keeps +Inf in T_K
  // apart from the density ceiling in the same step.
  expect("nH=+Inf must NOT be Normal", pinf, T_ok, e_ok, stop_ok, true,
         ExitReason::NonFinite);
  expect("T_K=+Inf + nH_stop crossed must NOT be Normal", stop_ok * 1.001,
         pinf, e_ok, stop_ok, true, ExitReason::NonFinite);
  expect("T_K=NaN + nH_stop crossed must NOT be Normal", stop_ok * 1.001,
         qnan, e_ok, stop_ok, true, ExitReason::NonFinite);
  expect("e=NaN + nH_stop crossed must NOT be Normal", stop_ok * 1.001, T_ok,
         qnan, stop_ok, true, ExitReason::NonFinite);
  // e=NaN / e=+Inf used to fall through every test and return false (no exit).
  expect("e=NaN must NOT be no-exit", nH_ok, T_ok, qnan, stop_ok, true,
         ExitReason::NonFinite);
  expect("e=+Inf must NOT be no-exit", nH_ok, T_ok, pinf, stop_ok, true,
         ExitReason::NonFinite);
  // NaN was already classified correctly before the fix; keep it locked.
  expect("nH=NaN still NonFinite", qnan, T_ok, e_ok, stop_ok, true,
         ExitReason::NonFinite);

  // ── (4) healthy paths unchanged ──────────────────────────────────────────
  std::printf("\n(4) finite-state classification is unchanged\n");
  expect("nH just below nH_stop -> no exit", stop_ok * 0.999, T_ok, e_ok,
         stop_ok, false, ExitReason::Normal);
  expect("nH above nH_stop -> Normal", stop_ok * 1.001, T_ok, e_ok, stop_ok,
         true, ExitReason::Normal);
  expect("T_K above 1e5 K, smooth -> no exit (no T ceiling)", nH_ok, 1.1e5,
         e_ok, stop_ok, false, ExitReason::Normal);
  expect("T_K above 1e5 K + nH_stop crossed -> Normal", stop_ok * 1.001, 1.1e5,
         e_ok, stop_ok, true, ExitReason::Normal);
  expect("e == 0 -> NegEnergy", nH_ok, T_ok, 0.0, stop_ok, true,
         ExitReason::NegEnergy);
  expect("e < 0 -> NegEnergy", nH_ok, T_ok, -1.0, stop_ok, true,
         ExitReason::NegEnergy);
  expect("healthy state -> no exit", nH_ok, T_ok, e_ok, stop_ok, false,
         ExitReason::Normal);

  // ── (5) NonPhysical: one-step jump and T_K <= 0 ──────────────────────────
  std::printf("\n(5) one-step jump in T_K or e, and T_K <= 0\n");
  // Factors just inside / outside the threshold: 10^(limit -/+ 1e-6 dex).
  const double f_in = std::pow(10.0, kMaxStepDlog10 - 1.0e-6);
  const double f_out = std::pow(10.0, kMaxStepDlog10 + 1.0e-6);
  expect_step("T_K up just inside the limit -> no exit", nH_ok, T_ok,
              T_ok * f_in, e_ok, e_ok, stop_ok, false, ExitReason::Normal);
  expect_step("T_K up just beyond the limit -> NonPhysical", nH_ok, T_ok,
              T_ok * f_out, e_ok, e_ok, stop_ok, true, ExitReason::NonPhysical);
  expect_step("T_K down just inside the limit -> no exit", nH_ok, T_ok,
              T_ok / f_in, e_ok, e_ok, stop_ok, false, ExitReason::Normal);
  expect_step("T_K down just beyond the limit -> NonPhysical", nH_ok, T_ok,
              T_ok / f_out, e_ok, e_ok, stop_ok, true, ExitReason::NonPhysical);
  expect_step("e up just inside the limit -> no exit", nH_ok, T_ok, T_ok,
              e_ok, e_ok * f_in, stop_ok, false, ExitReason::Normal);
  expect_step("e up just beyond the limit -> NonPhysical", nH_ok, T_ok, T_ok,
              e_ok, e_ok * f_out, stop_ok, true, ExitReason::NonPhysical);
  expect_step("e down just inside the limit -> no exit", nH_ok, T_ok, T_ok,
              e_ok, e_ok / f_in, stop_ok, false, ExitReason::Normal);
  expect_step("e down just beyond the limit -> NonPhysical", nH_ok, T_ok,
              T_ok, e_ok, e_ok / f_out, stop_ok, true,
              ExitReason::NonPhysical);
  expect("T_K == 0 -> NonPhysical", nH_ok, 0.0, e_ok, stop_ok, true,
         ExitReason::NonPhysical);
  expect("T_K < 0 -> NonPhysical", nH_ok, -1.0, e_ok, stop_ok, true,
         ExitReason::NonPhysical);
  // The recorded field cases, T_K only (e smooth).
  expect_step("3.584e4 K -> 9.466e10 K at nH = 2.68e22", 2.681e22, 3.584e4,
              9.466e10, e_ok, e_ok * 1.001, stop_ok, true,
              ExitReason::NonPhysical);
  expect_step("5.087e4 K -> 563 K (drop)", 5.014e22, 5.087e4, 563.0, e_ok,
              e_ok * 1.001, stop_ok, true, ExitReason::NonPhysical);
  expect_step("563 K -> 9.667e14 K", 5.014e22, 563.0, 9.667e14, e_ok,
              e_ok * 1.001, stop_ok, true, ExitReason::NonPhysical);
  // A smooth healthy step (2e-3 in ln e, the default dt bound) stays quiet.
  expect_step("healthy step (+2e-3 in ln T and ln e) -> no exit", nH_ok,
              T_ok, T_ok * std::exp(2.0e-3), e_ok, e_ok * std::exp(2.0e-3),
              stop_ok, false, ExitReason::Normal);

  // ── (6) ordering with the jump test ──────────────────────────────────────
  std::printf("\n(6) jump in the same step as a ceiling crossing\n");
  expect_step("jump + nH_stop crossed -> NonPhysical (not Normal)",
              stop_ok * 1.001, 3.584e4, 9.466e10, e_ok, e_ok, stop_ok, true,
              ExitReason::NonPhysical);
  expect_step("jump below 1e5 K + nH_stop crossed -> NonPhysical",
              stop_ok * 1.001, 5.087e4, 563.0, e_ok, e_ok, stop_ok, true,
              ExitReason::NonPhysical);
  expect_step("e jump + nH_stop crossed -> NonPhysical", stop_ok * 1.001,
              T_ok, T_ok, e_ok, e_ok * f_out, stop_ok, true,
              ExitReason::NonPhysical);
  expect_step("jump over 1e5 K -> NonPhysical", nH_ok, 3.584e4, 9.466e10, e_ok,
              e_ok, stop_ok, true, ExitReason::NonPhysical);
  expect_step("smooth crossing of 1e5 K -> no exit", nH_ok, 0.999e5, 1.001e5,
              e_ok, e_ok * 1.002, stop_ok, false, ExitReason::Normal);
  expect_step("smooth step + nH_stop crossed -> Normal", stop_ok * 1.001,
              T_ok, T_ok * 1.001, e_ok, e_ok * 1.001, stop_ok, true,
              ExitReason::Normal);
  expect_step("e <= 0 + jump -> NegEnergy (screen first)", stop_ok * 1.001,
              T_ok, 9.466e10, e_ok, -1.0, stop_ok, true,
              ExitReason::NegEnergy);
  expect_step("+Inf T_K after a finite step -> NonFinite", stop_ok * 1.001,
              T_ok, pinf, e_ok, e_ok, stop_ok, true, ExitReason::NonFinite);

  // (7) step_dlog10 on degenerate input
  std::printf("\n  step_dlog10\n");
  expect_dlog10("x_prev = NaN", qnan, 1.0, true, 0.0);
  expect_dlog10("x = NaN", 1.0, qnan, true, 0.0);
  expect_dlog10("x = +Inf", 1.0, pinf, true, 0.0);
  expect_dlog10("x_prev = +Inf", pinf, 1.0, true, 0.0);
  expect_dlog10("x = -Inf", 1.0, ninf, true, 0.0);
  expect_dlog10("x negative", 1.0, -1.0, true, 0.0);
  expect_dlog10("x_prev negative", -1.0, 1.0, true, 0.0);
  expect_dlog10("x = 0", 1.0, 0.0, true, 0.0);
  expect_dlog10("x_prev = 0", 0.0, 1.0, true, 0.0);
  // x / x_prev overflows to +Inf although both are finite: log10 is +Inf, so
  // the jump is reported as infinite (> limit), not as NaN.
  {
    const double big = 1.0e300, tiny = 1.0e-300;
    const double got = collapse_driver::step_dlog10(tiny, big);
    const bool ok = std::isinf(got) || (std::isfinite(got) && got > kMaxStepDlog10);
    if (!ok) ++g_failures;
    std::printf("  %s %-46s -> %.6e dex\n", ok ? "ok  " : "FAIL",
                "ratio overflows (1e-300 -> 1e300)", got);
  }
  expect_dlog10("up by 1 dex", 2.0, 20.0, false, 1.0);
  expect_dlog10("down by 2 dex", 300.0, 3.0, false, 2.0);
  expect_dlog10("unchanged", 5.0, 5.0, false, 0.0);

  // (8) the exit codes written to stdout and the HDF5 attributes
  std::printf("\n  to_exit_code\n");
  const struct { ExitReason r; int code; } codes[] = {
      {ExitReason::Normal, 0},       {ExitReason::MaxIter, 1},
      {ExitReason::NegEnergy, 3},    {ExitReason::NonFinite, 4},
      {ExitReason::SolverFailed, 5}, {ExitReason::NonPhysical, 6}};
  for (const auto& c : codes) {
    const int got = collapse_driver::to_exit_code(c.r);
    const bool ok = got == c.code;
    if (!ok) ++g_failures;
    std::printf("  %s %-46s -> %d (want %d)\n", ok ? "ok  " : "FAIL",
                reason_name(c.r), got, c.code);
  }

  std::printf("\n%s: %d failure(s)\n", g_failures == 0 ? "PASS" : "FAIL",
              g_failures);
  return g_failures == 0 ? 0 : 1;
}
