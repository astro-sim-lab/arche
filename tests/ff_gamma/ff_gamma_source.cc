// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// ff_gamma_source.cc — test of PRIM_FF_GAMMA_SOURCE /
// METAL_FF_GAMMA_SOURCE (src/apps/common/collapse_dynamics.h).
//
// WHAT THIS LOCKS
//   The ff_gamma mode takes γ from one of two sources.  adiabatic (the
//   default) passes the adiabatic index γ_ad of the EOS to the raw fit of
//   Higuchi, Machida & Susa 2018 eqs. (5)-(7), with no limit on f, as earlier
//   versions did.  effective uses γ_eff = dlnP/dlnρ (checked by
//   ff_gamma_estimator).
//
// SUB-CHECKS
//   (1) adiabatic t_eff: the apps compute t_eff_collapse(t_ff, f_ret,
//       fgamma_collapse(γ_ad), true).  The expected value is the formula of
//       earlier versions, written out here (not taken from the header):
//       f = 0 (γ < 0.83), 0.6 + 2.5(γ−1) − 6.0(γ−1)² (γ < 1),
//       1.0 + 0.2(γ−4/3) − 2.9(γ−4/3)² (γ ≥ 1);
//       t_eff = t_ff / sqrt(max(1 − f, 1e-10)).  Over γ ∈ [0, 3] in steps of
//       1e-3 plus the branch points, three t_ff values: relative difference
//       ≤ 1e-12 (the bitwise count is printed; the same expression in the same
//       translation unit gives 0 differing bits under -ffp-contract=off).
//       Spot values: f is NOT limited — t_eff = 1e5 t_ff at γ = 4/3 and
//       1.368 (f ≥ 1, floor), t_eff = t_ff / sqrt(1 − 0.7444…) at γ = 5/3,
//       t_eff < t_ff at γ = 2.5 (f < 0), and f_ret has no effect;
//   (2) parse_ff_gamma_source: adiabatic / effective in any letter case;
//       other strings (empty, padded, other names) are refused and leave the
//       output unchanged;
//   (3) resolve_ff_gamma_source: unset or empty = adiabatic; an unknown name
//       and effective without the flag are refused with one ERROR line that
//       names the variable; adiabatic without the flag is accepted.
//
// Header-only and data-free.  Run directly: ./ff_gamma_source

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>

#include "collapse_dynamics.h"

namespace {

int g_fail = 0;
int g_pass = 0;

void check(bool ok, const char* what, double got = 0.0, double want = 0.0) {
  if (ok) {
    ++g_pass;
  } else {
    ++g_fail;
    std::printf("FAIL: %s (got %.17g, want %.17g)\n", what, got, want);
  }
}

// The collapse time of earlier versions in the ff_gamma mode, written out
// independently of collapse_dynamics.h.
double t_eff_old(double t_ff, double gamma) {
  double f;
  if (gamma < 0.83) {
    f = 0.0;
  } else if (gamma < 1.0) {
    const double x = gamma - 1.0;
    f = 0.6 + 2.5 * x - 6.0 * x * x;
  } else {
    const double x = gamma - 4.0 / 3.0;
    f = 1.0 + 0.2 * x - 2.9 * x * x;
  }
  const double one_minus_f = 1.0 - f;
  return t_ff / std::sqrt(one_minus_f > 1.0e-10 ? one_minus_f : 1.0e-10);
}

// t_eff as the apps compute it with the adiabatic source.
double t_eff_app(double t_ff, double f_ret, double gamma_ad) {
  return t_eff_collapse(t_ff, f_ret, fgamma_collapse(gamma_ad), true);
}

void test_adiabatic_t_eff() {
  const double t_ffs[] = {1.0e10, 3.7e13, 2.1e17};  // [s]
  int n = 0, n_bitwise = 0;
  double worst = 0.0;
  auto one = [&](double t_ff, double g) {
    const double got = t_eff_app(t_ff, 1.0, g);
    const double want = t_eff_old(t_ff, g);
    const double rel = std::fabs(got / want - 1.0);
    if (rel > worst) worst = rel;
    ++n;
    if (std::memcmp(&got, &want, sizeof(double)) == 0) ++n_bitwise;
    if (rel > 1.0e-12) check(false, "adiabatic t_eff = formula of earlier versions", got, want);
  };
  for (const double t_ff : t_ffs) {
    for (int i = 0; i <= 3000; ++i) one(t_ff, 1.0e-3 * i);
    for (const double g : {0.83, std::nextafter(0.83, 0.0), 1.0,
                           std::nextafter(1.0, 0.0), 4.0 / 3.0, 1.368, 1.4,
                           1.40229, 1.5, 5.0 / 3.0, 1.956, 2.5})
      one(t_ff, g);
  }
  check(worst <= 1.0e-12, "adiabatic t_eff: max relative difference <= 1e-12", worst, 1.0e-12);
  std::printf("adiabatic t_eff: %d values, %d bitwise equal, max rel diff %.3e\n",
              n, n_bitwise, worst);

  // Spot values, independent of both functions above.
  const double t_ff = 1.0e12;
  // The floor: t_ff / sqrt(1e-10) = 1e5 t_ff to rounding.
  const double t_floor = t_ff / std::sqrt(1.0e-10);
  check(std::fabs(t_floor / (1.0e5 * t_ff) - 1.0) <= 1.0e-15, "floor = 1e5 t_ff", t_floor,
        1.0e5 * t_ff);
  check(t_eff_app(t_ff, 1.0, 4.0 / 3.0) == t_floor,
        "gamma_ad = 4/3: f = 1, t_eff at the 1e5 t_ff floor",
        t_eff_app(t_ff, 1.0, 4.0 / 3.0), t_floor);
  check(t_eff_app(t_ff, 1.0, 1.368) == t_floor,
        "gamma_ad = 1.368: f = 1.0034 > 1 (not limited), floor",
        t_eff_app(t_ff, 1.0, 1.368), t_floor);
  {
    const double x = 5.0 / 3.0 - 4.0 / 3.0;  // f(5/3) = 0.744444...
    const double want = t_ff / std::sqrt(1.0 - (1.0 + 0.2 * x - 2.9 * x * x));
    const double got = t_eff_app(t_ff, 1.0, 5.0 / 3.0);
    check(std::fabs(got / want - 1.0) <= 1.0e-14 && got > 1.97 * t_ff && got < 1.98 * t_ff,
          "gamma_ad = 5/3: f = 0.744 (fit, not held at 0.95), t_eff = 1.978 t_ff", got, want);
  }
  check(t_eff_app(t_ff, 1.0, 2.5) < t_ff,
        "gamma_ad = 2.5: f < 0 (not limited), t_eff < t_ff",
        t_eff_app(t_ff, 1.0, 2.5), t_ff);
  check(t_eff_app(t_ff, 1.0, 0.5) == t_ff, "gamma_ad < 0.83: f = 0, t_eff = t_ff",
        t_eff_app(t_ff, 1.0, 0.5), t_ff);
  check(t_eff_app(t_ff, 3.0, 1.2) == t_eff_app(t_ff, 1.0, 1.2),
        "f_ret has no effect in the ff_gamma mode");
}

void test_parse() {
  struct Case {
    const char* text;
    bool ok;
    FfGammaSource want;
  };
  const Case cases[] = {
      {"adiabatic", true, FfGammaSource::Adiabatic},
      {"ADIABATIC", true, FfGammaSource::Adiabatic},
      {"Adiabatic", true, FfGammaSource::Adiabatic},
      {"effective", true, FfGammaSource::Effective},
      {"EFFECTIVE", true, FfGammaSource::Effective},
      {"eFfEcTiVe", true, FfGammaSource::Effective},
      {"", false, FfGammaSource::Adiabatic},
      {" effective", false, FfGammaSource::Adiabatic},
      {"effective ", false, FfGammaSource::Adiabatic},
      {"gamma_eff", false, FfGammaSource::Adiabatic},
      {"eff", false, FfGammaSource::Adiabatic},
      {"adiabatic2", false, FfGammaSource::Adiabatic},
      {"1", false, FfGammaSource::Adiabatic},
  };
  for (const Case& c : cases) {
    // Start from the other value so that "unchanged" is visible.
    const FfGammaSource start = c.ok && c.want == FfGammaSource::Effective
                                    ? FfGammaSource::Adiabatic
                                    : FfGammaSource::Effective;
    FfGammaSource out = start;
    const bool ok = parse_ff_gamma_source(c.text, out);
    const std::string what = std::string("parse '") + c.text + "'";
    check(ok == c.ok, (what + ": accepted iff a known name").c_str());
    check(out == (c.ok ? c.want : start), (what + ": value / unchanged on refusal").c_str());
  }
  check(std::strcmp(ff_gamma_source_name(FfGammaSource::Adiabatic), "adiabatic") == 0 &&
            std::strcmp(ff_gamma_source_name(FfGammaSource::Effective), "effective") == 0,
        "names: adiabatic, effective");
}

// Number of lines in `f` containing `needle`.
int count_lines(std::FILE* f, const char* needle) {
  std::rewind(f);
  char buf[512];
  int n = 0;
  while (std::fgets(buf, sizeof(buf), f))
    if (std::strstr(buf, needle)) ++n;
  return n;
}

void test_resolve() {
  struct Case {
    const char* value;  // nullptr = unset
    bool ff_gamma;
    bool ok;
    FfGammaSource want;
    const char* label;
  };
  const Case cases[] = {
      {nullptr, false, true, FfGammaSource::Adiabatic, "unset, flag off"},
      {nullptr, true, true, FfGammaSource::Adiabatic, "unset, flag on: default adiabatic"},
      {"", true, true, FfGammaSource::Adiabatic, "empty, flag on: default adiabatic"},
      {"adiabatic", true, true, FfGammaSource::Adiabatic, "adiabatic, flag on"},
      {"Adiabatic", false, true, FfGammaSource::Adiabatic, "adiabatic, flag off: accepted (default)"},
      {"effective", true, true, FfGammaSource::Effective, "effective, flag on"},
      {"EFFECTIVE", true, true, FfGammaSource::Effective, "EFFECTIVE, flag on"},
      {"effective", false, false, FfGammaSource::Effective, "effective, flag off: refused"},
      {"Effective", false, false, FfGammaSource::Effective, "Effective, flag off: refused"},
      {"gamma_eff", true, false, FfGammaSource::Adiabatic, "unknown name, flag on: refused"},
      {"bogus", false, false, FfGammaSource::Adiabatic, "unknown name, flag off: refused"},
  };
  for (const Case& c : cases) {
    std::FILE* err = std::tmpfile();
    FfGammaSource out = FfGammaSource::Effective;
    const bool ok = resolve_ff_gamma_source("PRIM_FF_GAMMA_SOURCE", c.value, c.ff_gamma,
                                            "PRIM_FF_GAMMA", out, err);
    const std::string l = c.label;
    check(ok == c.ok, (l + ": return value").c_str());
    if (c.ok) check(out == c.want, (l + ": value").c_str());
    const int n_err = count_lines(err, "ERROR: PRIM_FF_GAMMA_SOURCE=");
    check(n_err == (c.ok ? 0 : 1), (l + ": one ERROR line iff refused").c_str(), n_err, c.ok ? 0 : 1);
    if (!c.ok && c.want == FfGammaSource::Effective)
      check(count_lines(err, "needs PRIM_FF_GAMMA=1") == 1, (l + ": names the flag").c_str());
    std::fclose(err);
  }
  // A null error stream is allowed.
  FfGammaSource out = FfGammaSource::Adiabatic;
  check(!resolve_ff_gamma_source("METAL_FF_GAMMA_SOURCE", "x", true, "METAL_FF_GAMMA", out,
                                 nullptr),
        "err = nullptr: still refused");
}

}  // namespace

int main() {
  test_adiabatic_t_eff();
  test_parse();
  test_resolve();
  std::printf("ff_gamma_source: %d passed, %d failed\n", g_pass, g_fail);
  return g_fail == 0 ? 0 : 1;
}
