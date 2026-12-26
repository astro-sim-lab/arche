// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// ff_gamma_estimator.cc — test of the γ_eff estimator and f(γ) of the
// PRIM_FF_GAMMA / METAL_FF_GAMMA collapse mode (src/apps/common/
// collapse_dynamics.h).
//
// WHAT THIS LOCKS
//   f(γ) of Higuchi, Machida & Susa 2018 (eqs. 5-7) and Omukai et al. 2005
//   (eq. 9) takes the effective γ ≡ dlnP/dlnρ along the trajectory.  The
//   collapse apps estimate it causally from the (ln ρ, ln P) history with a
//   Theil–Sen slope over a 0.1 dex window, and limit f to [0, 0.95]
//   (Omukai+2005 p. 629), held at 0.95 for γ ≥ 4/3.  f = 0 (free fall) until
//   γ_eff first falls below 1.  γ_eff ≥ 4/3 inside that free-fall phase is
//   reported as INFO; after it, as a WARNING at onset and in the end summary.
//
// SUB-CHECKS
//   (1) exact polytropes P ∝ ρ^γ return γ to rounding (|Δγ| ≤ 1e-12) for
//       γ = 0.5 … 5/3, on uniform and non-uniform ln ρ steps;
//   (2) the estimate is std::nullopt until ln ρ has advanced one window, and
//       available from at most one spacing plus one step later;
//   (3) spikes: a one-point jump of 0.5 in ln P (oldest, middle, newest point;
//       also two adjacent points) leaves the estimate at γ to 1e-12, while a
//       backward difference over the same window moves by ≥ 2 (the detection
//       power of the check);
//   (4) a γ = 1.0 → 1.2 broken power law: γ_eff = 1.0 before the break and
//       1.2 once the window has passed it, and stays within [1.0, 1.2];
//   (5) non-finite states are ignored and counted;
//   (5b) large density steps (0.05 and 0.1 dex per step): the window holds
//       fewer than 5 points, so no estimate is formed before a valid window,
//       a one-point spike cannot produce one, and after a valid window the
//       previous value is held (never withdrawn); ff_gamma_dt_cap limits dt
//       to 0.011513 t_eff;
//   (6) f(γ): branch values, the cap 0.95 below 4/3, the hold f = 0.95 for
//       every γ ≥ 4/3 (where the raw fit falls, e.g. 0.744 at 5/3), f ∈
//       [0, 0.95] over γ ∈ [0, 3];
//   (7) t_eff_collapse: ff_gamma = false returns f_ret * t_ff bit for bit for
//       any f; ff_gamma = true gives t_ff / sqrt(1 − f) and ≤ 4.47 t_ff;
//   (8) FfGammaCollapse on a synthetic γ = 1.6 → 0.7 → 1.2 → 1.5 → 1.1 → 1.5
//       trajectory: f = 0 until the first γ_eff < 1 (even while γ_eff = 1.6),
//       the switch step and its nH, f afterwards equal to the published fit
//       with the hold (written out here, not taken from the header); the
//       γ = 1.6 stretch gives one INFO line and no WARNING; the two later
//       stretches give one onset WARNING with nH and T, and the end summary
//       adds one WARNING listing both and one INFO line; the counters;
//       a run that never falls below 1 stays in free fall; a run that never
//       reaches 4/3 prints neither INFO nor WARNING lines.
//
// Header-only and data-free.  Run directly: ./ff_gamma_estimator

#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <optional>
#include <string>
#include <vector>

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

constexpr double kLn10 = 2.302585092994045684;

// (1) + (2): drive a polytrope from ln ρ = x0 with steps dx(i).
template <typename StepFn>
void run_polytrope(double gamma, StepFn dx, const char* label) {
  GammaEffEstimator est;
  const double window = kGammaEffWindowDex * kLn10;
  const double spacing = window / kGammaEffSamplesPerWindow;
  const double x0 = -50.0;  // ln ρ of ρ ≈ 2e-22 g cm^-3
  const double c = 3.7;     // arbitrary ln P offset
  double x = x0;
  double max_err = 0.0;
  bool early_ready = false;
  double first_ready_x = std::numeric_limits<double>::quiet_NaN();
  double max_step = 0.0;
  for (int i = 0; i < 20000; ++i) {
    est.record(x, gamma * x + c);
    const std::optional<double> g = est.estimate();
    if (g) {
      if (std::isnan(first_ready_x)) first_ready_x = x;
      max_err = std::max(max_err, std::abs(*g - gamma));
    } else if (!std::isnan(first_ready_x)) {
      early_ready = true;  // dropped back to nullopt after filling
    }
    if (x - x0 < window && g) early_ready = true;
    const double h = dx(i);
    max_step = std::max(max_step, h);
    x += h;
  }
  char buf[160];
  std::snprintf(buf, sizeof(buf), "%s gamma=%.4f: |gamma_eff - gamma| <= 1e-12",
                label, gamma);
  check(max_err <= 1.0e-12, buf, max_err, 0.0);
  std::snprintf(buf, sizeof(buf), "%s gamma=%.4f: nullopt before one window",
                label, gamma);
  check(!early_ready, buf);
  std::snprintf(buf, sizeof(buf),
                "%s gamma=%.4f: ready within window + spacing + step", label,
                gamma);
  check(!std::isnan(first_ready_x) &&
            first_ready_x - x0 <= window + spacing + max_step + 1e-12,
        buf, first_ready_x - x0, window + spacing + max_step);
}

void test_polytropes() {
  const double gammas[] = {0.5, 0.7, 0.83, 0.9, 1.0, 1.1, 1.2, 4.0 / 3.0, 1.4,
                           5.0 / 3.0};
  for (double g : gammas) {
    run_polytrope(g, [](int) { return 1.0e-3; }, "uniform");
    // non-uniform: steps cycle over 1e-5 … 3e-3 (dt limited by t_cool)
    run_polytrope(
        g,
        [](int i) {
          static const double h[] = {1e-5, 3e-3, 2e-4, 7e-4, 1e-3, 5e-5};
          return h[i % 6];
        },
        "non-uniform");
  }
}

// (3) spikes.  Every record is stored (step = 1.0001 spacing), so the spiked
// point is in the window for sure.
void test_spikes() {
  const double gamma = 1.1;
  const double window = kGammaEffWindowDex * kLn10;
  const double h = 1.0001 * window / kGammaEffSamplesPerWindow;
  const double delta = 0.5;  // jump in ln P (P × 1.65)
  struct Case {
    const char* name;
    int spike_from_end;  // 0 = newest point when the estimate is read
    int width;           // number of consecutive spiked points
  };
  const Case cases[] = {{"newest point", 0, 1},
                        {"middle point", 10, 1},
                        {"oldest point", 20, 1},
                        {"two adjacent points", 5, 2}};
  for (const Case& cs : cases) {
    GammaEffEstimator est;
    const int n = 200;
    const int spike0 = n - 1 - cs.spike_from_end - (cs.width - 1);
    std::vector<double> xs, ps;
    for (int i = 0; i < n; ++i) {
      const double x = -40.0 + h * i;
      double lp = gamma * x;
      if (i >= spike0 && i < spike0 + cs.width) lp += delta;
      xs.push_back(x);
      ps.push_back(lp);
      est.record(x, lp);
    }
    const std::optional<double> g = est.estimate();
    char buf[160];
    std::snprintf(buf, sizeof(buf), "spike in %s rejected", cs.name);
    check(g.has_value() && std::abs(*g - gamma) <= 1.0e-12, buf,
          g ? *g : -1.0, gamma);
    // Detection power: a backward difference over the same span takes the
    // newest-point spike at full weight, delta / window = 2.17.
    if (cs.spike_from_end == 0) {
      const int j = n - 1 - kGammaEffSamplesPerWindow;
      const double secant = (ps[n - 1] - ps[j]) / (xs[n - 1] - xs[j]);
      check(std::abs(secant - gamma) >= 2.0,
            "negative control: backward difference moved by >= 2", secant,
            gamma);
    }
  }
}

// (4) broken power law γ = 1.0 → 1.2 at ln ρ = xb.
void test_break() {
  GammaEffEstimator est;
  const double window = kGammaEffWindowDex * kLn10;
  const double spacing = window / kGammaEffSamplesPerWindow;
  const double xb = -30.0;
  const double h = 1.0e-3;
  bool ok_before = true, ok_after = true, ok_bounded = true;
  double worst = 0.0;
  for (double x = xb - 3.0 * window; x < xb + 3.0 * window; x += h) {
    const double lp = (x < xb) ? 1.0 * x : 1.0 * xb + 1.2 * (x - xb);
    est.record(x, lp);
    const std::optional<double> g = est.estimate();
    if (!g) continue;
    if (x < xb && std::abs(*g - 1.0) > 1e-12) ok_before = false;
    if (x > xb + window + spacing + h && std::abs(*g - 1.2) > 1e-12) {
      ok_after = false;
      worst = *g;
    }
    if (*g < 1.0 - 1e-12 || *g > 1.2 + 1e-12) ok_bounded = false;
  }
  check(ok_before, "broken power law: 1.0 before the break");
  check(ok_after, "broken power law: 1.2 once the window passed the break",
        worst, 1.2);
  check(ok_bounded, "broken power law: estimate within [1.0, 1.2]");
}

// (5) non-finite input
void test_nonfinite() {
  GammaEffEstimator est;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  for (int i = 0; i < 1000; ++i) {
    const double x = -45.0 + 1.0e-3 * i;
    est.record(x, 1.3 * x);
    if (i % 97 == 0) {
      est.record(x + 5e-4, nan);
      est.record(nan, 1.0);
      est.record(x + 5e-4, inf);
    }
  }
  const std::optional<double> g = est.estimate();
  check(g.has_value() && std::abs(*g - 1.3) <= 1e-12,
        "non-finite records ignored", g ? *g : -1.0, 1.3);
  check(est.n_nonfinite() == 3 * 11, "non-finite records counted",
        est.n_nonfinite(), 33);
}

// (5b) large density steps
void test_large_steps() {
  for (double step_dex : {0.05, 0.1}) {
    const double h = step_dex * kLn10;
    GammaEffEstimator est;
    bool never = true;
    for (int i = 0; i < 40; ++i) {
      const double x = -40.0 + h * i;
      double lp = 1.1 * x;
      if (i == 20) lp += 0.5;  // one outlying point
      est.record(x, lp);
      if (est.estimate()) never = false;
    }
    char buf[128];
    std::snprintf(buf, sizeof(buf),
                  "%.2f dex steps: no estimate from < 5 points (spike incl.)",
                  step_dex);
    check(never, buf);
  }
  // Valid window first (1e-3 steps, gamma = 1.1), then 0.05 dex steps with
  // gamma = 2.0 and a spike.  The first large steps still leave >= 5 points
  // in the window (a valid, mixed estimate); once fewer than 5 remain, the
  // last valid value is held and never withdrawn.
  GammaEffEstimator est;
  double x = -40.0, lp = 0.0;
  for (int i = 0; i < 1000; ++i) {
    x = -40.0 + 1.0e-3 * i;
    lp = 1.1 * x;
    est.record(x, lp);
  }
  const std::optional<double> before = est.estimate();
  bool never_withdrawn = true, held = true;
  std::optional<double> frozen;
  for (int i = 0; i < 40; ++i) {
    x += 0.05 * kLn10;
    lp += 2.0 * 0.05 * kLn10 + (i == 10 ? 0.5 : 0.0);
    est.record(x, lp);
    if (!est.estimate()) never_withdrawn = false;
    if (est.n_samples() < kGammaEffMinSamples) {
      if (!frozen) frozen = est.estimate();
      if (est.estimate() != frozen) held = false;
    }
  }
  check(before.has_value() && std::abs(*before - 1.1) <= 1e-12,
        "valid window before the large steps");
  check(never_withdrawn && frozen.has_value() && held && est.n_held() > 0,
        "large steps: estimate never withdrawn, held once < 5 points");
  // dt cap: 0.1 ln10 / 20 of t_eff
  const double t_eff = 2.0e13;
  const double cap = 0.1 * kLn10 / 20.0 * t_eff;
  check(std::abs(ff_gamma_dt_cap(1.0e13, t_eff) - cap) <= 1e-15 * cap,
        "dt cap = 0.011513 t_eff", ff_gamma_dt_cap(1.0e13, t_eff), cap);
  check(ff_gamma_dt_cap(1.0e-3 * t_eff, t_eff) == 1.0e-3 * t_eff,
        "dt cap inactive at dt = 1e-3 t_eff");
}

// (6) f(γ)
void test_f() {
  check(kFGammaMax == 0.95, "cap value 0.95 (Omukai+2005 p. 629)", kFGammaMax,
        0.95);
  check(fgamma_limited(0.5) == 0.0, "f(0.5) = 0 (gamma < 0.83)");
  const double f09 = 0.6 + 2.5 * (-0.1) - 6.0 * 0.01;  // 0.29
  check(std::abs(fgamma_limited(0.9) - f09) <= 1e-15, "f(0.9) = 0.29",
        fgamma_limited(0.9), f09);
  const double d = 1.2 - 4.0 / 3.0;
  const double f12 = 1.0 + 0.2 * d - 2.9 * d * d;  // 0.92178
  check(std::abs(fgamma_limited(1.2) - f12) <= 1e-15, "f(1.2) = 0.9218",
        fgamma_limited(1.2), f12);
  check(fgamma_limited(1.30) == kFGammaMax, "f(1.30) capped (raw 0.99)");
  check(std::abs(fgamma_collapse(4.0 / 3.0) - 1.0) <= 1e-15,
        "raw f(4/3) = 1");
  check(fgamma_limited(4.0 / 3.0) == kFGammaMax, "f(4/3) = 0.95");
  check(fgamma_collapse(5.0 / 3.0) < 0.75 &&
            fgamma_limited(5.0 / 3.0) == kFGammaMax,
        "f(5/3) held at 0.95 (raw fit 0.744)", fgamma_limited(5.0 / 3.0),
        kFGammaMax);
  check(fgamma_collapse(2.0) < 0.0 && fgamma_limited(2.0) == kFGammaMax,
        "f(2.0) held at 0.95 (raw fit < 0)", fgamma_limited(2.0), kFGammaMax);
  bool in_range = true, held = true;
  for (int i = 0; i <= 3000; ++i) {
    const double g = 1.0e-3 * i;
    const double f = fgamma_limited(g);
    if (!(f >= 0.0 && f <= kFGammaMax)) in_range = false;
    if (g >= 4.0 / 3.0 && f != kFGammaMax) held = false;
  }
  check(in_range, "f in [0, 0.95] for gamma in [0, 3]");
  check(held, "f = 0.95 for every gamma in [4/3, 3]");
}

// (7) t_eff_collapse
void test_t_eff() {
  const double t_ff = 3.1e13;  // [s]
  const double f_ret = 1.7;
  bool bitwise = true;
  for (double f : {0.0, 0.3, 0.95, 1.0, -1.0}) {
    if (t_eff_collapse(t_ff, f_ret, f, false) != f_ret * t_ff) bitwise = false;
  }
  check(bitwise, "ff_gamma = false: t_eff = f_ret * t_ff bit for bit");
  const double te = t_eff_collapse(t_ff, f_ret, 0.29, true);
  check(std::abs(te - t_ff / std::sqrt(0.71)) <= 1e-15 * te,
        "ff_gamma = true: t_ff / sqrt(1 - f)", te, t_ff / std::sqrt(0.71));
  const double te_cap = t_eff_collapse(t_ff, f_ret, kFGammaMax, true);
  check(te_cap <= 4.48 * t_ff && te_cap >= 4.47 * t_ff,
        "capped t_eff = 4.47 t_ff", te_cap / t_ff, 4.472);
  check(t_eff_collapse(t_ff, f_ret, 0.0, true) == t_ff,
        "f = 0: t_eff = t_ff (free fall)");
}

// (8) FfGammaCollapse
// Published fit (Omukai+2005 eq. 9) with the cap and the hold, written out
// independently of the header.
double expected_f(double g) {
  if (g >= 4.0 / 3.0) return 0.95;
  double f;
  if (g < 0.83)
    f = 0.0;
  else if (g < 1.0)
    f = 0.6 + 2.5 * (g - 1.0) - 6.0 * (g - 1.0) * (g - 1.0);
  else
    f = 1.0 + 0.2 * (g - 4.0 / 3.0) - 2.9 * (g - 4.0 / 3.0) * (g - 4.0 / 3.0);
  return f > 0.95 ? 0.95 : f;
}

int count_prefix(std::FILE* f, const char* prefix) {
  std::rewind(f);
  char line[1024];
  int n = 0;
  while (std::fgets(line, sizeof(line), f))
    if (std::strncmp(line, prefix, std::strlen(prefix)) == 0) ++n;
  return n;
}

void test_controller() {
  // Segments of a broken power law in (ln rho, ln P), 1e-3 per step.
  struct Seg {
    double gamma;
    double length_dex;
  };
  const Seg segs[] = {{1.6, 0.5}, {0.7, 0.5}, {1.2, 0.5},
                      {1.5, 0.3}, {1.1, 0.5}, {1.5, 0.3}};
  FfGammaCollapse ffg;
  std::FILE* info = std::tmpfile();
  std::FILE* warn = std::tmpfile();
  double x = -40.0, lp = 0.0;
  bool ff_before_switch = true, f_after_switch = true, switch_ok = false;
  double nH_at_switch = std::numeric_limits<double>::quiet_NaN();
  bool was_fragmented = false;
  std::optional<double> prev_g;
  long n_above_after = 0, n_above_ff = 0, n_capped_manual = 0;
  int warn_lines_during_ff = -1;
  for (const Seg& sg : segs) {
    const int n = static_cast<int>(sg.length_dex * kLn10 / 1.0e-3);
    for (int i = 0; i < n; ++i) {
      const double nH = std::exp(x);
      const double f = ffg.step(nH, 100.0, info, warn);
      const std::optional<double>& g = ffg.gamma_eff();
      if (!was_fragmented && ffg.fragmented()) {
        // the first step with gamma_eff < 1: below 1 now, not before
        switch_ok = g && *g < 1.0 && !(prev_g && *prev_g < 1.0);
        nH_at_switch = nH;
        warn_lines_during_ff = count_prefix(warn, "WARNING");
        std::fseek(warn, 0, SEEK_END);
      }
      if (!ffg.fragmented() && f != 0.0) ff_before_switch = false;
      if (ffg.fragmented() && !(g && f == expected_f(*g)))
        f_after_switch = false;
      if (g && *g >= 4.0 / 3.0) (ffg.fragmented() ? n_above_after : n_above_ff)++;
      if (ffg.fragmented() && f == 0.95) ++n_capped_manual;
      was_fragmented = ffg.fragmented();
      prev_g = g;
      ffg.record(x, lp);
      x += 1.0e-3;
      lp += sg.gamma * 1.0e-3;
    }
  }
  std::fseek(info, 0, SEEK_END);
  std::fseek(warn, 0, SEEK_END);
  check(ff_before_switch, "f = 0 until gamma_eff first falls below 1");
  check(switch_ok, "switch on the first step with gamma_eff < 1");
  check(ffg.free_fall_end_nH() == nH_at_switch, "free_fall_end_nH recorded",
        ffg.free_fall_end_nH(), nH_at_switch);
  check(f_after_switch, "f after the switch = published fit with the hold");
  check(warn_lines_during_ff == 0,
        "no WARNING for gamma_eff >= 4/3 inside the free-fall phase");
  check(count_prefix(info, "INFO") == 1, "one onset INFO line (free-fall phase)",
        count_prefix(info, "INFO"), 1);
  check(count_prefix(warn, "WARNING") == 1,
        "one onset WARNING for two later stretches",
        count_prefix(warn, "WARNING"), 1);
  {
    std::rewind(warn);
    char line[1024] = {0};
    std::fgets(line, sizeof(line), warn);
    const std::string w(line);
    check(w.find("nH = ") != std::string::npos &&
              w.find("T = 1.0000e+02 K") != std::string::npos,
          "onset WARNING carries nH and T");
    std::fseek(warn, 0, SEEK_END);
  }
  check(ffg.ranges_above_4_3_free_fall().size() == 1 &&
            ffg.ranges_above_4_3().size() == 2,
        "stretches: 1 inside the free-fall phase, 2 after it");
  long sum_after = 0;
  for (const auto& r : ffg.ranges_above_4_3()) sum_after += r.n_steps;
  check(sum_after == ffg.n_above_4_3() && ffg.n_above_4_3() == n_above_after,
        "n_above_4_3 (after the phase)", ffg.n_above_4_3(), n_above_after);
  check(ffg.n_above_4_3_free_fall() == n_above_ff && n_above_ff > 0,
        "n_above_4_3_free_fall", ffg.n_above_4_3_free_fall(), n_above_ff);
  check(ffg.n_capped() == n_capped_manual && n_capped_manual > 0, "n_capped",
        ffg.n_capped(), n_capped_manual);
  check(ffg.n_unfilled() > 0 && ffg.n_unfilled() < ffg.n_free_fall(),
        "unfilled steps are a subset of the free-fall phase");
  ffg.summary(info, warn);
  check(count_prefix(warn, "WARNING") == 2, "end summary adds one WARNING",
        count_prefix(warn, "WARNING"), 2);
  check(count_prefix(info, "INFO") == 2 && count_prefix(info, "ff_gamma: ") == 1,
        "end summary adds one INFO line and the summary line");
  std::fclose(info);
  std::fclose(warn);

  // never below 1: free fall throughout, no switch
  {
    FfGammaCollapse c;
    double xx = -40.0;
    bool all_zero = true;
    for (int i = 0; i < 2000; ++i) {
      if (c.step(std::exp(xx), 50.0, nullptr, nullptr) != 0.0) all_zero = false;
      c.record(xx, 1.2 * xx);
      xx += 1.0e-3;
    }
    check(all_zero && !c.fragmented() && std::isnan(c.free_fall_end_nH()) &&
              c.n_capped() == 0 && c.n_free_fall() == c.n_steps(),
          "gamma_eff never < 1: free fall throughout");
  }
  // never >= 4/3: neither INFO nor WARNING lines
  {
    FfGammaCollapse c;
    std::FILE* i2 = std::tmpfile();
    std::FILE* w2 = std::tmpfile();
    double xx = -40.0;
    for (int i = 0; i < 2000; ++i) {
      c.step(std::exp(xx), 50.0, i2, w2);
      c.record(xx, 0.9 * xx);
      xx += 1.0e-3;
    }
    c.summary(i2, w2);
    check(count_prefix(w2, "WARNING") == 0 && count_prefix(i2, "INFO") == 0 &&
              FfGammaCollapse::ranges_text(c.ranges_above_4_3(), 20) == "none",
          "gamma_eff < 4/3 throughout: no INFO or WARNING");
    std::fclose(i2);
    std::fclose(w2);
  }
}

}  // namespace

int main() {
  test_polytropes();
  test_spikes();
  test_break();
  test_nonfinite();
  test_large_steps();
  test_f();
  test_t_eff();
  test_controller();
  std::printf("ff_gamma_estimator: %d passed, %d failed\n", g_pass, g_fail);
  return g_fail == 0 ? 0 : 1;
}
