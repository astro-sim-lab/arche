// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// collapse_dynamics.h — shared helpers for one-zone collapse dynamics
//
// Provides the gamma-dependent free-fall correction factor from:
//   Higuchi, Machida & Susa (2018) MNRAS 475, 3331 — equations (5)-(7)
//   (original formulation: Omukai et al. 2005, ApJ 626, 627, eqs. (6)-(9))
// and the estimator of the effective gamma that this factor takes.
//
// Two sources of γ are selectable (FfGammaSource, *_FF_GAMMA_SOURCE):
//   adiabatic (default) — f = fgamma_collapse(γ_ad), γ_ad the adiabatic
//                         index of the EOS at the step's start state, with no
//                         limit on f (the behaviour of earlier versions);
//   effective           — f from γ_eff = dlnP/dlnρ (GammaEffEstimator,
//                         FfGammaCollapse), limited to [0, 0.95].

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <deque>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

// ─────────────────────────────────────────────────────────────────────────────
// FfGammaSource — which γ the ff_gamma mode passes to f(γ)
//
//   Adiabatic  γ_ad of the EOS (the state's `gamma`), raw fit, t_eff =
//              t_ff / sqrt(max(1 − f, 1e-10)).  Nothing else of the ff_gamma
//              machinery below is used: no estimator, no limit on f, no
//              free-fall phase, no dt limit, no INFO/WARNING lines and no
//              ff_gamma_* records other than ff_gamma_source.  The output
//              equals that of earlier versions bit for bit.
//   Effective  γ_eff = dlnP/dlnρ through FfGammaCollapse (below).
// ─────────────────────────────────────────────────────────────────────────────
enum class FfGammaSource { Adiabatic, Effective };

inline constexpr const char* ff_gamma_source_name(FfGammaSource s) {
  switch (s) {
    case FfGammaSource::Adiabatic:
      return "adiabatic";
    case FfGammaSource::Effective:
      return "effective";
  }
  return "invalid";
}

// Parse a run-time name (case-insensitive).  Returns false, leaving `out`
// unchanged, for anything else.
inline bool parse_ff_gamma_source(std::string_view s, FfGammaSource& out) {
  std::string v(s);
  for (char& c : v)
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  for (const FfGammaSource f :
       {FfGammaSource::Adiabatic, FfGammaSource::Effective}) {
    if (v == ff_gamma_source_name(f)) {
      out = f;
      return true;
    }
  }
  return false;
}

// resolve_ff_gamma_source — the source from the value `value` of environment
// variable `var` (nullptr or empty = adiabatic, the default).  `ff_gamma` is
// the state of the flag `flag_var`.  Returns false after an error line on
// `err` (may be nullptr) for an unknown name, or for effective without the
// flag (the setting would otherwise be ignored silently); the caller then
// stops before the first step.  adiabatic without the flag is accepted: it is
// the default.
inline bool resolve_ff_gamma_source(const char* var, const char* value,
                                    bool ff_gamma, const char* flag_var,
                                    FfGammaSource& out, std::FILE* err) {
  out = FfGammaSource::Adiabatic;
  if (!value || value[0] == '\0') return true;
  if (!parse_ff_gamma_source(value, out)) {
    if (err)
      std::fprintf(err, "ERROR: %s='%s' is not one of adiabatic, effective\n",
                   var, value);
    return false;
  }
  if (out != FfGammaSource::Adiabatic && !ff_gamma) {
    if (err)
      std::fprintf(err,
                   "ERROR: %s='%s' needs %s=1 (without it the collapse does "
                   "not use f(gamma))\n",
                   var, value, flag_var);
    return false;
  }
  return true;
}

// ─────────────────────────────────────────────────────────────────────────────
// fgamma_collapse — pressure-gradient correction factor f(γ), unlimited
//
// γ (≡ dlnP/dlnρ) is the EFFECTIVE ratio of specific heats along the collapse
// trajectory (Higuchi+2018 p. 3333, text after eq. 7), not the adiabatic index
// γ_ad of the EOS (their eq. 9 uses a separate symbol for that).  Omukai+2005
// p. 629 eq. (9) is the same fit, for the polytropic index of the self-similar
// solution.
// f represents the ratio of pressure gradient force to gravity at the cloud
// centre (Omukai et al. 2005).  The fit error is < 0.05 (Omukai+2005 p. 629).
//
// The raw fit is returned: it reaches f = 1 at γ = 4/3 (max 1.0034 at
// γ = 1.368) and turns NEGATIVE above γ ≈ 1.96.  The effective source drives
// the collapse with fgamma_limited() below; the adiabatic source passes γ_ad
// here directly, as earlier versions did.
// ─────────────────────────────────────────────────────────────────────────────
inline double fgamma_collapse(double gamma) {
  if (gamma < 0.83)
    return 0.0;
  else if (gamma < 1.0)
    return 0.6 + 2.5 * (gamma - 1.0) - 6.0 * (gamma - 1.0) * (gamma - 1.0);
  else
    return 1.0 + 0.2 * (gamma - 4.0 / 3.0) -
           2.9 * (gamma - 4.0 / 3.0) * (gamma - 4.0 / 3.0);
}

// Upper limit on f.  Omukai et al. 2005, ApJ 626, 627, p. 629 (text after
// eq. 9): at γ = 4/3 f reaches unity and t_col diverges, which marks the
// breakdown of the self-similar assumption (a hydrostatic core forms); "we set
// an arbitrary upper limit of f = 0.95", and the thermal evolution is not
// affected significantly unless the limit is very close to unity (≳ 0.99).
// With the cap, t_eff ≤ t_ff / sqrt(0.05) = 4.47 t_ff.
inline constexpr double kFGammaMax = 0.95;

// ─────────────────────────────────────────────────────────────────────────────
// fgamma_limited — f(γ) as used for the collapse, in [0, kFGammaMax]
//
//   γ < 4/3:  min(fgamma_collapse(γ), kFGammaMax).  The fit is ≥ 0 there
//             (0 below γ = 0.83) and exceeds the cap for γ > 1.232.
//   γ ≥ 4/3:  kFGammaMax.  Self-similar collapse solutions exist only for
//             γ < 4/3; at γ = 4/3 a hydrostatic core forms (Omukai+2005
//             p. 629), so f is held at the cap instead of following the fit,
//             which falls again above γ = 1.368 (0.744 at γ = 5/3, negative
//             above γ = 1.956).
// ─────────────────────────────────────────────────────────────────────────────
inline constexpr double kGammaCore = 4.0 / 3.0;

inline double fgamma_limited(double gamma) {
  if (gamma >= kGammaCore) return kFGammaMax;
  return std::min(fgamma_collapse(gamma), kFGammaMax);
}

// ─────────────────────────────────────────────────────────────────────────────
// GammaEffEstimator — causal, robust estimate of γ_eff = dlnP/dlnρ
//
// Input: the history of (ln ρ, ln P), P = the gas pressure p of the collapse
// loop (p = ρ k T / (μ m_p); the free gas particles only).  Only states that
// the loop has already produced are recorded, so the estimate used in a step
// depends on past steps only.
//
// Method:
//   1. Decimation.  A state is stored only when ln ρ has grown by at least
//      spacing = window / samples_per_window since the last stored state.  The
//      store therefore holds about samples_per_window + 1 points however small
//      the time step is (the time step is limited by t_cool as well as t_eff).
//   2. Window.  Stored points older than the window are dropped, keeping the
//      newest one at or beyond the window edge, so the points span
//      [window, window + spacing + one step) in ln ρ.
//   3. Slope.  γ_eff = the Theil–Sen slope: the median of the pairwise slopes
//      (ln P_j − ln P_i) / (ln ρ_j − ln ρ_i) over all stored pairs.  For an exact
//      polytrope P ∝ ρ^γ every pairwise slope equals γ, so the estimate is γ to
//      rounding.  The median ignores a minority of outliers (breakdown point
//      29 %), so a one-step spike in P — even in the newest point, where a
//      backward finite difference takes it at full weight — leaves the estimate
//      unchanged.
//
// Window choice (default 0.1 dex in ρ, 20 samples):
//   * At the default dt_factor = 1e-3 one step advances ln ρ by at most 1e-3
//     (dρ/ρ = dt / t_eff, dt ≤ dt_factor t_eff), so a 0.1 dex (0.230 in ln ρ)
//     window spans ≥ 230 steps and the 21 stored points are ≥ 11 steps apart.
//   * Measured on the primordial run and metal-grain runs with Z = 1e-6 …
//     1e-3 Z_sun (zeta0 = 0, full networks): the
//     estimate differs from a non-causal ±0.05 dex central difference by
//     0.003–0.006 (median) and ≤ 0.05 (95th percentile).  The largest
//     differences sit on genuine fronts, e.g. the H2 formation-heating front
//     at Z = 1e-4 Z_sun, where T rises from 129 K to 227 K between nH =
//     4.7e7 and 6.0e7 cm^-3 (0.11 dex): there γ_eff reaches 3.9 and a
//     10-step difference reaches 12.
//   * The estimate refers to the window's middle, i.e. it lags the current
//     density by about window / 2 = 0.05 dex.
//
// Before the window has filled, estimate() returns std::nullopt; the caller
// is in its free-fall phase then (FfGammaCollapse).
// ─────────────────────────────────────────────────────────────────────────────
inline constexpr double kGammaEffWindowDex = 0.1;
inline constexpr int kGammaEffSamplesPerWindow = 20;
// Fewest stored points the window must hold for a new estimate.  With 5
// points (10 pairs) one outlying point spoils 4 pairs, fewer than half, so
// the median still ignores it; with 3 points it would spoil 2 of 3.
inline constexpr std::size_t kGammaEffMinSamples = 5;
// Largest ln ρ step per time step in the ff_gamma mode: one decimation
// spacing, 0.1 ln 10 / 20 = 0.011513.  dρ/ρ = dt / t_eff, so the collapse apps
// cap dt at this fraction of t_eff (ff_gamma_dt_cap) at the start of each
// step, after that step's t_eff is known.  Every step then advances ln ρ by
// at most one spacing, and the window holds at least 11 kept points (about
// samples_per_window + 1 at the default step size).  Inactive at the default
// dt_factor = 1e-3 (dt ≤ 1e-3 t_eff of the previous step, and t_eff changes
// by at most 4.47 times in one step).
inline constexpr double kGammaEffMaxDlnRhoPerStep =
    kGammaEffWindowDex * 2.302585092994045684 / kGammaEffSamplesPerWindow;

inline double ff_gamma_dt_cap(double dt, double t_eff) {
  return std::min(dt, kGammaEffMaxDlnRhoPerStep * t_eff);
}

class GammaEffEstimator {
 public:
  explicit GammaEffEstimator(
      double window_dex = kGammaEffWindowDex,
      int samples_per_window = kGammaEffSamplesPerWindow)
      : window_(window_dex * std::log(10.0)),
        spacing_(window_ / static_cast<double>(samples_per_window)) {}

  // Record a state already produced by the loop.  Non-finite states (counted)
  // and states closer than `spacing` in ln ρ to the last stored one are
  // skipped (ln ρ never decreases in the collapse: dρ = dt ρ / t_eff > 0).
  void record(double ln_rho, double ln_p) {
    if (!std::isfinite(ln_rho) || !std::isfinite(ln_p)) {
      ++n_nonfinite_;
      return;
    }
    if (!samples_.empty() && ln_rho - samples_.back().ln_rho < spacing_)
      return;
    samples_.push_back(Sample{ln_rho, ln_p});
    while (samples_.size() >= 2 &&
           samples_[1].ln_rho <= samples_.back().ln_rho - window_)
      samples_.pop_front();
    update_estimate();
  }

  // γ_eff, or std::nullopt until the first valid window.  A window is valid
  // when it spans `window` in ln ρ and holds ≥ kGammaEffMinSamples points.
  // Once a valid window has occurred the value is never withdrawn: an invalid
  // window (density steps too large, or a rounding-level shortfall of the
  // span) keeps the previous estimate.
  std::optional<double> estimate() const { return estimate_; }

  double window_ln_rho() const { return window_; }
  std::size_t n_samples() const { return samples_.size(); }
  long n_nonfinite() const { return n_nonfinite_; }
  long n_held() const { return n_held_; }  // invalid windows after the first

 private:
  struct Sample {
    double ln_rho;
    double ln_p;
  };

  void update_estimate() {
    if (samples_.size() < kGammaEffMinSamples ||
        samples_.back().ln_rho - samples_.front().ln_rho < window_) {
      if (estimate_) ++n_held_;  // keep the previous value
      return;
    }
    slopes_.clear();
    for (std::size_t i = 0; i < samples_.size(); ++i)
      for (std::size_t j = i + 1; j < samples_.size(); ++j)
        slopes_.push_back((samples_[j].ln_p - samples_[i].ln_p) /
                          (samples_[j].ln_rho - samples_[i].ln_rho));
    const std::size_t n = slopes_.size();
    const std::size_t mid = n / 2;
    std::nth_element(slopes_.begin(), slopes_.begin() + mid, slopes_.end());
    double med = slopes_[mid];
    if (n % 2 == 0) {
      // Even count: mean of the two middle values; the lower one is the
      // largest element of the (unordered) lower half.
      const double lower = *std::max_element(slopes_.begin(), slopes_.begin() + mid);
      med = 0.5 * (lower + med);
    }
    estimate_ = med;
  }

  double window_;   // window width in ln ρ
  double spacing_;  // minimum ln ρ distance between stored points
  std::deque<Sample> samples_;
  std::vector<double> slopes_;  // scratch, reused between updates
  std::optional<double> estimate_;
  long n_nonfinite_ = 0;
  long n_held_ = 0;
};

// ─────────────────────────────────────────────────────────────────────────────
// FfGammaCollapse — f for each step of the ff_gamma mode, with its run record
//
// Per step, before t_eff is computed:
//   1. γ_eff = the estimator's value from past steps (std::nullopt until the
//      window has filled).
//   2. Free-fall phase.  f = 0 from the start until γ_eff first falls below 1;
//      from that step on f = fgamma_limited(γ_eff), and the switch is never
//      undone.  Omukai+2005 p. 629: "Early in the evolution, before the clouds
//      experience the first fragmentation, the dynamics has not yet converged
//      to the runaway collapse.  In this regime, we assumed free-fall collapse,
//      i.e., f = 0."  APPROXIMATION: the paper gives no operational rule.
//      Here the phase ends when γ_eff first falls below 1, i.e. at the start
//      of the first temperature-decreasing phase.  Omukai+2005 pp. 627-628
//      place fragmentation itself at the END of such a phase, when γ rises
//      back above 1; during the phase in between, f(γ < 1) ≤ 0.6 (0 below
//      γ = 0.83).  A run whose γ_eff never falls below 1 stays in free fall
//      throughout.
//   3. γ_eff ≥ 4/3 is beyond the self-similar range.  Every such step is
//      counted and the contiguous stretches are kept as nH ranges, separately
//      for the two phases (a stretch cannot span the switch, which needs
//      γ_eff < 1):
//        - inside the free-fall phase (f = 0 regardless; in practice the
//          adiabatic start of the collapse): an "INFO:" line on `info` at the
//          first such step, and an INFO summary at the end;
//        - after it (f held at kFGammaMax): a "WARNING:" line on `warn` at the
//          first such step with γ_eff, nH and T, and a WARNING summary at the
//          end listing the stretches.
//      The same counts and ranges go to the HDF5 attributes.
//
// After the thermodynamic update the caller records (ln ρ, ln p) (record()).
//
// Counters (steps):
//   n_steps                steps with ff_gamma on
//   n_unfilled             steps before the first valid γ_eff window (a
//                          subset of n_free_fall)
//   n_free_fall            steps with f = 0 because γ_eff had not yet fallen
//                          below 1
//   n_capped               steps with f = kFGammaMax (after the free-fall
//                          phase)
//   n_above_4_3            steps with γ_eff ≥ 4/3 after the free-fall phase
//   n_above_4_3_free_fall  steps with γ_eff ≥ 4/3 inside the free-fall phase
// ─────────────────────────────────────────────────────────────────────────────
class FfGammaCollapse {
 public:
  struct Range {           // one contiguous stretch with γ_eff ≥ 4/3
    double nH_begin;       // [cm^-3], first step of the stretch
    double nH_end;         // [cm^-3], last step of the stretch
    long n_steps;
  };

  // f for this step.  nH [cm^-3] and T_K [K] are the step's start state, used
  // in the onset lines and the ranges.  `info` receives the free-fall-phase
  // INFO line, `warn` the WARNING line (either may be nullptr).
  double step(double nH, double T_K, std::FILE* info, std::FILE* warn) {
    gamma_eff_ = estimator_.estimate();
    ++n_steps_;
    if (!gamma_eff_) ++n_unfilled_;
    if (!fragmented_ && gamma_eff_ && *gamma_eff_ < 1.0) {
      fragmented_ = true;
      free_fall_end_nH_ = nH;
    }
    double f = 0.0;
    if (fragmented_) {
      // gamma_eff_ has a value here: the switch needs one, and the estimator
      // never withdraws a value once it has one.  value_or guards anyway.
      f = fgamma_limited(gamma_eff_.value_or(kGammaCore));
      if (f == kFGammaMax) ++n_capped_;
    } else {
      ++n_free_fall_;
    }
    const bool above = gamma_eff_ && *gamma_eff_ >= kGammaCore;
    if (above) {
      std::vector<Range>& rs = fragmented_ ? ranges_ : ranges_free_fall_;
      if (!prev_above_) rs.push_back(Range{nH, nH, 0});
      rs.back().nH_end = nH;
      ++rs.back().n_steps;
      if (fragmented_) {
        ++n_above_;
        if (!warned_ && warn) {
          std::fflush(stdout);  // keep a merged stdout/stderr log in order
          std::fprintf(warn,
                       "WARNING: ff_gamma: gamma_eff = %.3f >= 4/3 at nH = "
                       "%.4e cm^-3, T = %.4e K: beyond the self-similar "
                       "range, f held at %.2f (later occurrences are "
                       "summarised at the end of the run)\n",
                       *gamma_eff_, nH, T_K, kFGammaMax);
        }
        warned_ = true;
      } else {
        ++n_above_free_fall_;
        if (!informed_ && info) {
          std::fprintf(info,
                       "INFO: ff_gamma: gamma_eff = %.3f >= 4/3 at nH = "
                       "%.4e cm^-3, T = %.4e K, inside the free-fall phase "
                       "(f = 0 until gamma_eff first falls below 1)\n",
                       *gamma_eff_, nH, T_K);
        }
        informed_ = true;
      }
    }
    prev_above_ = above;
    return f;
  }

  void record(double ln_rho, double ln_p) { estimator_.record(ln_rho, ln_p); }

  // End-of-run summary on `info` (always one line, plus an INFO line for the
  // free-fall-phase stretches if any) and a WARNING on `warn` when γ_eff ≥ 4/3
  // occurred after the free-fall phase.  Lists at most max_ranges stretches.
  void summary(std::FILE* info, std::FILE* warn,
               std::size_t max_ranges = 20) const {
    if (info) {
      std::fprintf(info,
                   "ff_gamma: %ld steps; %ld in the free-fall phase (f = 0; "
                   "%ld before the first gamma_eff window; phase ended at "
                   "nH = %.4e cm^-3); %ld at the cap f = %.2f; gamma_eff >= "
                   "4/3 in %ld steps after the free-fall phase and %ld "
                   "inside it\n",
                   n_steps_, n_free_fall_, n_unfilled_, free_fall_end_nH(),
                   n_capped_, kFGammaMax, n_above_, n_above_free_fall_);
      if (n_above_free_fall_ > 0)
        std::fprintf(info,
                     "INFO: ff_gamma: gamma_eff >= 4/3 inside the free-fall "
                     "phase in %ld steps, nH [cm^-3]: %s\n",
                     n_above_free_fall_,
                     ranges_text(ranges_free_fall_, max_ranges).c_str());
    }
    if (warn && n_above_ > 0) {
      std::fflush(stdout);
      std::fprintf(warn,
                   "WARNING: ff_gamma: gamma_eff >= 4/3 after the free-fall "
                   "phase in %ld steps, %zu stretch(es), f held at %.2f, nH "
                   "[cm^-3]: %s\n",
                   n_above_, ranges_.size(), kFGammaMax,
                   ranges_text(ranges_, max_ranges).c_str());
    }
  }

  // "lo-hi (n steps); ..." for the first max_ranges stretches, or "none".
  static std::string ranges_text(const std::vector<Range>& rs,
                                 std::size_t max_ranges) {
    std::string s;
    char buf[96];
    for (std::size_t k = 0; k < rs.size() && k < max_ranges; ++k) {
      std::snprintf(buf, sizeof(buf), "%s%.3e-%.3e (%ld steps)",
                    k ? "; " : "", rs[k].nH_begin, rs[k].nH_end,
                    rs[k].n_steps);
      s += buf;
    }
    if (rs.size() > max_ranges) {
      std::snprintf(buf, sizeof(buf), "; ... %zu more", rs.size() - max_ranges);
      s += buf;
    }
    return s.empty() ? std::string("none") : s;
  }

  const std::optional<double>& gamma_eff() const { return gamma_eff_; }
  bool fragmented() const { return fragmented_; }
  // nH at which the free-fall phase ended; NaN if it never ended.
  double free_fall_end_nH() const { return free_fall_end_nH_; }
  long n_steps() const { return n_steps_; }
  long n_unfilled() const { return n_unfilled_; }
  long n_free_fall() const { return n_free_fall_; }
  long n_capped() const { return n_capped_; }
  long n_above_4_3() const { return n_above_; }
  long n_above_4_3_free_fall() const { return n_above_free_fall_; }
  long n_nonfinite() const { return estimator_.n_nonfinite(); }
  const std::vector<Range>& ranges_above_4_3() const { return ranges_; }
  const std::vector<Range>& ranges_above_4_3_free_fall() const {
    return ranges_free_fall_;
  }

 private:
  GammaEffEstimator estimator_;
  std::optional<double> gamma_eff_;
  bool fragmented_ = false;
  bool prev_above_ = false;
  double free_fall_end_nH_ = std::numeric_limits<double>::quiet_NaN();
  long n_steps_ = 0;
  long n_unfilled_ = 0;
  long n_free_fall_ = 0;
  long n_capped_ = 0;
  long n_above_ = 0;
  long n_above_free_fall_ = 0;
  bool warned_ = false;    // onset WARNING printed
  bool informed_ = false;  // onset INFO printed
  std::vector<Range> ranges_;
  std::vector<Range> ranges_free_fall_;
};

// ─────────────────────────────────────────────────────────────────────────────
// t_eff_collapse — effective collapse timescale [s]
//
// Two modes selected by ff_gamma:
//
//   ff_gamma = false  (modes A and B — fret):
//     t_eff = f_ret * t_ff
//
//   ff_gamma = true   (mode C — gamma):
//     t_eff = t_ff / sqrt(max(1 - f, 1e-10))     (Higuchi+2018 Eq.5-7)
//     where f is supplied by the caller:
//       effective source: FfGammaCollapse::step() ∈ [0, kFGammaMax], so
//                         1 − f ≥ 0.05 and the floor is a guard only;
//       adiabatic source: fgamma_collapse(γ_ad), unlimited; f ≥ 1 for
//                         4/3 ≤ γ_ad ≤ 1.40, where the floor holds t_eff at
//                         1e5 t_ff, and f < 0 (t_eff < t_ff) above γ ≈ 1.96.
//     f_ret is unused in this mode.
//
// In both cases: drho/dt = rho / t_eff
// ─────────────────────────────────────────────────────────────────────────────
inline double t_eff_collapse(double t_ff, double f_ret, double f_gamma,
                             bool ff_gamma) {
  if (ff_gamma) {
    const double denom = std::sqrt(std::max(1.0 - f_gamma, 1.0e-10));
    return t_ff / denom;
  }
  return f_ret * t_ff;
}
