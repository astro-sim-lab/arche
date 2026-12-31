// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// bdf.h — the BDF continuation of a chemistry interval, the option
// ChemParams::integrator = Integrator::BackwardEulerBDF2 (backward Euler is the
// default).
//
// A call starts with backward Euler (chem_integrate_adaptive, solve/chemistry.h). When
// backward Euler has made kHandoverAttempts attempts, at least one of them accepted,
// without finishing the interval, the rest of the interval is variable-step BDF of
// order 1-2 (integrate_rest), from backward Euler's latest accepted step: a call that
// backward Euler finishes in a few attempts stays with it.
//
// A BDF step of width h solves, for x = (y, tau = T/T_start),
//   y - c - g h (r(y, T) + release) = 0,   e(y, T) - e_c + g h Lambda(y, T) = 0
// with the radiative term at the end state, by a chord iteration (solve_step). BDF2
// with w = h / h_prev: c = [(1+w)^2 y_n - w^2 y_n-1] / (1+2w), g = (1+w) / (1+2w), and
// e_c alike; BDF1: c = y_n, g = 1. Local error (Milne): the difference of the solution
// and the predictor (the polynomial through the last q + 1 points, extrapolated) times
// g h / (g h + t_n+1 - t_n-q), weighted with rtol and rtol_T times kTolFactor. First
// order: a step whose second-order base has an abundance below -atol, a step that ends
// across T_rad (solved again first order), and the step after a failed solve or a refused
// projection. Each accepted step is projected onto the invariants (project_step,
// solve/interval.h). Back to backward Euler: the Saha regime, two refused solves or
// projections in a row.
//
// Before its first accepted step, backward Euler shortens an attempt that its local
// error refused for the kBeShrinkRun-th time in a row by kBeShrink more than its own
// rule (be_reject_shrink): it needs only one accepted step before the hand-over, and
// its step-doubling estimate can grow as the step shrinks (the pair resolves part of a
// transient that a long step steps over), so its own rule 0.9 / sqrt(err), which
// assumes the estimate falls as h^2, can take ten attempts to get there.
//
// Opt-in: ChemParams::integrator. The driver uses the module through takes_over,
// integrate_rest and be_reject_shrink alone; without this header it is backward Euler
// throughout.
// ---------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "core/state.h"
#include "solve/chem_cell.h"
#include "solve/conservation.h"
#include "solve/grain_evaporation.h"
#include "solve/integrator.h"
#include "solve/interval.h"

namespace arche {
namespace bdf {

// kHandoverAttempts: the backward-Euler attempts after which the call is handed over.
// kTolFactor: the BDF steps control their local error with rtol and rtol_T times it --
// the step-doubling pair keeps the more accurate of its two solutions and the BDF
// estimate does not, so the same rtol would leave BDF less accurate than backward
// Euler. A step grows by at most kGrowMax (variable-step BDF2 is zero-stable for ratios
// below 1 + sqrt(2)), by kSafety err^(-1/(q+1)) otherwise, and not at all where that
// factor is between 1 and kHold: the width, and with it the factorised Newton matrix,
// then stays. A step reuses the matrix of the previous one when its width g h is within
// kLuReuse (relative) of the width the matrix was built for. kKappa: the convergence
// threshold of the chord iteration. kMaxChord limits each chord.
constexpr int kHandoverAttempts = 3;
constexpr double kTolFactor = 0.1;
constexpr double kGrowMax = 2.0;
constexpr double kSafety = 0.9;
constexpr double kHold = 1.2;
constexpr double kLuReuse = 0.5;
constexpr double kKappa = 0.3;
constexpr int kMaxChord = 3;
constexpr int kBeShrinkRun = 2;
constexpr double kBeShrink = 0.1;

// The base of a BDF step (c, e_c): the step solves y - base.y - h (r(y) + release) = 0
// and the energy equation with base.e in place of the start state's energy.
template <class Model>
struct StageBase {
  std::array<double, Model::N_sp> y{};
  double e = 0.0;
};

// A BDF solve: the step's result and the work done by the chord and its retry.
template <class Model>
struct NewtonResult : integ::StepResult<Model> {
  bool lu_built = false;
  int lu_refreshes = 0;  // attempted factorisations after the initial chord
  int evaluations = 0;   // residual evaluations outside matrix assembly
};

// One BDF step: y - base.y - h (r(y) + release) = 0 and e(y, T) - base.e + h Lambda(y,
// T) = 0, with h the step's width times the method's coefficient, the radiative term at
// the end state, by a chord iteration from (y_guess, T_guess): the matrix factorised in
// `lu` (built here at the guess where lu_valid is false), corrections with the
// positivity clamp of integ::coupled_step, and the convergence test of Hindmarsh's
// LSODE -- the weighted RMS of the correction (before the clamp, as in
// solve/integrator.h) times min(1, 1.5 rate) at most kappa, rate the observed
// contraction (0.7 before the first). If a correction is not finite or, from the
// second correction on, that rate predicts missing the tolerance within kMaxChord
// corrections, refactor at the current iterate and retry once: at most kMaxChord
// corrections, each accepted when the next full correction shrinks by (1 - alpha / 4)
// (the first, with the matrix of its own iterate, backtracking alpha by halves; a
// later one at alpha = 1 alone), converged when a full correction is at most kappa.
// A correction within the tolerance that crosses a kink of the surface coverage does not
// converge the solve (integ::crosses_kink): the matrix is built again at its end.
// T0: the step's start temperature (the scale of the unknown T / T0); es0: the escape
// state there.
// The returned rates, radiative and escape states are
// those of the last evaluation, one correction before the end state (the caller does
// not need them more accurately than the iteration's tolerance).
template <class Model>
NewtonResult<Model> solve_step(
    double nH, double T0, const std::array<double, Model::N_sp>& y_guess,
    double T_guess, double h, const StageBase<Model>& base, const ChemParams& p,
    const ChemShielding& shield, const integ::EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl,
    const integ::Tolerance& tol, double kappa,
    const GrainRelease<Model>* release, integ::DenseLU<Model::N_sp + 1>& lu,
    bool& lu_valid) {
  constexpr int N = Model::N_sp;
  constexpr int M = N + 1;
  NewtonResult<Model> out;
  integ::Context<Model> c;
  c.nH = nH;
  c.h = h;
  c.T_in = T0;
  c.y0 = base.y;
  c.e0 = base.e;
  c.p = &p;
  c.shield = &shield;
  c.tbl = &tbl;
  c.es0 = es0;
  c.cache = nullptr;
  c.release = release;
  c.lw = shield.J_LW21 > 0.0;
  c.rad_implicit = true;
  if (!(arche::is_finite(c.e0) && c.e0 > 0.0)) {
    out.reason = SolveFailure::nonfinite;
    return out;
  }
  std::array<double, N> x;
  for (int i = 0; i < N; ++i) x[i] = std::max(y_guess[i], 0.0);
  double T = T_guess > 1.0 ? T_guess : T0;
  integ::Eval<Model> ev;
  auto evaluate = [&](const std::array<double, N>& y, double t, integ::Eval<Model>& e) {
    ++out.evaluations;
    integ::evaluate<Model>(c, y, t, &e);
    bool f = arche::is_finite(e.F[N]);
    for (int i = 0; i < N && f; ++i) f = arche::is_finite(e.F[i]);
    return f;
  };
  if (!evaluate(x, T, ev)) {
    out.reason = SolveFailure::nonfinite;
    return out;
  }
  auto factor_at_current = [&]() {
    std::array<double, M * M> A{};
    integ::assemble_newton_matrix<Model>(c, x, T, T0, h, ev, A);
    lu_valid = lu.factor(A);
    lu.side = integ::coverage_side<Model>(c, x, ev.rad_end.T_gr);
    if (lu_valid)
      out.lu_built = true;
    else
      out.reason = SolveFailure::singular_jacobian;
    return lu_valid;
  };
  auto direction = [&](const integ::Eval<Model>& e) {
    std::array<double, M> d{};
    for (int i = 0; i < M; ++i) d[i] = -e.F[i];
    lu.solve(d);
    ++out.newton;
    return d;
  };
  auto correction_norm = [&](const std::array<double, N>& y, double t,
                             const std::array<double, N>& yu, double tu) {
    return tu > 1.0 && arche::is_finite(tu)
               ? integ::weighted_rms<N>(y, t, yu, tu, tol)
               : std::numeric_limits<double>::infinity();
  };
  bool converged = false;
  int crossings = 0;  // of a coverage kink (integ::kMaxKinkCrossings)
  for (int attempt = 0; attempt < 2 && !converged; ++attempt) {
    const bool refreshed = attempt == 1;
    if (refreshed) ++out.lu_refreshes;
    if ((!lu_valid || refreshed) && !factor_at_current()) return out;

    double del_prev = 0.0, rate = 0.7;
    // The next correction a successful backtrack has already solved for (same matrix,
    // same residual): used as the next direction instead of solving it again.
    std::array<double, M> carried{};
    bool have_carried = false;
    for (int m = 0; m < kMaxChord; ++m) {
      const auto d = have_carried ? carried : direction(ev);
      have_carried = false;
      // The update with the positivity clamp (xn) and before it (xu); the correction is
      // measured on xu, as in the backward-Euler Newton (solve/integrator.h).
      std::array<double, N> xn{}, xu{};
      for (int i = 0; i < N; ++i) {
        xu[i] = x[i] + d[i];
        xn[i] = xu[i] < 0.0 ? 0.1 * x[i] : xu[i];
      }
      double Tn = T + d[N] * T0;
      const double del = correction_norm(x, T, xu, Tn);
      if (!refreshed && m > 0)
        rate = std::max(0.2 * rate, del / del_prev);
      const double estimate = refreshed ? del : del * std::min(1.0, 1.5 * rate);
      const bool within = arche::is_finite(del) && estimate <= kappa;
      if (within &&
          integ::crosses_kink<Model>(c, x, xn, ev.rad_end.T_gr, lu.side)) {
        if (++crossings >= integ::kMaxKinkCrossings) {
          out.reason = SolveFailure::line_search;
          return out;
        }
        x = xn;
        T = Tn;
        if (!evaluate(x, T, ev)) {
          out.reason = SolveFailure::nonfinite;
          return out;
        }
        attempt = 0;  // the next attempt refactors at this iterate
        break;
      }
      if (within) {
        x = xn;
        T = Tn;
        converged = true;
        break;
      }

      // Project the current convergence measure to the last remaining correction
      // at the observed rate. Retry from the point where this direction was computed.
      if (!refreshed &&
          (!arche::is_finite(del) ||
           (m > 0 && estimate * std::pow(rate, kMaxChord - 1 - m) > kappa))) {
        break;
      }
      if (m + 1 == kMaxChord) {
        out.reason = SolveFailure::max_iterations;
        return out;
      }

      if (refreshed) {
        // Backtrack until the next full correction with this factorisation has
        // decreased. Trial sizes alone are insufficient for convergence.
        if (!arche::is_finite(del)) {
          out.reason = SolveFailure::line_search;
          return out;
        }
        // Only the first correction after the refresh uses a matrix factorised at its
        // own iterate and backtracks; a later one is tried at full length alone, as the
        // backward-Euler Newton does with a matrix it did not build at the iterate
        // (solve/integrator.h).
        const int backtracks = m == 0 ? integ::kMaxBacktracks : 1;
        double alpha = 1.0;
        bool accepted = false;
        for (int bt = 0; bt < backtracks; ++bt, alpha *= 0.5) {
          if (bt > 0) {
            for (int i = 0; i < N; ++i) {
              const double v = x[i] + alpha * d[i];
              xn[i] = v < 0.0 ? 0.1 * x[i] : v;
            }
            Tn = T + alpha * d[N] * T0;
          }
          if (!(Tn > 1.0) || !arche::is_finite(Tn)) continue;
          integ::Eval<Model> trial;
          if (!evaluate(xn, Tn, trial)) continue;
          const auto next = direction(trial);
          for (int i = 0; i < N; ++i) xu[i] = xn[i] + next[i];
          const double next_del = correction_norm(xn, Tn, xu, Tn + next[N] * T0);
          if (arche::is_finite(next_del) && next_del <= (1.0 - 0.25 * alpha) * del) {
            ev = trial;
            carried = next;
            have_carried = true;
            accepted = true;
            break;
          }
        }
        if (!accepted) {
          out.reason = SolveFailure::line_search;
          return out;
        }
        x = xn;
        T = Tn;
        continue;
      }

      x = xn;
      T = Tn;
      del_prev = del;
      if (!evaluate(x, T, ev)) {
        out.reason = SolveFailure::nonfinite;
        return out;
      }
    }
  }
  for (double v : x)
    if (!arche::is_finite(v) || v < 0.0 || v > 1.0e50) {
      out.reason = SolveFailure::nonfinite;
      return out;
    }
  out.ok = true;
  out.reason = SolveFailure::none;
  out.y = x;
  out.T = T;
  out.var = ev.var;
  out.L_chem = ev.L_chem;
  out.Gamma = ev.Gamma;
  out.rad_mean = ev.rad_end;
  out.rad_end = ev.rad_end;
  out.es_end = ev.es_end;
  out.lu_valid = true;
  return out;
}

// Whether the option applies to this call: it is on and, (ARCHE_XRAY) with a non-zero
// zeta_X, not -- the X-ray split does not fit BDF.
inline bool applies(const ChemParams& p) {
  if (p.integrator != Integrator::BackwardEulerBDF2) return false;
#ifdef ARCHE_XRAY
  if (p.zeta_X > 0.0) return false;
#endif
  return true;
}

// Whether the rest of the call goes to BDF now: the option applies, the call has not
// been handed over yet, and backward Euler has made kHandoverAttempts attempts, at
// least one of them accepted.
inline bool takes_over(const ChemParams& p, const SolveStatus& st) {
  return applies(p) && st.bdf_handovers == 0 && st.accepted_substeps >= 1 &&
         st.attempted_substeps >= kHandoverAttempts;
}

// The factor by which backward Euler shortens its next attempt beyond its own rule
// after an attempt its local error refused (1: none): kBeShrink from the
// kBeShrinkRun-th such refusal in a row before its first accepted step, where the
// option applies.
inline double be_reject_shrink(const ChemParams& p, const SolveStatus& st) {
  if (!applies(p) || st.bdf_handovers != 0 || st.accepted_substeps != 0)
    return 1.0;
  return st.last_failure == SolveFailure::output_rejected &&
                 st.last_failure_run >= kBeShrinkRun
             ? kBeShrink
             : 1.0;
}

// How integrate_rest ended. failure != none: the call fails. Otherwise the interval is
// done, or (returned) its rest goes back to backward Euler with step width h and no
// temperature trend.
struct Handback {
  SolveFailure failure = SolveFailure::none;
  bool returned = false;
  double h = 0.0;
};

// The rest of the interval by BDF, from the cell's state at pr.t and the latest
// accepted backward-Euler step `last`; h_be: backward Euler's proposed width. Advances
// the cell and pr as backward Euler does (accepted steps, rejections, the status' BDF
// counts).
template <class Model>
Handback integrate_rest(const IntervalInputs<Model>& in,
                        IntervalProgress<Model>& pr, ChemCell<Model>& cell,
                        const LastStep<Model::N_sp>& last, double h_be) {
  constexpr int N_sp = Model::N_sp;
  SolveStatus& st = pr.st;
  st.bdf_handovers = 1;
  const integ::Tolerance tolb{in.tol.rtol * kTolFactor, in.tol.atol,
                              in.tol.rtol_T * kTolFactor};
  struct Point {
    std::array<double, N_sp> y;
    double T, e, t;
  };
  std::array<Point, 3> hp;  // history, oldest first
  int nh = 0;
  auto push = [&](const std::array<double, N_sp>& y, double T, double tt) {
    if (nh == 3) {
      hp[0] = hp[1];
      hp[1] = hp[2];
      nh = 2;
    }
    hp[nh++] = Point{y, T, integ::eos_energy<Model>(y, T, in.mH), tt};
  };
  push(last.y0, last.T0, pr.t - last.h);
  push(cell.state.y, cell.state.T_K, pr.t);
  double hb = h_be;
  // The factorised Newton matrix of the latest solve and the width g h it was built for
  // (0: none).
  auto lu = std::make_unique<integ::DenseLU<N_sp + 1>>();
  double lu_gh = 0.0;
  int fail_run = 0;
  bool order1 = false;  // the next step is first order (after a failed solve or projection)
  auto back_to_be = [&](double h_next) {
    st.bdf_returns = 1;
    return Handback{SolveFailure::none, true, h_next};
  };
  while (in.dt - pr.t > in.h_min) {
    if (st.attempted_substeps >= in.params.internal_max_steps)
      return Handback{SolveFailure::interval_budget};
    hb = std::min(hb, in.dt - pr.t);
    if (!(hb > 0.0) || pr.t + hb == pr.t)
      return Handback{SolveFailure::no_progress};
    ++st.attempted_substeps;
    const Point p0 = hp[nh - 1];
    const ChemParams pa = attempt_params<Model>(in, pr.p, p0.T, p0.y);
    {
      double shift = -1.0;
      bool no_state = false;
      if (!pr.no_saha &&
          integ::saha_regime<Model>(in.nH, p0.y, p0.T, pa, in.tbl, cell.var,
                                    &shift, &no_state, in.shield)) {
        --st.attempted_substeps;  // not attempted: the Saha step is backward Euler's
        return back_to_be(hb);
      }
      st.saha_unsolved_attempts += int(pr.no_saha || no_state);
    }
    int q = (nh >= 3 && !order1) ? 2 : 1;
    StageBase<Model> base;
    double g = 1.0;
    auto set_base = [&]() {
      if (q == 2) {
        const Point& pm = hp[nh - 2];
        const double w = hb / (p0.t - pm.t);
        const double den = 1.0 + 2.0 * w;
        const double a = (1.0 + w) * (1.0 + w) / den, b = w * w / den;
        for (int i = 0; i < N_sp; ++i) base.y[i] = a * p0.y[i] - b * pm.y[i];
        base.e = a * p0.e - b * pm.e;
        g = (1.0 + w) / den;
      } else {
        base.y = p0.y;
        base.e = p0.e;
        g = 1.0;
      }
    };
    set_base();
    if (q == 2) {
      // A second-order base can have a negative abundance where a species decays fast
      // (a linear method that keeps every step non-negative is at most first order;
      // Bolley & Crouzeix 1978): take this step first order.
      for (int i = 0; i < N_sp; ++i)
        if (base.y[i] < -in.tol.atol) {
          q = 1;
          set_base();
          break;
        }
    }
    // The predictor at t + hb through the last q + 1 points: the error estimate's
    // reference, and the Newton's starting point.
    const double tn = pr.t + hb;
    std::array<double, N_sp> yp{};
    double Tp = 0.0;
    auto predict = [&]() {
      if (q == 1) {
        const Point& pm = hp[nh - 2];
        const double l = (tn - p0.t) / (p0.t - pm.t);
        for (int i = 0; i < N_sp; ++i)
          yp[i] = p0.y[i] + l * (p0.y[i] - pm.y[i]);
        Tp = p0.T + l * (p0.T - pm.T);
      } else {
        const Point &a0 = hp[nh - 3], &a1 = hp[nh - 2];
        const double l0 =
            (tn - a1.t) * (tn - p0.t) / ((a0.t - a1.t) * (a0.t - p0.t));
        const double l1 =
            (tn - a0.t) * (tn - p0.t) / ((a1.t - a0.t) * (a1.t - p0.t));
        const double l2 =
            (tn - a0.t) * (tn - a1.t) / ((p0.t - a0.t) * (p0.t - a1.t));
        for (int i = 0; i < N_sp; ++i)
          yp[i] = l0 * a0.y[i] + l1 * a1.y[i] + l2 * p0.y[i];
        Tp = l0 * a0.T + l1 * a1.T + l2 * p0.T;
      }
    };
    auto solve = [&]() {
      predict();
      bool lu_ok = lu_gh > 0.0 && std::abs(g * hb / lu_gh - 1.0) <= kLuReuse;
      const bool reused = lu_ok;
      auto solve_from_predictor = [&]() {
        auto r = solve_step<Model>(in.nH, p0.T, yp, Tp, g * hb, base, pa,
                                   in.shield, pr.es, in.tbl, tolb, kKappa,
                                   in.release, *lu, lu_ok);
        st.newton_total += r.newton;
        st.bdf_newton_evaluations += r.evaluations;
        st.newton_iterations = std::max(st.newton_iterations, r.newton);
        return r;
      };
      auto r = solve_from_predictor();
      if (!r.ok && reused) {
        // The inherited matrix can move the iterate away from the predictor's basin.
        // Restart at the predictor with a fresh matrix before reducing the step.
        lu_ok = false;
        r = solve_from_predictor();
      }
      if (r.lu_built) lu_gh = g * hb;
      if (!lu_ok) lu_gh = 0.0;
      return r;
    };
    auto s = solve();
    if (s.ok && q == 2 && integ::crosses_T_rad(p0.T, s.T, pr.p.T_rad)) {
      // Second order can overshoot T_rad; first order with the radiative term at the
      // end state cannot through radiation alone (solve/integrator.h).
      q = 1;
      set_base();
      s = solve();
      ++st.trad_resolves;
      st.trad_resolve_failures += int(!s.ok);
    }
    if (!s.ok) {
      pr.reject(s.reason, hb);
      if (++fail_run >= 2) return back_to_be(hb * integ::kShrinkFail);
      hb *= integ::kShrinkFail;
      order1 = true;
      continue;
    }
    const double span = tn - hp[nh - 1 - q].t;
    const double ratio = g * hb / (g * hb + span);
    std::array<double, N_sp> ye{};
    for (int i = 0; i < N_sp; ++i) ye[i] = s.y[i] - ratio * (s.y[i] - yp[i]);
    const double Te = s.T - ratio * (s.T - Tp);
    const double err = integ::weighted_rms<N_sp>(s.y, s.T, ye, Te, tolb);
    st.update_norm = err;
    const double expo = -1.0 / (q + 1);
    if (!(err <= 1.0)) {
      pr.reject(SolveFailure::output_rejected, hb);
      hb *= arche::is_finite(err)
                ? std::max(integ::kShrinkMin,
                           std::min(0.9, kSafety * std::pow(err, expo)))
                : integ::kShrinkFail;
      continue;
    }
    // Projection: the reactions keep the invariants, so the step's own equation fixes
    // them, A y = A (c + g h (release + grain sinks at y)).
    std::array<double, N_sp> target = base.y, y1;
    if (in.release) {
      apply_grain_release_amount<Model>(*in.release, g * hb, target);
      add_grain_sink_change<Model>(*in.release, s.y, g * hb, target);
    }
    const SolveFailure pf =
        project_step<Model>(in, target, s.y, y1, cell.cons_carry, st);
    if (pf != SolveFailure::none) {
      pr.reject(pf, hb);
      if (++fail_run >= 2) return back_to_be(hb * integ::kShrinkFail);
      hb *= integ::kShrinkFail;
      order1 = true;
      continue;
    }
    // Accepted. The rates: the end state's, scaled so that the step's change of the
    // specific internal energy is exact (a multistep step does not change e by h times
    // its end-state rate); where the end-state net rate is a small difference of its
    // terms, the change goes into the chemistry heat instead.
    fail_run = 0;
    order1 = false;
    ++st.bdf_steps;
    st.bdf_order1_steps += int(q == 1);
    cell.state.y = y1;
    cell.var = s.var;
    cell.state.T_K = s.T;
    ChemFullRates sr;
    integ::add_step_rates<Model>(s, 1.0, sr);
    const double lam_end =
        sr.Lambda_line + sr.Lambda_cnt + sr.Lambda_chem - sr.Gamma_CR;
    const double mag = std::abs(sr.Lambda_line) + std::abs(sr.Lambda_cnt) +
                       std::abs(sr.Lambda_chem) + std::abs(sr.Gamma_CR);
    const double lam_eff =
        -(integ::eos_energy<Model>(y1, s.T, in.mH) - p0.e) / hb;
    if (std::abs(lam_end) > 1.0e-3 * mag && lam_eff / lam_end > 0.0) {
      const double k = lam_eff / lam_end;
      for (auto field : thermal_components) sr.*field *= k;
    } else {
      sr.Lambda_chem += lam_eff - lam_end;
    }
    pr.accept(hb, sr, s.rad_end, s.es_end);
    push(y1, s.T, pr.t);
    double fac = std::min(
        kGrowMax, std::max(integ::kShrinkMin,
                           kSafety * std::pow(std::max(err, 1.0e-10), expo)));
    // A small growth is not taken: the width, and with it the matrix, stays.
    if (fac >= 1.0 && fac < kHold) fac = 1.0;
    hb *= fac;
    hb = std::min(hb, in.params.internal_max_step);
  }
  return Handback{SolveFailure::none, false, hb};
}

}  // namespace bdf
}  // namespace arche
