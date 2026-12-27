// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// backward_euler_one_step_checked_gate — CTest gate for ChemSolver::backward_euler_one_step_checked
// (solve/chemistry.h, chem_integrate_adaptive) on the 23-species primordial network.
// Abundances are per H nucleus.  Reads data/primordial.h5.
//   (a) at a state where y(H2), y(e), y(HD) and T change little (the z = 20 free-fall
//       state n_H = 1.0e3 cm^-3, T = 228 K, dt = 1e-3 t_ff) the result is the one step's bit
//       for bit and SolveStatus::check_fallbacks = 0;
//   (b) at a hot state where H2 is destroyed (n_H = 1e10 cm^-3, T = 2600 K, dt = 1e6 s;
//       y(H2) falls by 0.13 dex under the one step, 0.16 dex under backward_euler_adaptive) the result is
//       backward_euler_adaptive's bit for bit and check_fallbacks = 1, also with check_dlog_T
//       loosened to 10 dex;
//   (e), (f) the same where only y(e), or only y(HD), changes by more than check_dlog_y;
//   (g) the floor: a species below 1e-14 per H nucleus at both ends is not watched, one
//       that crosses it is (counted from the floor);
//   (w) a warm input cell (step hint, var, cons_carry from a previous call);
//   (c) the thresholds act; (d) thresholds that are not finite and positive, a check_T_min
//       that is not finite and >= 0, and Integrator::BackwardEulerBDF2, are refused
//       (std::invalid_argument);
//   (p) the cold T bound check_dlog_T_cold (below check_T_min; check_dlog_T above) and the
//       y(HD) bound check_dlog_y_HD (check_dlog_y for y(H2), y(e));
//   (n) an end T that is not finite and positive counts whatever check_T_min;
//   (m) check_T_min: the T criterion applies where max(T at the start, T at the end of
//       the call) >= check_T_min [K], and only it: below check_T_min a T change of
//       1e-9 dex gives no fallback, at T_in = check_T_min (cooling state) or above it
//       does; where T rises over the call (n_H = 1e10 cm^-3, 300 K, dt = 1e10 s: end T about
//       720 K) the end T counts; the y(H2), y(e), y(HD) criteria and the fallback on a
//       failure act at any check_T_min;
//   (h) a call that the one step cannot finish is redone with backward_euler_adaptive and counted.
// "Equal bit for bit" covers the abundances, T, mu, gamma, var, cons_carry, the step hint,
// Lambda_net and the step count.
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "thermo/eos.h"

using M = arche::Nakauchi2019;
using Sp = M::Sp;
using Y = std::array<double, M::N_sp>;

namespace {

struct State {
  double nH, T, t_ff;
  Y y;
};

// Row of a free-fall prim_collapse run (backward_euler_adaptive), species in Sp order (as in
// per_species_substep_gate.cc): the n_H = 1e3 state, whose abundances are also those of the
// hot state (its nH and T are replaced below).
const State kStates[1] = {
    {1001.2604864192095, 227.71165850645585, 44550362615216.797,
     {9.989889e-01, 5.038704e-04, 3.250088e-06, 3.249987e-06, 1.569501e-15,
      7.059401e-15, 1.868389e-13, 8.188800e-02, 4.369091e-29, 2.298454e-28,
      2.156918e-17, 2.513955e-05, 1.303820e-07, 6.781716e-11, 4.230376e-20,
      5.992125e-18, 4.310340e-10, 4.857932e-20, 3.396600e-11, 4.909923e-21,
      4.814549e-21, 0.0, 0.0}},
};
constexpr double kHotNH = 1.0e10;  // [cm^-3]
constexpr double kHotT = 2600.0;   // [K]
constexpr double kHotDt = 1.0e6;   // [s]

arche::ChemCell<M> make_cell(const Y& y, double nH, double T) {
  arche::ChemCell<M> c;
  c.state.y = y;
  c.state.nH = nH;
  c.state.T_K = T;
  auto ec = arche::thermo::make_eos_composition<M>(y, arche::kMassPerHConstant);
  c.state.mu = arche::thermo::mean_molecular_weight(ec);
  c.state.gamma = arche::thermo::adiabatic_index(ec, T);
  return c;
}

using Cell = arche::ChemCell<M>;

// Bit-for-bit equality of two calls: end state, the cell's history (var, cons_carry, step
// hint), the interval-mean cooling and the step counts.
bool same(const Cell& a, const arche::ChemFullRates& ra, const Cell& b,
          const arche::ChemFullRates& rb) {
  return a.state.y == b.state.y && a.state.T_K == b.state.T_K && a.state.mu == b.state.mu &&
         a.state.gamma == b.state.gamma && a.var == b.var && a.cons_carry == b.cons_carry &&
         a.step_hint.h == b.step_hint.h && a.step_hint.nH == b.step_hint.nH &&
         a.step_hint.T_K == b.step_hint.T_K && ra.Lambda_net == rb.Lambda_net &&
         ra.status.accepted_substeps == rb.status.accepted_substeps &&
         ra.solver_failed == rb.solver_failed;
}

struct Run {
  Cell c;
  arche::ChemFullRates r;
};

}  // namespace

int main() {
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  int failures = 0;
  auto check = [&](bool ok, const char* what, double v) {
    std::printf("%s %s (%.3e)\n", ok ? "ok  " : "FAIL", what, v);
    if (!ok) ++failures;
  };
  arche::ChemShielding sh{};
  arche::ChemParams p{};
  p.T_rad = 57.225;
  arche::ChemParams ps = p, pd = p, pc = p;
  // ps: the one step alone (backward_euler_one_step_checked with bounds that never act);
  // runs with ps must not fall back (checked in `expect`).
  ps.solver = arche::ChemSolver::backward_euler_one_step_checked;
  ps.check_dlog_y = ps.check_dlog_y_HD = 1.0e300;
  ps.check_dlog_T = ps.check_dlog_T_cold = 1.0e300;
  ps.check_T_min = 0.0;
  pd.solver = arche::ChemSolver::backward_euler_adaptive;
  pc.solver = arche::ChemSolver::backward_euler_one_step_checked;

  auto run = [&](const arche::ChemParams& q, const Cell& in, double dt) {
    Run o{in, {}};
    o.r = arche::chem_full_step<M>(o.c, dt, q, sh, tbl);
    return o;
  };
  // One case: the one step, backward_euler_adaptive and backward_euler_one_step_checked (parameters pq) from the same
  // input cell. The result of backward_euler_one_step_checked must be backward_euler_adaptive's (fallback) or
  // the one step's (none) bit for bit, with the counter, and the two must differ (so the
  // case can tell them apart). Returns the one step's run for further checks.
  auto expect = [&](const char* name, const Cell& in, double dt, const arche::ChemParams& pq,
                    bool fallback) {
    const Run s = run(ps, in, dt), d = run(pd, in, dt), c = run(pq, in, dt);
    char buf[256];
    std::snprintf(buf, sizeof buf, "%s: calls succeed", name);
    check(!s.r.solver_failed && !d.r.solver_failed && !c.r.solver_failed, buf, dt);
    std::snprintf(buf, sizeof buf, "%s: the one step alone does not fall back", name);
    check(s.r.status.check_fallbacks == 0, buf, s.r.status.check_fallbacks);
    std::snprintf(buf, sizeof buf, "%s: the one step and backward_euler_adaptive differ", name);
    check(!same(s.c, s.r, d.c, d.r), buf, 0.0);
    std::snprintf(buf, sizeof buf, "%s: result equals %s bit for bit", name,
                  fallback ? "backward_euler_adaptive" : "the one step");
    check(fallback ? same(c.c, c.r, d.c, d.r) : same(c.c, c.r, s.c, s.r), buf, 0.0);
    std::snprintf(buf, sizeof buf, "%s: %d fallback counted", name, fallback ? 1 : 0);
    check(c.r.status.check_fallbacks == (fallback ? 1 : 0) &&
              c.r.status.check_fallbacks_failed == 0,
          buf, c.r.status.check_fallbacks);
    return s;
  };
  auto dlog = [&](const Run& s, const Y& y0, int i) {
    return std::log10(s.c.state.y[i] / y0[i]);
  };
  arche::ChemParams loose_T = pc;
  loose_T.check_dlog_T = 10.0;  // leave y(H2), y(e), y(HD) the only triggers

  const State& s0 = kStates[0];
  const Cell cold = make_cell(s0.y, s0.nH, s0.T);
  const double dt_a = 1.0e-3 * s0.t_ff;

  // (a) small change: the one step's result, no fallback.
  expect("(a) small change", cold, dt_a, pc, false);

  // (b) hot H2-destruction state (abundances of state 0): backward_euler_adaptive's result.
  const Cell hot = make_cell(s0.y, kHotNH, kHotT);
  {
    const Run s = expect("(b) hot H2 destruction", hot, kHotDt, pc, true);
    check(dlog(s, s0.y, Sp::H2) < -0.1, "(b) the one step lowers y(H2) by more than 0.1 dex [dex]",
          dlog(s, s0.y, Sp::H2));
    expect("(b) y(H2) alone (T check loosened)", hot, kHotDt, loose_T, true);
  }

  // (e) only y(e) triggers: n_H = 1e7 cm^-3, T = 250 K, dt = 1e10 s (y(e) falls by 0.24
  //     dex, y(H2) by 0.04 and y(HD) by 0.03 dex); T check loosened.
  {
    const Cell in = make_cell(s0.y, 1.0e7, 250.0);
    const Run s = run(ps, in, 1.0e10);
    check(std::abs(dlog(s, s0.y, Sp::e)) > 0.1 && std::abs(dlog(s, s0.y, Sp::H2)) < 0.05 &&
              std::abs(dlog(s, s0.y, Sp::HD)) < 0.05,
          "(e) only y(e) changes by more than 0.05 dex under the one step [dex]",
          dlog(s, s0.y, Sp::e));
    expect("(e) only y(e)", in, 1.0e10, loose_T, true);
  }
  // (f) only y(HD) triggers: n_H = 1e3 cm^-3, T = 1000 K, dt = 1e10 s (y(HD) 0.46 dex).
  {
    const Cell in = make_cell(s0.y, 1.0e3, 1000.0);
    const Run s = run(ps, in, 1.0e10);
    check(std::abs(dlog(s, s0.y, Sp::HD)) > 0.1 && std::abs(dlog(s, s0.y, Sp::H2)) < 0.05 &&
              std::abs(dlog(s, s0.y, Sp::e)) < 0.05,
          "(f) only y(HD) changes by more than 0.05 dex under the one step [dex]",
          dlog(s, s0.y, Sp::HD));
    expect("(f) only y(HD)", in, 1.0e10, loose_T, true);
  }

  // (g) floor: y(HD) = 0 at the start rises to 5.7e-16 (below the floor 1e-14): no change
  //     is seen, no fallback. y(HD) = 1e-20 rising to 5.7e-14 crosses the floor (0.75 dex
  //     above it): fallback. n_H = 1e3 cm^-3, T = 228 K.
  {
    Y y = s0.y;
    y[Sp::HD] = 0.0;
    const Run s = expect("(g) y(HD) from 0 stays below the floor", make_cell(y, s0.nH, s0.T),
                         1.0e4, pc, false);
    check(s.c.state.y[Sp::HD] > 1.0e-17 && s.c.state.y[Sp::HD] < arche::kCheckFloorY,
          "(g) y(HD) after the call is below the floor [per H nucleus]", s.c.state.y[Sp::HD]);
    y[Sp::HD] = 1.0e-20;
    const Run t = expect("(g) y(HD) crosses the floor", make_cell(y, s0.nH, s0.T), 1.0e6, pc,
                         true);
    check(t.c.state.y[Sp::HD] > arche::kCheckFloorY,
          "(g) y(HD) after the call is above the floor [per H nucleus]", t.c.state.y[Sp::HD]);
  }

  // (w) warm input cell: the cell has a step hint, var and cons_carry from an earlier
  //     backward_euler_adaptive call of width 1e-6 t_ff, so the hint (< 1e-5 t_ff) is far below the
  //     width 1e-3 t_ff of the call under test; the fallback must restore it, because
  //     backward_euler_adaptive starts its first attempt at the hint.
  {
    const Run first = run(pd, cold, 1.0e-6 * s0.t_ff);
    check(first.c.step_hint.h > 0.0 && first.c.step_hint.h < 0.1 * dt_a,
          "(w) the warm cell has a step hint far below the next call's width [s]",
          first.c.step_hint.h);
    Cell warm = first.c;
    warm.state.T_K = s0.T;  // the host's temperature (the call returns T unchanged)
    arche::ChemParams tight = pc;
    tight.check_dlog_y = 1.0e-9;
    expect("(w) warm cell, fallback", warm, dt_a, tight, true);
    expect("(w) warm cell, no fallback", warm, dt_a, pc, false);
  }

  // (c) thresholds: a looser one keeps the one step's result in (b); a tighter one makes (a)
  //     fall back (y alone, T alone).
  {
    arche::ChemParams q = pc;
    q.check_dlog_y = 1.0e-9;
    expect("(c) check_dlog_y = 1e-9", cold, dt_a, q, true);
    q = pc;
    q.check_dlog_T = 1.0e-9;
    q.check_T_min = 0.0;  // the T criterion at every T
    expect("(c) check_dlog_T = 1e-9, check_T_min = 0", cold, dt_a, q, true);
    q = pc;
    q.check_dlog_y = 10.0;
    q.check_dlog_y_HD = 10.0;
    q.check_dlog_T = 10.0;
    q.check_dlog_T_cold = 10.0;
    expect("(c) all four bounds = 10 in (b)", hot, kHotDt, q, false);
  }

  // (m) check_T_min. y thresholds loosened to 10 dex where only the T criterion is meant to
  //     act; check_dlog_T = 1e-9 so that any T change counts.
  {
    arche::ChemParams q = pc;
    q.check_dlog_y = 10.0;
    q.check_dlog_y_HD = 10.0;
    q.check_dlog_T = 1.0e-9;
    q.check_dlog_T_cold = 1.0e30;  // no T criterion below check_T_min
    // cold state: T_in = 227.7 K, T falls over the call (H2/HD cooling).
    q.check_T_min = 1000.0;  // above T_in and T_end: no T criterion
    expect("(m) T 228 K < check_T_min = 1000, 1e-9 dex T criterion", cold, dt_a, q, false);
    q.check_T_min = s0.T;  // T_in == check_T_min: applies (>=); T_end < T_in
    expect("(m) check_T_min = T_in", cold, dt_a, q, true);
    q.check_T_min = std::nextafter(s0.T, 1.0e30);  // just above T_in (and T_end)
    expect("(m) check_T_min just above T_in", cold, dt_a, q, false);
    q.check_T_min = 0.0;
    expect("(m) check_T_min = 0", cold, dt_a, q, true);
    // hot state, T_in = 2600 K (T criterion alone: y thresholds 10 dex)
    q.check_T_min = 1000.0;
    expect("(m) T 2600 K >= check_T_min = 1000", hot, kHotDt, q, true);
    q.check_T_min = 1.0e4;
    expect("(m) T 2600 K < check_T_min = 1e4", hot, kHotDt, q, false);
    // heating state: T_in = 300 K, the one step's end T about 720 K (check_T_min between).
    const Cell warmup = make_cell(s0.y, 1.0e10, 300.0);
    q.check_T_min = 500.0;
    expect("(m) T_in 300 K < check_T_min = 500 <= T_end", warmup, 1.0e10, q, true);
    q.check_T_min = 1000.0;
    expect("(m) check_T_min = 1000 above T_in and T_end", warmup, 1.0e10, q, false);
    // the y criteria and the failure fallback do not depend on check_T_min.
    q = pc;
    q.check_dlog_T = 10.0;
    q.check_dlog_T_cold = 10.0;
    q.check_T_min = 1.0e30;
    expect("(m) y(H2) at check_T_min = 1e30", hot, kHotDt, q, true);
    expect("(m) y(e) at check_T_min = 1e30", make_cell(s0.y, 1.0e7, 250.0), 1.0e10, q, true);
    expect("(m) y(HD) at check_T_min = 1e30", make_cell(s0.y, 1.0e3, 1000.0), 1.0e10, q, true);
    auto c = cold;
    const auto r = arche::chem_full_step<M>(c, -1.0, q, sh, tbl);
    check(r.solver_failed && r.status.check_fallbacks == 1 && r.status.check_fallbacks_failed == 1,
          "(m) a failing call falls back at check_T_min = 1e30", r.status.check_fallbacks_failed);
  }

  // (n) an end temperature that is not finite and positive counts whatever check_T_min
  //     (check_T_exceeded, the T criterion of the check); the call itself cannot produce one.
  {
    arche::ChemParams q = pc;
    q.check_T_min = 1.0e30;  // below it everywhere ...
    q.check_dlog_T_cold = 1.0e30;  // ... and no bound there: the change criterion is off
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double bad_end[4] = {0.0, -5.0, nan, inf};
    for (double te : bad_end)
      check(arche::check_T_exceeded(300.0, te, q), "(n) end T not finite and positive counts", te);
    check(!arche::check_T_exceeded(300.0, 301.0, q), "(n) a finite end T below check_T_min does not", 301.0);
    q.check_T_min = 0.0;
    check(arche::check_T_exceeded(300.0, 310.0, q) && !arche::check_T_exceeded(300.0, 300.5, q),
          "(n) the change criterion with check_T_min = 0 [K]", 310.0);
  }

  // (p) the cold T bound and the y(HD) bound. T: check_dlog_T applies where max(T_in, T_end)
  //     >= check_T_min, check_dlog_T_cold below it (and neither is used in the other
  //     regime); y(HD): check_dlog_y_HD, y(H2) and y(e): check_dlog_y.
  {
    arche::ChemParams q = pc;
    q.check_dlog_y = 10.0;
    q.check_dlog_y_HD = 10.0;
    q.check_dlog_T = 10.0;
    q.check_dlog_T_cold = 1.0e-9;
    expect("(p) cold T 228 K: check_dlog_T_cold = 1e-9 acts", cold, dt_a, q, true);
    q.check_dlog_T_cold = 10.0;
    q.check_dlog_T = 1.0e-9;  // the hot bound must not act on a cold state
    expect("(p) cold T 228 K: check_dlog_T = 1e-9 does not act below check_T_min", cold, dt_a, q, false);
    q.check_dlog_T_cold = 1.0e-9;
    q.check_dlog_T = 10.0;
    expect("(p) hot T 2600 K: check_dlog_T_cold = 1e-9 does not act above check_T_min", hot, kHotDt, q, false);
    q.check_dlog_T = 1.0e-9;
    expect("(p) hot T 2600 K: check_dlog_T = 1e-9 acts", hot, kHotDt, q, true);
    // direct: T change of 0.02 dex (300 -> 314.1 K)
    arche::ChemParams t = pc;
    t.check_T_min = 1000.0;
    t.check_dlog_T = 0.005;
    t.check_dlog_T_cold = 0.03;
    const double up2 = 300.0 * std::pow(10.0, 0.02), up4 = 300.0 * std::pow(10.0, 0.04);
    check(!arche::check_T_exceeded(300.0, up2, t), "(p) 0.02 dex below check_T_min: under check_dlog_T_cold = 0.03", up2);
    check(arche::check_T_exceeded(300.0, up4, t), "(p) 0.04 dex below check_T_min: over check_dlog_T_cold = 0.03", up4);
    check(!arche::check_T_exceeded(300.0, 300.0 / std::pow(10.0, 0.02), t), "(p) a fall of 0.02 dex below check_T_min: under check_dlog_T_cold", 0.02);
    check(arche::check_T_exceeded(2000.0, 2000.0 * std::pow(10.0, 0.02), t), "(p) 0.02 dex above check_T_min: over check_dlog_T = 0.005", 2000.0);
    check(!arche::check_T_exceeded(2000.0, 2000.0 * std::pow(10.0, 0.004), t), "(p) 0.004 dex above check_T_min: under check_dlog_T = 0.005", 2000.0);
    t.check_T_min = 0.0;
    check(arche::check_T_exceeded(300.0, up2, t), "(p) check_T_min = 0: check_dlog_T at 300 K", up2);
    // y(HD) alone: n_H = 1e3 cm^-3, T = 600 K, dt = 3e9 s lowers y(HD) by 0.031 dex (y(H2), y(e): < 1e-3).
    const Cell hd = make_cell(s0.y, 1.0e3, 600.0);
    arche::ChemParams r = pc;
    r.check_dlog_T = 10.0;
    r.check_dlog_T_cold = 10.0;
    {
      const Run s = expect("(p) y(HD) 0.031 dex > check_dlog_y_HD = 0.025 (default)", hd, 3.0e9, r, true);
      check(std::abs(dlog(s, s0.y, Sp::HD)) > 0.025 && std::abs(dlog(s, s0.y, Sp::HD)) < 0.05 &&
                std::abs(dlog(s, s0.y, Sp::H2)) < 0.01 && std::abs(dlog(s, s0.y, Sp::e)) < 0.01,
            "(p) only y(HD) changes, by 0.025-0.05 dex under the one step [dex]", dlog(s, s0.y, Sp::HD));
    }
    r.check_dlog_y_HD = 0.05;
    expect("(p) y(HD) 0.031 dex < check_dlog_y_HD = 0.05", hd, 3.0e9, r, false);
    r.check_dlog_y = 0.025;  // check_dlog_y must not act on y(HD)
    expect("(p) check_dlog_y = 0.025 does not act on y(HD)", hd, 3.0e9, r, false);
    r = pc;
    r.check_dlog_T = 10.0;
    r.check_dlog_T_cold = 10.0;
    r.check_dlog_y_HD = 10.0;  // y(H2) in (b) is still held to check_dlog_y
    expect("(p) y(H2) 0.13 dex acts with check_dlog_y_HD = 10", hot, kHotDt, r, true);
  }

  // (d) refusals.
  {
    const double bad[4] = {0.0, -0.05, std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::infinity()};
    for (int k = 0; k < 4; ++k) {
      for (int w = 0; w < 5; ++w) {
        if (w == 2 && bad[k] == 0.0) continue;  // check_T_min = 0 is valid
        arche::ChemParams q = pc;
        (w == 0   ? q.check_dlog_y
         : w == 1 ? q.check_dlog_T
         : w == 2 ? q.check_T_min
         : w == 3 ? q.check_dlog_T_cold
                  : q.check_dlog_y_HD) = bad[k];
        auto c = cold;
        bool threw = false;
        try {
          (void)arche::chem_full_step<M>(c, dt_a, q, sh, tbl);
        } catch (const std::invalid_argument&) {
          threw = true;
        }
        check(threw, w == 0   ? "(d) invalid check_dlog_y throws"
                     : w == 1 ? "(d) invalid check_dlog_T throws"
                     : w == 2 ? "(d) invalid check_T_min throws"
                     : w == 3 ? "(d) invalid check_dlog_T_cold throws"
                              : "(d) invalid check_dlog_y_HD throws",
              bad[k]);
      }
    }
    arche::ChemParams q = pc;
    q.integrator = arche::Integrator::BackwardEulerBDF2;
    auto c = cold;
    bool threw = false;
    try {
      (void)arche::chem_full_step<M>(c, dt_a, q, sh, tbl);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "(d) BackwardEulerBDF2 with backward_euler_one_step_checked throws", 0.0);
  }

  // (h) a call that the one step cannot finish is redone with backward_euler_adaptive and counted (both
  //     counters). dt <= 0 fails in the one step and in backward_euler_adaptive alike, so the result is
  //     backward_euler_adaptive's failure, the cell is unchanged and both counters are 1.
  {
    Cell c = cold;
    const auto r = arche::chem_full_step<M>(c, -1.0, pc, sh, tbl);
    check(r.solver_failed && c.state.y == cold.state.y && c.state.T_K == cold.state.T_K &&
              r.status.check_fallbacks == 1 && r.status.check_fallbacks_failed == 1,
          "(h) a failing call falls back and is counted (check_fallbacks_failed = 1)",
          r.status.check_fallbacks_failed);
  }
  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
