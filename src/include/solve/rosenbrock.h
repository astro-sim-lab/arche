// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// rosenbrock.h — one step of an L-stable Rosenbrock method with an embedded
// error estimate, for an autonomous system x' = f(x), x in R^N.
//
// Method: RODAS3 (4 stages, order 3, embedded order 2, stiffly accurate,
// gamma = 1/2) and ROS3 (3 stages, order 3, embedded order 2, L-stable,
// gamma = 0.4358665...).  Coefficients are the ones of the Kinetic PreProcessor's
// int/rosenbrock.f90 (subroutines Rodas3 and Ros3); the observed orders of x1 and of
// the embedded value, and L-stability, are checked in tests/rosenbrock_step.cc.  Original
// references: Sandu et al., Atmos. Environ. 31, 3459 (1997) (bibcode
// 1997AtmEn..31.3459S); the method class: Hairer & Wanner, Solving ODEs II,
// Sect. IV.7.
//
// Form (stage vectors u_i; Gamma^-1 = diag(1/gamma) - C):
//   (1/(h gamma) I - J) u_i = f(Y_i) + sum_{j<i} C_ij / h u_j,
//   Y_i = x0 + sum_{j<i} A_ij u_j,
//   x1  = x0 + sum_i M_i u_i,        err = sum_i E_i u_i = x1 - xhat1,
// J = df/dx at x0 (exact for the stated order).  One LU of (1/(h gamma) I - J)
// per step, one back-substitution per stage, no Newton iteration.
//
// Invariants: a linear invariant c.x (c.f(x) = 0 for all x and c.J = 0) is
// preserved to rounding by every Rosenbrock step, since c.u_i = 0 follows by
// induction over the stages.  This needs J exact in the invariant's rows; a
// Jacobian with finite-difference columns keeps it only to their accuracy.
// Positivity is not preserved by the kernel (a stage or a step can produce y < 0).  The
// ARCHE adapter below refuses stages and end states below minus the error weight and clips
// smaller negative values to 0.
//
// Use in ARCHE: rosenbrock_attempt (below) is the adapter for ChemSolver::rosenbrock_rodas3; the
// kernel itself is generic in the callable f.  ARCHE's `evaluate` is the residual of a
// backward-Euler step, not the rate, so the adapter builds the rate form on (y, w = e/e0)
// (T from the EOS inversion), with the chain rule from the (y, T) Jacobian.  With (y, T) as
// the state the mass matrix d(y, e)/d(y, T) is not constant and the scheme would need
// second EOS derivatives, hence e as the variable.
// ---------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cmath>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "solve/integrator.h"  // DenseLU, Tolerance

namespace arche {
namespace integ {
namespace ros {

// Coefficients in the layout above; A and C are S x S row-major, strictly lower
// triangular.  reuse_f[i]: Y_i equals Y_{i-1}, so stage i-1's f is reused (reuse_f[0] is
// not used: stage 0 takes f(x0) from the caller).
template <int S>
struct Tableau {
  double gamma;
  std::array<double, S * S> A;
  std::array<double, S * S> C;
  std::array<double, S> M;
  std::array<double, S> E;
  std::array<bool, S> reuse_f;
  int order;           // of x1
  int embedded_order;  // of xhat1 = x1 - err
};

// RODAS3, KPP int/rosenbrock.f90 Rodas3 (A_21 = 0: Y_2 = x0, so f is evaluated at
// stages 1, 3, 4 only: 3 evaluations).  Stiffly accurate: x1 is the stage-4 state.
inline constexpr Tableau<4> kRodas3 = {
    0.5,
    {0, 0, 0, 0,   //
     0, 0, 0, 0,   //
     2, 0, 0, 0,   //
     2, 0, 1, 0},
    {0, 0, 0, 0,   //
     4, 0, 0, 0,   //
     1, -1, 0, 0,  //
     1, -1, -8.0 / 3.0, 0},
    {2, 0, 1, 1},
    {0, 0, 0, 1},
    {false, true, false, false},
    3,
    2};

// ROS3, KPP int/rosenbrock.f90 Ros3 (L-stable, 3 stages, 2 f evaluations).
inline constexpr Tableau<3> kRos3 = {
    0.43586652150845899941601945119356,
    {0, 0, 0,  //
     1.0, 0, 0,  //
     1.0, 0.0, 0},
    {0, 0, 0,  //
     -0.10156171083877702091975600115545e1, 0, 0,  //
     0.40759956452537699824805835358067e1, 0.92076794298330791242156818474003e1, 0},
    {1.0, 0.61697947043828245592553615689730e1, -0.42772256543218573326238373806514},
    {0.5, -0.29079558716805469821718236208017e1, 0.22354069897811569627360909276199},
    {false, false, true},
    3,
    2};

enum class Status { ok, singular, bad_state };

// One step of width h from x0.  f(x, dx) writes f(x) into dx and returns false when
// x is not a valid state (non-finite, T <= 0, ...).  J = df/dx at x0 (row-major,
// J[i*N+j] = d f_i / d x_j) and f0 = f(x0).  On ok, x1 is the new state and err the
// embedded error estimate x1 - xhat1 (order embedded_order + 1 local error of xhat1).
// n_f, if given, is incremented by the number of f evaluations made here.
template <int N, int S, class F>
Status step(const Tableau<S>& tb, F&& f, const std::array<double, N * N>& J,
            const std::array<double, N>& x0, const std::array<double, N>& f0,
            double h, std::array<double, N>& x1, std::array<double, N>& err,
            int* n_f = nullptr) {
  std::array<double, N * N> G{};
  const double inv = 1.0 / (h * tb.gamma);
  for (int i = 0; i < N * N; ++i) G[i] = -J[i];
  for (int i = 0; i < N; ++i) G[i * N + i] += inv;
  DenseLU<N> lu;
  if (!lu.factor(G)) return Status::singular;

  std::array<std::array<double, N>, S> u{};
  std::array<double, N> fc = f0;
  for (int i = 0; i < S; ++i) {
    if (i > 0 && !tb.reuse_f[i]) {
      std::array<double, N> Y = x0;
      for (int j = 0; j < i; ++j) {
        const double a = tb.A[i * S + j];
        if (a != 0.0)
          for (int k = 0; k < N; ++k) Y[k] += a * u[j][k];
      }
      if (!f(Y, fc)) return Status::bad_state;
      if (n_f) ++*n_f;
    }
    std::array<double, N> rhs = fc;
    for (int j = 0; j < i; ++j) {
      const double c = tb.C[i * S + j] / h;
      if (c != 0.0)
        for (int k = 0; k < N; ++k) rhs[k] += c * u[j][k];
    }
    lu.solve(rhs);
    u[i] = rhs;
  }
  x1 = x0;
  err.fill(0.0);
  for (int i = 0; i < S; ++i)
    for (int k = 0; k < N; ++k) {
      x1[k] += tb.M[i] * u[i][k];
      err[k] += tb.E[i] * u[i][k];
    }
  for (int k = 0; k < N; ++k)
    if (!arche::is_finite(x1[k]) || !arche::is_finite(err[k])) return Status::bad_state;
  return Status::ok;
}

// Error norm of the embedded error for the layout (N_sp abundances, T):
// max(RMS over the abundances, |err_T| / w_T), weights atol + rtol max(|y0|, |y1|) per
// abundance and w_T = rtol_T max(|T0|, |T1|).  T is controlled on its own so that rtol_T
// bounds the temperature error alone (inside one RMS with the abundances it would be
// diluted by up to sqrt(N_sp + 1)).  <= 1 means accepted; the caller scales h by
// kSafety (1/err)^(1/(embedded_order + 1)), bounded by kShrinkMin and kGrowMax.
template <int N_sp>
double error_norm(const std::array<double, N_sp + 1>& x0,
                  const std::array<double, N_sp + 1>& x1,
                  const std::array<double, N_sp + 1>& err, const Tolerance& tol) {
  double s = 0.0;
  for (int i = 0; i < N_sp; ++i) {
    const double w =
        tol.atol + tol.rtol * std::max(std::abs(x0[i]), std::abs(x1[i]));
    s += (err[i] / w) * (err[i] / w);
  }
  const double wT =
      tol.rtol_T * std::max(std::abs(x0[N_sp]), std::abs(x1[N_sp]));
  return std::max(std::sqrt(s / N_sp), std::abs(err[N_sp]) / wT);
}

}  // namespace ros

// One Rosenbrock attempt (RODAS3) of width h from (y0, T0), for ChemSolver::rosenbrock_rodas3.
//
// State x = (y, w), y per H nucleus [-], w = e / e0 [-] (e the specific internal energy of
// eos_energy [erg g^-1], e0 its value at (y0, T0)); T follows from the EOS inversion.
// Rate form (assumption: no grain release):
//   dy/dt = r(y, T) + s_LW(y, T),   dw/dt = -(L_chem + L_rad - Gamma)(y, T) / e0 [s^-1],
// r the reactions, s_LW the Lyman-Werner first-order sinks (add_lw_sinks; J_LW21 > 0),
// L_chem the rate form of compute_chemistry_cooling with the reactions' rates alone
// (dy = r, dt = 1 s), L_rad the end-state radiative cooling of `evaluate`
// (rad_implicit), Gamma the CR heating.  As in the backward-Euler steps, the LW channels
// change y at fixed specific internal energy: s_LW enters neither L_chem nor the energy
// row.  Their rate coefficients depend on (n_H, T) and the columns of ChemShielding, not
// on y, so the Jacobian has their constant y part (add_lw_jacobian) and their T part in
// the forward difference below.
// Jacobian of f in (y, w): the reaction part from ensure_jacobian (analytic, at fixed T),
// the T column by a forward difference of `evaluate` (kFdT), the energy row's y columns as
// in coupled_step (finite differences at fixed rate coefficients, for every species since
// the rate form's chemistry heat depends on y through r(y); emitter-only species shift the
// line cooling by their exact slope), then the chain rule with
// dT/dy_j|e = -e_y,j / e_T and dT/dw = e0 / e_T (e_y, e_T by forward differences of the EOS, steps 1e-4 per H nucleus and kFdT T).
// The energy row's y columns are second-order differences (see below); its line-cooling
// and CR-heating derivatives at fixed rate coefficients are approximate (as in
// coupled_step's matrix).
// Stage states are evaluated at max(y, 0) and a stage below -(atol + rtol |y0_i|) refuses
// the attempt (output_rejected); an end state with y_i < -(atol + rtol max(|y0_i|,
// |y1_i|)) is refused (s1.ok = false, reason output_rejected), a smaller negative y is set
// to 0 and T recomputed from e at the clipped y.
// Outputs: s0 = rates at the start, s1 = end state (y clipped, T, var, rad_end, es_end,
// L_chem, Gamma at the end; rad_mean = rad_end), err = ros::error_norm of the embedded error
// in (y, T) (T error = T1 - T(y1 - err_y, e1 - err_e)).
template <class Model>
void rosenbrock_attempt(
    double nH, const std::array<double, Model::N_sp>& y0, double T0, double h,
    const ChemParams& p, const ChemShielding& shield, const EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl, const Tolerance& tol,
    StepResult<Model>& s0, StepResult<Model>& s1, double& err) {
  constexpr int N = Model::N_sp;
  constexpr int M = N + 1;
  using YVec = std::array<double, N>;
  using XVec = std::array<double, M>;
  const double mH = p.mass_factor_per_h_nucleus;
  s0 = StepResult<Model>{};
  s1 = StepResult<Model>{};
  s1.reason = SolveFailure::nonfinite;
  err = std::numeric_limits<double>::infinity();
  const double e0 = eos_energy<Model>(y0, T0, mH);
  if (!(e0 > 0.0) || !arche::is_finite(e0)) return;

  Context<Model> c;  // evaluate() only reads these; its F (a backward-Euler residual) is unused
  c.nH = nH;
  c.h = 1.0;
  c.e0 = e0;
  c.p = &p;
  c.shield = &shield;
  c.tbl = &tbl;
  c.es0 = es0;
  c.rad_implicit = true;
  c.lw = shield.J_LW21 > 0.0;

  auto clip = [](YVec y) {
    for (double& v : y) v = std::max(v, 0.0);
    return y;
  };
  auto T_of = [&](const YVec& y, double e) {
    return thermo::temperature_from_specific_internal_energy<Model>(y, mH, e);
  };
  // dy/dt (ev.r: reactions + LW sinks), eps = de/dt [erg g^-1 s^-1] and L_chem at (y, T).
  // L_chem takes the reactions' rates alone (ev.r minus the LW sinks).
  auto rates = [&](const YVec& y, double T, Eval<Model>& ev, double& Lc,
                   double& eps) {
    c.y0 = y;
    evaluate<Model>(c, y, T, &ev);
    YVec r_react = ev.r;
    if (c.lw) {
      YVec s_lw{};
      add_lw_sinks<Model>(ev.lw, y, s_lw, nullptr);
      for (int i = 0; i < N; ++i) r_react[i] -= s_lw[i];
    }
    compute_chemistry_cooling<Model>(y, r_react, ev.k, nH, T, 1.0, p.h2heat_ncr,
                                     &p.h2heat_cascade, mH, Lc,
                                     cont_emission_at_abundances(p.cont_emission,
                                                                 Model::has_grain));
    eps = -(Lc + ev.rad_end.total() - ev.Gamma);
  };
  auto finite_rates = [&](const Eval<Model>& ev, double eps) {
    bool ok = arche::is_finite(eps);
    for (int i = 0; i < N && ok; ++i) ok = arche::is_finite(ev.r[i]);
    return ok;
  };
  // Stage states: f is evaluated at max(y, 0); a stage abundance below -w_i (the error
  // weight at y0) refuses the attempt, since the clipped f no longer belongs to the
  // linearisation J and the embedded estimate would not measure the difference.
  bool stage_negative = false;
  auto f = [&](const XVec& x, XVec& dx) {
    YVec y;
    for (int i = 0; i < N; ++i) {
      if (x[i] < -(tol.atol + tol.rtol * std::abs(y0[i]))) {
        stage_negative = true;
        return false;
      }
      y[i] = std::max(x[i], 0.0);
    }
    const double T = T_of(y, e0 * x[N]);
    if (!arche::is_finite(T) || !(T > 0.0)) return false;
    Eval<Model> ev;
    double Lc = 0.0, eps = 0.0;
    rates(y, T, ev, Lc, eps);
    if (!finite_rates(ev, eps)) return false;
    for (int i = 0; i < N; ++i) dx[i] = ev.r[i];
    dx[N] = eps / e0;
    return true;
  };

  // Start state: rates, Jacobian.
  const YVec ys = clip(y0);
  Eval<Model> ev;
  double Lc = 0.0, eps = 0.0;
  rates(ys, T0, ev, Lc, eps);
  if (!finite_rates(ev, eps)) return;
  auto fill = [&](StepResult<Model>& s, const YVec& y, double T,
                  const Eval<Model>& e, double L) {
    s.ok = true;
    s.reason = SolveFailure::none;
    s.y = y;
    s.T = T;
    s.var = e.var;
    s.L_chem = L;
    s.Gamma = e.Gamma;
    s.rad_mean = e.rad_end;
    s.rad_end = e.rad_end;
    s.es_end = e.es_end;
  };
  fill(s0, ys, T0, ev, Lc);
  XVec f0{};
  for (int i = 0; i < N; ++i) f0[i] = ev.r[i];
  f0[N] = eps / e0;

  ensure_jacobian<Model>(c, ys, T0, ev);
  const double dT = kFdT * T0;
  Eval<Model> ev2;
  double Lc2 = 0.0, eps2 = 0.0;
  rates(ys, T0 + dT, ev2, Lc2, eps2);
  if (!finite_rates(ev2, eps2)) return;
  std::array<double, N> r_T{};
  for (int i = 0; i < N; ++i) r_T[i] = (ev2.r[i] - ev.r[i]) / dT;
  const double eps_T = (eps2 - eps) / dT;
  // EOS derivatives at fixed (T, y) and fixed y.
  std::array<double, N> e_y{};
  for (int j = 0; j < N; ++j) {
    // e is smooth and (at constant mass per H nucleus) linear in y at fixed T: a step of
    // 1e-4 per H nucleus keeps the difference far above rounding for every species, where
    // coupled_step's relative step would leave noise for trace species (that noise, times
    // dr/dT, would enter the stiff block of the Jacobian).
    constexpr double kDyE = 1.0e-4;
    YVec y2 = ys;
    y2[j] += kDyE;
    e_y[j] = (eos_energy<Model>(y2, T0, mH) - e0) / kDyE;
  }
  const double e_T = (eos_energy<Model>(ys, T0 + dT, mH) - e0) / dT;
  if (!(e_T > 0.0) || !arche::is_finite(e_T)) return;
  // Energy row at fixed T and rate coefficients (energy_row's pattern, rate form).
  const ChemCoolingTerms cool =
      chemistry_cooling_terms(nH, T0, p.h2heat_ncr, &p.h2heat_cascade,
                              cont_emission_at_abundances(p.cont_emission,
                                                          Model::has_grain));
  auto eps_row = [&](const YVec& y, bool with_line, double line_shift) {
    YVec r{};
    std::array<double, 2 * Model::N_react> var{};
    compute_rhs<Model>(ev.k, nH, y, tbl, r, var);
    double L = 0.0;
    compute_chemistry_cooling<Model>(y, r, ev.k, nH, 1.0, cool, mH, L);
    double line = ev.rad_end.line + line_shift;
    double cnt = ev.rad_end.cnt;
    if (with_line) {
      Radiative rr = ev.rad_end;
      EscOf<Model> es = ev.es_end;
      lines_at<Model>(y, nH, T0, p, shield, es, rr);
      line = rr.line;
      // Under abundances_tau the gas continuum and its depth at y. (abundances keeps
      // the row of its introduction, with the continuum at the evaluation point.)
      if (cont_tau_at_abundances(p.cont_emission, Model::has_grain)) cnt = rr.cnt;
    }
    return -(L + line + cnt - ev.Gamma);
  };
  const double row0 = eps_row(ys, false, 0.0);
  std::array<double, M * M> J{};
  for (int j = 0; j < N; ++j) {
    // Every species: in rate form the chemistry heat depends on y through the rates r(y)
    // (e.g. L_H2 ~ dH2/dt above n_H = 1e13 cm^-3), not through dy = y - y0 alone, so
    // coupled_step's enters_energy_row shortcut does not apply (it left the stiff
    // energy-chemistry coupling out of J).
    // Second-order differences with a relative step of 1e-5: the step needs the energy
    // row to a relative accuracy near 1e-7 above n_H ~ 1e14 cm^-3, where a forward
    // difference (coupled_step's kFdYRel = 1e-7) loses the stiff energy-chemistry
    // coupling and the method drops to first order (tests/rosenbrock_order.cc checks the
    // order with this difference at n_H = 3e17 cm^-3).  Central where y_j - dy >= 0,
    // otherwise the one-sided three-point formula (abundances stay non-negative).
    double eps_y = 0.0;
    {
      constexpr double kFdYRelRow = 1.0e-5;
      const double dy = kFdYRelRow * std::max(std::abs(ys[j]), kFdYFloor);
      const double slope = line_slope<Model>(j, ev.rad_end);
      auto row_at = [&](double d) {
        YVec y2 = ys;
        y2[j] += d;
        return arche::is_nan(slope) ? eps_row(y2, reads_radiative<Model>(j, p), 0.0)
                                 : eps_row(y2, false, slope * (y2[j] - ys[j]));
      };
      if (ys[j] >= dy)
        eps_y = (row_at(dy) - row_at(-dy)) / (2.0 * dy);
      else
        eps_y = (-3.0 * row0 + 4.0 * row_at(dy) - row_at(2.0 * dy)) / (2.0 * dy);
    }
    const double dTdy = -e_y[j] / e_T;
    for (int i = 0; i < N; ++i) J[i * M + j] = ev.J[i * N + j] + r_T[i] * dTdy;
    J[N * M + j] = (eps_y + eps_T * dTdy) / e0;
  }
  for (int i = 0; i < N; ++i) J[i * M + N] = r_T[i] * e0 / e_T;
  J[N * M + N] = eps_T / e_T;
  for (double v : J)
    if (!arche::is_finite(v)) return;

  XVec x0{}, x1{}, ex{};
  for (int i = 0; i < N; ++i) x0[i] = ys[i];
  x0[N] = 1.0;
  const ros::Status st = ros::step<M, 4>(ros::kRodas3, f, J, x0, f0, h, x1, ex);
  if (st != ros::Status::ok) {
    s1.reason = st == ros::Status::singular ? SolveFailure::singular_jacobian
                : stage_negative                ? SolveFailure::output_rejected
                                                : SolveFailure::nonfinite;
    return;
  }
  YVec y1, yh;
  for (int i = 0; i < N; ++i) {
    const double w =
        tol.atol + tol.rtol * std::max(std::abs(y0[i]), std::abs(x1[i]));
    if (x1[i] < -w) {
      s1.reason = SolveFailure::output_rejected;
      return;
    }
    y1[i] = std::max(x1[i], 0.0);
    yh[i] = std::max(x1[i] - ex[i], 0.0);
  }
  const double e1 = e0 * x1[N];
  const double T1 = T_of(y1, e1);
  const double Th = T_of(yh, e0 * (x1[N] - ex[N]));
  if (!arche::is_finite(T1) || !(T1 > 0.0)) return;
  std::array<double, N + 1> xa{}, xb{}, xe{};
  for (int i = 0; i < N; ++i) {
    xa[i] = y0[i];
    xb[i] = y1[i];
    xe[i] = ex[i];
  }
  xa[N] = T0;
  xb[N] = T1;
  xe[N] = arche::is_finite(Th) ? T1 - Th : std::numeric_limits<double>::infinity();
  err = ros::error_norm<N>(xa, xb, xe, tol);
  // End state: rates at (y1, T1).
  Eval<Model> ev1;
  double Lc1 = 0.0, eps1 = 0.0;
  rates(y1, T1, ev1, Lc1, eps1);
  if (!finite_rates(ev1, eps1)) {
    err = std::numeric_limits<double>::infinity();
    return;
  }
  fill(s1, y1, T1, ev1, Lc1);
  // The host applies -dt Lambda_net (the mean of the two end-point rates) to its energy:
  // carry the difference between the step's actual energy change and that mean into the
  // chemistry heat of both end points, so that e0 - h Lambda_net = e1 (as coupled_step does
  // with its residual).  The size of this term is also an error measure of the trapezoid.
  // Lambda_net is exact; its split into components is not: where the start and end rates
  // differ much (n_H >~ 1e12 cm^-3), L_chem absorbs the trapezoid error of the line and
  // continuum terms.
  const double net0 = s0.L_chem + s0.rad_end.total() - s0.Gamma;
  const double net1 = s1.L_chem + s1.rad_end.total() - s1.Gamma;
  const double carry = (e0 - e1) / h - 0.5 * (net0 + net1);
  s0.L_chem += carry;
  s1.L_chem += carry;
}

}  // namespace integ
}  // namespace arche
