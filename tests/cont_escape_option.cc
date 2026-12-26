// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// cont_escape_option — CTest gate for ChemParams::cont_escape, the continuum escape
// fraction of the models without grains (solve/integrator.h cont_escape_fraction,
// continuum_at).
//
//   [a] step (the default of earlier versions) is bit-identical to the expression
//       used before the option, tau > 1 ? 1/tau^2 : 1, on a grid of depths including 0,
//       1 and 1 + 1 ulp; the default ChemParams{}.cont_escape is model_default, and
//       cont_escape_fraction(tau, model_default) == smooth on the grid.
//   [b] smooth = 1/[(1 + tau)(1 + tau/10)] (Hirano & Yoshida 2013, eq. 6): 1 at
//       tau = 0; against literals at tau = 0.5, 1, 3, 10, 100 (relative 1e-15);
//       decreasing and in (0, 1]; tau^2 beta -> 10 for tau >> 10 (relative 1.2e-6 at
//       tau = 1e7); not below step for tau >= 1.83 (smooth / step = 10 tau^2 /
//       ((1 + tau)(10 + tau)) >= 1 for 0.9 tau^2 - 1.1 tau - 1 >= 0, i.e.
//       tau >= 1.8296), checked on the grid.
//   [c] continuum_at<Nakauchi2019> at a thick state (n_H = 1e16 cm^-3, T = 5000 K,
//       tau ~ 1e3) and a thin-to-thick state (tau ~ 0.5-3): the depth is the same for
//       both laws, r.esc is cont_escape_fraction(r.tau, law), and the gas continuum
//       r.cnt scales with r.esc (relative 1e-14).
//   [d] chem_full_step<Nakauchi2019>: both laws succeed; the end-state esc_cnt is
//       cont_escape_fraction(tau_cnt, law) (relative 1e-14), also with smooth for
//       backward_euler_one_step_checked, rosenbrock_rodas3, per_species_substep and BDF2; a cast value outside the
//       enumeration throws std::invalid_argument; the default (model_default) gives the
//       end state of smooth bit for bit; the grain model Nakauchi2021 throws
//       std::invalid_argument for smooth, runs with step, and with the default
//       (model_default) gives the end state of step bit for bit.
// Abundances are per H nucleus.  Reads data/primordial.h5 and data/metal_grain.h5;
// runs from the project root.
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "thermo/eos.h"

using arche::ContEscape;
using arche::integ::cont_escape_fraction;

namespace {

int g_fail = 0;

void check(bool ok, const char* what, double v) {
  std::printf("%s %s (%.6e)\n", ok ? "ok  " : "FAIL", what, v);
  if (!ok) ++g_fail;
}

double rel(double a, double b) { return std::abs(a / b - 1.0); }

void check_laws() {
  std::printf("[a] step bit-identical to the old expression\n");
  const double taus[] = {0.0, 1.0e-8, 0.3, 0.999, 1.0,
                         std::nextafter(1.0, 2.0), 1.5, 3.0, 10.0, 1.0e3, 1.0e7};
  bool same = true;
  for (double t : taus) {
    const double old = t > 1.0 ? 1.0 / (t * t) : 1.0;
    same = same && cont_escape_fraction(t, ContEscape::step) == old;
  }
  check(same, "step == (tau > 1 ? 1/tau^2 : 1) on the grid", 0.0);
  check(arche::ChemParams{}.cont_escape == ContEscape::model_default,
        "ChemParams{}.cont_escape == model_default", 0.0);
  bool as_smooth = true;
  for (double t : taus)
    as_smooth = as_smooth && cont_escape_fraction(t, ContEscape::model_default) ==
                                 cont_escape_fraction(t, ContEscape::smooth);
  check(as_smooth, "model_default == smooth on the grid", 0.0);

  std::printf("[b] smooth\n");
  check(cont_escape_fraction(0.0, ContEscape::smooth) == 1.0, "smooth(0) == 1", 0.0);
  // 1/[(1 + tau)(1 + tau/10)] by hand: 1/(1.5*1.05), 1/(2*1.1), 1/(4*1.3), 1/(11*2),
  // 1/(101*11).
  const double lit_tau[] = {0.5, 1.0, 3.0, 10.0, 100.0};
  const double lit_val[] = {0.63492063492063492, 0.45454545454545455,
                            0.19230769230769231, 0.045454545454545455,
                            9.0009000900090009e-4};
  for (int i = 0; i < 5; ++i) {
    const double v = cont_escape_fraction(lit_tau[i], ContEscape::smooth);
    check(rel(v, lit_val[i]) <= 1.0e-15, "smooth against the literal", v);
  }
  bool mono = true, in01 = true, above_step = true;
  double prev = 2.0;
  for (int i = 0; i <= 400; ++i) {
    const double t = std::pow(10.0, -4.0 + 0.025 * i);  // 1e-4 .. 1e6
    const double v = cont_escape_fraction(t, ContEscape::smooth);
    mono = mono && v < prev;
    in01 = in01 && v > 0.0 && v <= 1.0;
    if (t >= 1.83)
      above_step = above_step && v >= cont_escape_fraction(t, ContEscape::step);
    prev = v;
  }
  check(mono, "smooth decreasing on 1e-4 <= tau <= 1e6", 0.0);
  check(in01, "smooth in (0, 1]", 0.0);
  check(above_step, "smooth >= step for tau >= 1.83", 0.0);
  const double t7 = 1.0e7;
  const double lim = t7 * t7 * cont_escape_fraction(t7, ContEscape::smooth);
  check(std::abs(lim / 10.0 - 1.0) <= 1.2e-6, "tau^2 smooth -> 10 (tau = 1e7)", lim);
}

using M = arche::Nakauchi2019;
using Sp = M::Sp;

arche::ChemCell<M> make_cell(double nH, double T, double yH2, double ye) {
  arche::ChemCell<M> c;
  c.state.y.fill(0.0);
  c.state.y[Sp::H2] = yH2;
  c.state.y[Sp::e] = ye;
  c.state.y[Sp::Hp] = ye;
  c.state.y[Sp::H] = 1.0 - 2.0 * yH2 - ye;
  c.state.y[Sp::He] = 0.081888;
  c.state.y[Sp::D] = 2.527e-5;
  c.state.nH = nH;
  c.state.T_K = T;
  auto ec = arche::thermo::make_eos_composition<M>(c.state.y, arche::kMassPerHConstant);
  c.state.mu = arche::thermo::mean_molecular_weight(ec);
  c.state.gamma = arche::thermo::adiabatic_index(ec, T);
  return c;
}

// rho * lambda_J [g cm^-2] at (nH, T, mu), constant m_H (as the collapse app's column).
double column(double nH, double T, double mu) {
  using namespace arche::phys;
  const double rho = nH * arche::kMassPerHConstant * m_p;
  const double lJ = std::sqrt(M_PI * k_B * T / (G * mu * m_p * rho));
  return rho * lJ;
}

void check_continuum_at() {
  std::printf("[c] continuum_at\n");
  struct Pt { double nH, T, yH2, scale; };
  // The thick point at its own column; the second at a column scaled to tau ~ 0.5, 3.
  const Pt pts[] = {{1.0e16, 5000.0, 1.0e-3, 1.0},
                    {3.0e15, 3300.0, 5.0e-3, 0.5},
                    {3.0e15, 3300.0, 5.0e-3, 3.0}};
  for (const Pt& q : pts) {
    auto c = make_cell(q.nH, q.T, q.yH2, 1.0e-6);
    arche::ChemParams p{};
    p.T_rad = 57.0;
    p.cont_escape = ContEscape::step;
    // continuum_at alone holds the gas channel for the LTE table only (under the
    // default abundances_tau lines_at fills it from y).
    p.cont_emission = arche::ContEmission::lte_table;
    arche::ChemShielding sh{};
    sh.cnt_column = column(q.nH, q.T, c.state.mu);
    arche::integ::Radiative r0;
    arche::integ::continuum_at<M>(q.nH, q.T, p, sh, r0);
    if (q.scale != 1.0) sh.cnt_column *= q.scale / r0.tau;  // tau = scale
    arche::integ::Radiative rs, rm;
    arche::integ::continuum_at<M>(q.nH, q.T, p, sh, rs);
    arche::ChemParams pm = p;
    pm.cont_escape = ContEscape::smooth;
    arche::integ::continuum_at<M>(q.nH, q.T, pm, sh, rm);
    std::printf("     n_H = %.1e cm^-3, T = %.0f K, tau = %.4e, esc step %.4e smooth %.4e\n",
                q.nH, q.T, rs.tau, rs.esc, rm.esc);
    check(rs.tau == rm.tau, "same depth for both laws", rs.tau);
    check(rs.esc == cont_escape_fraction(rs.tau, ContEscape::step) &&
              rm.esc == cont_escape_fraction(rm.tau, ContEscape::smooth),
          "r.esc = cont_escape_fraction(r.tau, law)", rm.esc);
    check(rel(rm.cnt / rs.cnt, rm.esc / rs.esc) <= 1.0e-14,
          "r.cnt scales with r.esc", rm.cnt / rs.cnt);
  }
}

void check_full_step(const std::string& prim_h5, const std::string& metal_h5) {
  std::printf("[d] chem_full_step\n");
  auto tbl = arche::make_zero_metal_table(prim_h5);
  const double nH = 1.0e16, T = 5000.0;
  for (ContEscape law : {ContEscape::step, ContEscape::smooth}) {
    auto c = make_cell(nH, T, 1.0e-3, 1.0e-6);
    arche::ChemParams p{};
    p.T_rad = 57.0;
    p.cont_escape = law;
    arche::ChemShielding sh{};
    sh.cnt_column = column(nH, T, c.state.mu);
    auto r = arche::chem_full_step<M>(c, 1.0e2, p, sh, tbl);
    check(!r.solver_failed, law == ContEscape::step ? "step: step succeeds"
                                                    : "smooth: step succeeds",
          r.Lambda_cnt);
    check(rel(r.esc_cnt, cont_escape_fraction(r.tau_cnt, law)) <= 1.0e-14,
          "end esc_cnt = cont_escape_fraction(tau_cnt, law)", r.esc_cnt);
  }
  // The default (model_default) is smooth on this model: the same end state bit for bit.
  {
    auto run = [&](bool set_smooth) {
      auto c = make_cell(nH, T, 1.0e-3, 1.0e-6);
      arche::ChemParams p{};
      p.T_rad = 57.0;
      if (set_smooth) p.cont_escape = ContEscape::smooth;
      arche::ChemShielding sh{};
      sh.cnt_column = column(nH, T, c.state.mu);
      auto r = arche::chem_full_step<M>(c, 1.0e2, p, sh, tbl);
      return std::make_pair(c.state, r.Lambda_net);
    };
    const auto a = run(false), b = run(true);
    check(a.first.y == b.first.y && a.first.T_K == b.first.T_K && a.second == b.second,
          "default == smooth (end y, T, Lambda_net bit for bit)", a.second);
  }
  // The other solvers and the BDF2 integrator with smooth: the end-state escape
  // fraction follows the option (every path evaluates continuum_at with the same
  // ChemParams).
  {
    struct Path { const char* name; arche::ChemSolver s; arche::Integrator i; };
    const Path paths[] = {
        {"backward_euler_one_step_checked", arche::ChemSolver::backward_euler_one_step_checked,
         arche::Integrator::BackwardEuler},
        {"rosenbrock_rodas3", arche::ChemSolver::rosenbrock_rodas3, arche::Integrator::BackwardEuler},
        {"per_species_substep (backward_euler_adaptive above 1e14)", arche::ChemSolver::per_species_substep,
         arche::Integrator::BackwardEuler},
        {"backward_euler_adaptive + BDF2", arche::ChemSolver::backward_euler_adaptive,
         arche::Integrator::BackwardEulerBDF2}};
    for (const Path& q : paths) {
      auto c = make_cell(nH, T, 1.0e-3, 1.0e-6);
      arche::ChemParams p{};
      p.T_rad = 57.0;
      p.cont_escape = ContEscape::smooth;
      p.solver = q.s;
      p.integrator = q.i;
      arche::ChemShielding sh{};
      sh.cnt_column = column(nH, T, c.state.mu);
      auto r = arche::chem_full_step<M>(c, 1.0e2, p, sh, tbl);
      std::printf("     %s\n", q.name);
      check(!r.solver_failed &&
                rel(r.esc_cnt, cont_escape_fraction(r.tau_cnt, ContEscape::smooth)) <=
                    1.0e-14,
            "smooth: end esc_cnt = cont_escape_fraction(tau_cnt, smooth)", r.esc_cnt);
    }
  }
  {
    auto c = make_cell(nH, T, 1.0e-3, 1.0e-6);
    arche::ChemParams p{};
    p.T_rad = 57.0;
    p.cont_escape = static_cast<ContEscape>(5);
    arche::ChemShielding sh{};
    bool threw = false;
    try {
      (void)arche::chem_full_step<M>(c, 1.0e2, p, sh, tbl);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "cast value 5 throws std::invalid_argument", 0.0);
  }
  {
    using MG = arche::Nakauchi2021;
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table(metal_h5));
    std::array<double, MG::N_sp> y_end{};
    double L_end = 0.0, Tgr_end = 0.0;
    auto run = [&](ContEscape law, bool& threw) {
      auto cell = std::make_unique<arche::ChemCell<MG>>();
      cell->state.y.fill(0.0);
      // The wiring cell of grain_balance_option.cc (a little ionisation, so that the
      // charge row has something to act on).
      cell->state.nH = 1.0e11;
      cell->state.T_K = 600.0;
      cell->state.mu = 2.27;
      cell->state.y[MG::Sp::H] = 1.0e-3 - 1.0e-8;
      cell->state.y[MG::Sp::H2] = 0.4995;
      cell->state.y[MG::Sp::Hp] = 1.0e-8;
      cell->state.y[MG::Sp::e] = 1.0e-8;
      cell->state.y[MG::Sp::He] = 0.0833;
      arche::ChemParams p{};
      p.T_rad = 57.0;
      p.T_gr_K = 50.0;
      p.Z_metal = 1.0e-4;
      p.cont_escape = law;
      arche::ChemShielding sh{};
      threw = false;
      try {
        auto r = arche::chem_full_step<MG>(*cell, 1.0e3, p, sh, *mt);
        y_end = cell->state.y;
        L_end = r.Lambda_net;
        Tgr_end = r.T_gr_K;
        return !r.solver_failed;
      } catch (const std::invalid_argument&) {
        threw = true;
      }
      return false;
    };
    bool threw = false;
    const bool ok_step = run(ContEscape::step, threw);
    check(ok_step && !threw, "Nakauchi2021 runs with step", 0.0);
    const auto y_step = y_end;
    const double L_step = L_end, Tgr_step = Tgr_end;
    const bool ok_def = run(ContEscape::model_default, threw);
    check(ok_def && !threw && y_end == y_step && L_end == L_step && Tgr_end == Tgr_step,
          "Nakauchi2021 default (model_default) == step bit for bit (y, Lambda_net, T_gr)",
          L_end);
    (void)run(ContEscape::smooth, threw);
    check(threw, "Nakauchi2021 throws std::invalid_argument for smooth", 0.0);
  }
}

}  // namespace

int main() {
  try {
    check_laws();
    check_continuum_at();
    check_full_step("data/primordial.h5", "data/metal_grain.h5");
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_fail == 0 ? "PASS" : "FAIL", g_fail,
              g_fail == 1 ? "" : "s");
  return g_fail == 0 ? 0 : 1;
}
