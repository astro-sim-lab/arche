// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// rosenbrock_jump_stall — CTest regression for ChemSolver::rosenbrock_rodas3 at a jump of the rate
// function (solve/chemistry.h, kRosStallUlps, kRosStallCycles).  The state is the input of
// the call at which the one-zone fast-compression track (f_ret = 0.35 below n_H = 1e9
// cm^-3, 0.1 above; z = 20, PRIM_MASS_PER_H=composition, PRIM_DT_FACTOR = 0.002,
// before the fallback) failed: n_H = 5.049e11 cm^-3, T = 4825.5 K, dt = 3.97e5 s.  Within the
// call T falls to 4822.05 K, where log10 R = -5 and the gas opacity of kinetics/rates.h
// jumps from 6.2e-5 cm^2 g^-1 (below) to 0 (above); below it the continuum cooling
// (7.6e6 erg g^-1 s^-1) and the photo channels act.  Without the fallback the rosenbrock
// steps stall there (accepted 5.2e-7 s with T unchanged, refused 9.1e-7 and 2.6e-6 s by the
// error estimate) until interval_budget (1e5 attempts, 66665 rejections).
// Checks:
//   [a] default tolerances: the call succeeds and falls back to backward_euler_adaptive's pair
//       (ros_be_attempts > 0).  The stall needs the state within ~1 ulp of ln T of the
//       jump (gcc 11.4, -O3 -march=native: it is).  If another compiler or libm fails only
//       this check, the input no longer reaches the jump that closely: the test then does
//       not exercise the fallback, and the input has to be dumped again on that build.
//   [b] the same call: Lambda_net to 5e-5 and the end y(e), y(H-), y(H2) to 2e-2 of
//       backward_euler_adaptive at rtol = rtol_T = 1e-6 (relative; gcc 11.4: 1.4e-5 and 3.3e-3).
//       chem_full_step returns the input T; the host applies Lambda_net.
//   [c] rtol = rtol_T = 1e-6 (a setting that failed on the track): succeeds,
//       Lambda_net to 2e-5, y to 3e-3 (gcc 11.4: 6.2e-6 and 2.0e-5).  From this input,
//       without the step hint of the track, it does not stall.
//   [d] at the 3e12 cm^-3 free-fall state of rosenbrock_gate no fallback is taken.
// Abundances are per H nucleus.  Reads data/primordial.h5.
#include <array>
#include <cmath>
#include <cstdio>

#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "thermo/eos.h"

using M = arche::Nakauchi2019;
using Sp = M::Sp;
using Y = std::array<double, M::N_sp>;

namespace {

// Input of the failing call (DUMP of collapse_primordial at the pin, %.17g), species in Sp
// order.  T is the dumped 4825.5158053204896 K times (1 + 4.4e-6): with the three-body HD
// formation equal to row 19 (row 50 reverse) and the species masses in atomic mass units
// the dumped T no longer stalls.  On a grid of T x (1 + 5e-8 i), 95 of the 121 inputs with
// |i| <= 60 stall at the jump, as do all of the longest run, 67 <= i <= 93; i = 88 is the
// middle of three neighbours there whose [c] Lambda_net is within 6.8e-6 (gcc 11.4, -O3;
// 4 of the 27 exceed the bound of [c]).
constexpr double kNH = 504929169947.98059, kT = 4825.5370375900329,  // dump T x (1 + 4.4e-6)
                 kDt = 397167.62673371984;
constexpr Y kY = {0.9999975203501511,     2.3513604699001874e-08, 2.4331399583904106e-06,
                  2.4326177421289531e-06, 3.2200898644022728e-13, 5.5000093292124807e-18,
                  3.0442614240345326e-12, 0.081887999999996908,   2.8414189715785785e-18,
                  6.1911490523904695e-72, 3.0856103884622028e-15, 2.5269937839507044e-05,
                  1.2059191587437693e-12, 6.0954484961631942e-11, 8.6832200689077192e-18,
                  8.0151664239083545e-17, 1.0189935469082952e-12, 3.0720719330824292e-21,
                  4.6398100643327029e-10, 3.9624969143338935e-23, 1.6709737794869228e-20,
                  1.0128610059579561e-90, 1.9821917257384644e-218};

arche::ChemShielding shielding() {
  arche::ChemShielding sh{};
  sh.Nc_H = 5.364383321597145e+26;
  sh.Nc_H2 = 8.9191834251790479e+18;
  sh.Nc_HD = 373489544014327.88;
  sh.cnt_column = 4138.9716621397347;  // rho lambda_J [g cm^-2]
  return sh;
}

arche::ChemCell<M> make_cell(double nH, double T, const Y& y) {
  arche::ChemCell<M> c;
  c.state.y = y;
  c.state.nH = nH;
  c.state.T_K = T;
  auto ec = arche::thermo::make_eos_composition<M>(y, arche::kMassPerHConstant);
  c.state.mu = arche::thermo::mean_molecular_weight(ec);
  c.state.gamma = arche::thermo::adiabatic_index(ec, T);
  return c;
}

}  // namespace

int main() {
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  int failures = 0;
  auto check = [&](bool ok, const char* what, double v) {
    std::printf("%s %s (%.3e)\n", ok ? "ok  " : "FAIL", what, v);
    if (!ok) ++failures;
  };
  arche::ChemParams p{};
  p.T_rad = 57.225;  // z = 20
  p.mass_per_h = arche::MassPerH::Composition;
  p.cont_escape = arche::ContEscape::step;  // the law of the failing run (default then)
  // The jump is that of the LTE table at log10 R = -5 (the default then); the means at
  // the abundances (abundances_tau) are continuous there.
  p.cont_emission = arche::ContEmission::lte_table;
  const arche::ChemShielding sh = shielding();

  arche::ChemParams pref = p;
  pref.rtol = pref.rtol_T = 1.0e-6;
  auto cref = make_cell(kNH, kT, kY);
  const auto rref = arche::chem_full_step<M>(cref, kDt, pref, sh, tbl);
  check(!rref.solver_failed, "backward_euler_adaptive 1e-6 succeeds", 0.0);
  std::printf("      backward_euler_adaptive 1e-6: Lambda_net %.6e erg g^-1 s^-1, y(e) %.4e, y(H-) %.4e\n",
              rref.Lambda_net, cref.state.y[Sp::e], cref.state.y[Sp::Hm]);

  auto compare = [&](const char* tag, const arche::ChemParams& q, double tol_L,
                     double tol_y, bool needs_fallback) {
    auto c = make_cell(kNH, kT, kY);
    const auto r = arche::chem_full_step<M>(c, kDt, q, sh, tbl);
    std::printf("[%s] failed %d, accepted %d, rejected %d, ros_be_attempts %d\n", tag,
                int(r.solver_failed), r.status.accepted_substeps,
                r.status.rejected_substeps, r.status.ros_be_attempts);
    check(!r.solver_failed, "rosenbrock succeeds", 0.0);
    if (r.solver_failed) return;
    if (needs_fallback)
      check(r.status.ros_be_attempts > 0, "[a] backward_euler_adaptive fallback taken",
            r.status.ros_be_attempts);
    std::printf("      rosenbrock: Lambda_net %.6e erg g^-1 s^-1, y(e) %.4e, y(H-) %.4e\n",
                r.Lambda_net, c.state.y[Sp::e], c.state.y[Sp::Hm]);
    const double dL = std::abs(r.Lambda_net / rref.Lambda_net - 1.0);
    check(dL <= tol_L, "Lambda_net vs backward_euler_adaptive 1e-6", dL);
    for (const int i : {int(Sp::e), int(Sp::Hm), int(Sp::H2)}) {
      const double d = std::abs(c.state.y[i] / cref.state.y[i] - 1.0);
      check(d <= tol_y, "y (e, H-, H2) vs backward_euler_adaptive 1e-6", d);
    }
  };
  arche::ChemParams q = p;
  q.solver = arche::ChemSolver::rosenbrock_rodas3;
  compare("a/b default tolerances", q, 5.0e-5, 2.0e-2, true);
  q.rtol = q.rtol_T = 1.0e-6;
  compare("c rtol 1e-6", q, 2.0e-5, 3.0e-3, false);

  // [d] No fallback away from a jump: the 3e12 cm^-3 state of rosenbrock_gate.
  {
    const Y y = {5.500901e-02, 4.724835e-01, 2.650877e-11, 1.477547e-26, 8.962454e-31,
                 7.480290e-25, 1.418554e-17, 8.188800e-02, 4.075089e-32, 1.540982e-23,
                 1.772096e-33, 1.230241e-06, 2.403976e-05, 3.220762e-31, 4.473763e-35,
                 3.430654e-22, 4.384865e-10, 4.681796e-15, 2.650878e-11, 2.058266e-24,
                 7.871774e-23, 6.503820e-250, 0.0};
    arche::ChemParams pd{};
    pd.T_rad = 57.225;
    pd.solver = arche::ChemSolver::rosenbrock_rodas3;
    pd.cont_emission = arche::ContEmission::lte_table;
    auto c = make_cell(3004147456325.3735, 1511.6560216257337, y);
    const auto r =
        arche::chem_full_step<M>(c, 0.02 * 813325069.84752607, pd, arche::ChemShielding{}, tbl);
    std::printf("[d] failed %d, ros_be_attempts %d\n", int(r.solver_failed),
                r.status.ros_be_attempts);
    check(!r.solver_failed && r.status.ros_be_attempts == 0, "[d] no fallback",
          r.status.ros_be_attempts);
  }
  std::printf("%s (%d failure%s)\n", failures ? "FAILED" : "PASSED", failures,
              failures == 1 ? "" : "s");
  return failures ? 1 : 0;
}
