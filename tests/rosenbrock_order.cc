// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// rosenbrock_order — CTest gate for the convergence order of ChemSolver::rosenbrock_rodas3 at
// high density, where the energy row of the Jacobian sets the order: the z = 20
// free-fall state at n_H = 3.0e17 cm^-3, T = 2656 K (backward_euler_adaptive at PRIM_DT_FACTOR = 2e-4).
// The interval 2e-2 t_ff is integrated as m = 2, 4, 8, 16 calls of chem_full_step of
// width 2e-2 t_ff / m, each one accepted Rosenbrock step (rtol = rtol_T = 1e-2, so the
// controller does not subdivide; the host's energy update e1 = e0 - dt Lambda_net between
// calls, no compression); the reference m = 128 also takes one step per call.  The error
// of ln T against it decreases monotonically in m; the error e_m of ln y(H2) changes sign
// between m = 8 and 16 on main as well (measured against m = 512; its size at m = 16, 4e-9
// to 4e-8, depends on where the zero falls, and the m = 128 reference carries 3-4e-9 of
// its own), so it is bounded instead: |e_m| <= |e_2| (2 / m)^2.5, and |e_16| <= 1e-6.  The least-squares slope in (ln m, ln |error|) over m = 2 to 16 (the fitted
// order) is at least 2.5 for both.  With a first-order energy row (forward difference of
// relative step 1e-7) the fitted orders are 1.1 and 1.2.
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

// Row of a free-fall prim_collapse run (backward_euler_adaptive), species in Sp order.
constexpr double kNH = 3.0013684516103584e+17, kT = 2655.762747614663,
                 kTff = 2573150.128220075;
constexpr Y kY = {0.097359383747751466, 0.45130885883824867, 4.6154903533557964e-10,
                  3.6762369605924287e-15, 5.886158681505369e-17, 9.9205002191515338e-14,
                  2.7185679994445236e-13, 0.081888000000000002, 2.0077558733000358e-31,
                  2.246016786806702e-24, 1.025329200712518e-18, 2.3714248461833725e-06,
                  2.289857515380991e-05, 8.8150398347392225e-20, 3.190258810908221e-21,
                  6.6267383047653315e-18, 3.2587961847392447e-12, 2.3246270401617125e-14,
                  4.6171712232898908e-10, 5.0068250698139842e-24, 8.3521586505795509e-16,
                  1.2614979381060611e-140, 0.0};

struct End {
  double T, H2;
  int steps;
  bool ok;
};

constexpr double kSpan = 2.0e-2;
End run(int m, const arche::ReactionTable<M::N_sp, M::N_react>& tbl) {
  arche::ChemCell<M> c;
  c.state.y = kY;
  c.state.nH = kNH;
  c.state.T_K = kT;
  auto ec = arche::thermo::make_eos_composition<M>(kY, arche::kMassPerHConstant);
  c.state.mu = arche::thermo::mean_molecular_weight(ec);
  c.state.gamma = arche::thermo::adiabatic_index(ec, kT);
  arche::ChemParams p{};
  p.T_rad = 57.225;
  p.solver = arche::ChemSolver::rosenbrock_rodas3;
  p.rtol = p.rtol_T = 1.0e-2;
  arche::ChemShielding sh{};
  End e{0.0, 0.0, 0, true};
  for (int k = 0; k < m; ++k) {
    // The host's energy update: e1 = e0 - dt Lambda_net, T from the EOS at the new y.
    const double dt = kSpan * kTff / m, mH = p.mass_factor_per_h_nucleus;
    const double e0 = arche::integ::eos_energy<M>(c.state.y, c.state.T_K, mH);
    auto rs = arche::chem_full_step<M>(c, dt, p, sh, tbl);
    c.state.T_K = arche::thermo::temperature_from_specific_internal_energy<M>(
        c.state.y, mH, e0 - dt * rs.Lambda_net);
    e.ok = e.ok && !rs.solver_failed && rs.status.ros_be_attempts == 0;
    e.steps += rs.status.accepted_substeps;
  }
  e.T = c.state.T_K;
  e.H2 = c.state.y[Sp::H2];
  return e;
}

}  // namespace

int main() {
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  const End ref = run(128, tbl);
  int failures = 0;
  if (!ref.ok || ref.steps != 128) {
    std::printf("FAIL: reference m = 128 needs %d accepted steps, ok = %d\n", ref.steps,
                int(ref.ok));
    ++failures;
  }
  double eT[4], eH2[4];
  const int ms[4] = {2, 4, 8, 16};
  for (int i = 0; i < 4; ++i) {
    const End e = run(ms[i], tbl);
    eT[i] = std::abs(std::log(e.T / ref.T));
    eH2[i] = std::abs(std::log(e.H2 / ref.H2));
    std::printf("m = %d: steps %d, |dlnT| %.3e, |dln y(H2)| %.3e\n", ms[i], e.steps,
                eT[i], eH2[i]);
    if (!e.ok || e.steps != ms[i]) {
      std::printf("FAIL: m = %d needs %d accepted steps, ok = %d\n", ms[i], e.steps,
                  int(e.ok));
      ++failures;
    }
  }
  // Least-squares slope of ln error against ln m, monotonic decrease of the ln T error,
  // and the bound on the ln y(H2) error.
  auto order = [&](const double* e) {
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (int i = 0; i < 4; ++i) {
      const double x = std::log(double(ms[i])), y = std::log(e[i]);
      sx += x;
      sy += y;
      sxx += x * x;
      sxy += x * y;
    }
    return -(4.0 * sxy - sx * sy) / (4.0 * sxx - sx * sx);
  };
  for (int i = 0; i < 3; ++i)
    if (!(eT[i + 1] < eT[i])) {
      std::printf("FAIL: ln T error does not decrease from m = %d to %d\n", ms[i],
                  ms[i + 1]);
      ++failures;
    }
  for (int i = 1; i < 4; ++i) {
    const double bound = eH2[0] * std::pow(double(ms[0]) / ms[i], 2.5);
    if (!(eH2[i] <= bound)) {
      std::printf("FAIL: m = %d: ln y(H2) error %.3e above |e_2| (2/m)^2.5 = %.3e\n", ms[i],
                  eH2[i], bound);
      ++failures;
    }
  }
  if (!(eH2[3] <= 1.0e-6)) {
    std::printf("FAIL: m = 16: ln y(H2) error %.3e above 1e-6\n", eH2[3]);
    ++failures;
  }
  const double pT = order(eT);
  const double pH2 = order(eH2);
  std::printf("%s fitted order ln T: %.2f\n", pT >= 2.5 ? "ok  " : "FAIL", pT);
  std::printf("%s fitted order ln y(H2): %.2f\n", pH2 >= 2.5 ? "ok  " : "FAIL", pH2);
  failures += int(!(pT >= 2.5)) + int(!(pH2 >= 2.5));
  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
