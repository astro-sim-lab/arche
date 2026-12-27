// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// coupled_step_stall.cc — CTest gate for the coupled backward-Euler Newton
// (integ::coupled_step, solve/integrator.h) at the last-monolayer kink of the water-ice
// coverage, where an iterate can look converged without being a root.
//
// Stall: no damped update reduces the residual, and the full correction at the unmoved
// iterate has weighted RMS full_w with kNewtonKappa (0.1) < full_w <= 1.  Such an
// iterate is not a root.  If it were accepted, the full and the half steps of the error control would
// return the same unmoved point, the error estimate would be exactly 0, and the step
// would grow instead of shrinking; at the last-monolayer kink of the water-ice
// coverage the collapse runs then cycle until the attempt limit (solver_failed).
//
// State: ice_evaporation_state.inc (metal_grain, Z = 1 Z_sun, f_ret = 10, n_H =
// 6.013e13 cm^-3, T_out = 162.847 K, H2O(gr) = 4.618e-6 per H nucleus), start
// temperatures T0 = T_out + dT higher, where the ice evaporates within the step down
// to its last monolayer: n[H2O(gr)] = n_s, the kink of the coverage
// f_ice = min(1, n[H2O(gr)] / n_s). The site density follows the grains,
// n_s / n_H = 4.444e-6 V / V_0, which is 3.44e-6 at the stalled iterates
// (T_gr = 165.6 K, V / V_0 = 0.774).
// The checks use tolerances kTolScale = 10 times the ChemParams defaults (rtol =
// rtol_T = 1e-3, atol = 1e-13). The tolerances scale full_w and leave these stalled
// iterates unchanged: at the defaults the same states stall after the same Newton
// iterations with full_w 10 times larger (4.0 to 4.9), outside the range of [s].
//
// Crossing: a correction within the tolerance goes from one side of the kink to the
// other. With the matrix of the first side it looks short, but the slope of the
// desorption rate differs on the other side, where the iterate is not a root.
//
//   [s] at three stalled states (dT, h) = (2.745 K, 2e5 s), (2.750 K, 2e5 s),
//       (2.755 K, 2e5 s) and two crossing states (2.75 K, 7e4 s), (2.75 K, 8.5e4 s),
//       coupled_step called without a guess does not report the step as solved, and
//       its reason is SolveFailure::line_search. At the crossing states a solve that
//       ignores the kink ends after 3 iterations at H2O(gr) = 3.440e-6, where the
//       correction with the matrix of that point is 1.9 and 2.5 times kNewtonKappa and
//       the residual of H2O(gr) is 21% and 33% of its abundance. With tolerances 0.1
//       times the defaults or tighter it finds no root there either.
//   [b] at the same states, be_step returns what fixed_T_step returns (be_step falls
//       back to it when coupled_step fails): the same ok flag and, when solved, the
//       same (y, T).  A be_step that returns the stalled iterate fails this check.
//   [c] at two neighbouring states that converge, (2.75 K, 6e3 s) and
//       (2.75 K, 1.7e4 s), coupled_step reports the step as solved in at most 3
//       Newton iterations: the rules refuse only iterates that are not roots. There
//       H2O(gr) agrees to 1e-8 with a solve at tolerances 1e4 times smaller.
// To locate these states, scan dT and h with an instrumented line search that
// records full_w at a stall. Each stalled state enters the target branch once, after
// 18 to 22 iterations. With kTolScale at dT = 2.745 to 2.77 K, 95% to 99.6% of
// the points of a scan with 0.77% steps in h stall in the target branch, from just
// above the longest convergent step (9.5e4 s at dT = 2.75 K) to 3e6 s. Within
// +/-0.3% in h of each fixture, 61 of 61 points stalled the same way
// (GCC 11.4, -O3, -ffp-contract=off). At the default tolerances, a scan of 1.8e5
// states (dT = 0 to 20 K, h = 10 to 1e8 s) found no stall with full_w <= 1 (the
// smallest was 2.70).
// If these fixtures converge after a change to Newton or the chemistry, locate
// new states in the target band with the same scan to restore the regression check.
// A rule that accepts a stalled iterate with full_w <= 1 returns the state at the
// last monolayer from coupled_step and be_step and fails [s] and [b]. At these
// states fixed_T_step finds no temperature bracket either, so be_step fails and
// the caller shortens the step.
//
// Exit 0 when every check passes, 1 otherwise.  Reads data/metal_grain.h5
// (METAL_CHEM_TABLE).
// Usage: coupled_step_stall [--out DIR]  (default: no file; DIR/coupled_step_stall.tsv
// gets one row per state)

#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>

#include "models/metal_grain/traits.h"
#include "solve/chemistry.h"

#ifndef METAL_CHEM_TABLE
#error "METAL_CHEM_TABLE must name data/metal_grain.h5"
#endif

namespace {

int g_fail = 0;
int g_total = 0;

void check(bool ok, const std::string& what) {
  ++g_total;
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what.c_str());
  }
}

#include "ice_evaporation_state.inc"

struct Case {
  double dT;     // T0 - T_out [K]
  double h;      // step [s]
  bool refuse;   // [s]/[b] state (stalled or crossing); otherwise a [c] state
};

constexpr Case kCases[] = {
    {2.745, 2.0e5, true},  {2.750, 2.0e5, true},  {2.755, 2.0e5, true},
    {2.750, 7.0e4, true},  {2.750, 8.5e4, true},
    {2.750, 6.0e3, false}, {2.750, 1.7e4, false},
};

constexpr int kControlNewton = 3;  // [c]: largest Newton count of a converging state
constexpr double kTolScale = 10.0;  // tolerances relative to the ChemParams defaults

}  // namespace

int main(int argc, char** argv) {
  const char* out = nullptr;
  for (int k = 1; k < argc; ++k) {
    if (std::strcmp(argv[k], "--out") == 0 && k + 1 < argc) {
      out = argv[++k];
    } else {
      std::fprintf(stderr, "usage: coupled_step_stall [--out DIR]\n");
      return 2;
    }
  }
  namespace ig = arche::integ;
  const arche::MetalGrainTable tbl = arche::make_metal_grain_table(METAL_CHEM_TABLE);
  const Abundances y0 = abundances();
  const arche::ChemShielding s = shielding(y0, kTout);
  arche::ChemParams p{};
  p.T_rad = kTrad;
  p.Z_metal = kZ;
  p.zeta = s.zeta;
  p.T_gr_K = kTout;  // seed of the grain-temperature solve
  ig::Radiative r0;
  ig::continuum_at<Model>(kNH, kTout, p, s, r0);
  p.T_gr_K = r0.T_gr;
  const ig::Tolerance tol{kTolScale * p.rtol, kTolScale * p.atol,
                          kTolScale * p.rtol_T};
  const ig::EscOf<Model> es = arche::ChemCell<Model>{}.es;

  std::FILE* tsv = nullptr;
  if (out) {
    std::error_code ec;
    std::filesystem::create_directories(out, ec);
    const std::string path = std::string(out) + "/coupled_step_stall.tsv";
    tsv = std::fopen(path.c_str(), "w");
    if (tsv)
      std::fprintf(tsv,
                   "T0_K\th_s\trefuse\tcoupled_ok\tcoupled_reason\tcoupled_newton\t"
                   "be_ok\tbe_reason\tfixed_T_ok\tbe_H2O_gr\n");
  }
  int refused = 0, controls = 0;
  for (const Case& q : kCases) {
    const double T0 = kTout + q.dT, h = q.h;
    const auto a = ig::coupled_step<Model>(kNH, y0, T0, h, p, s, es, tbl, tol);
    char what[200];
    int be_ok = -1, be_reason = -1, ft_ok = -1;
    double be_ice = NAN;
    if (q.refuse) {
      std::snprintf(what, sizeof what,
                    "[s] T0 = %.3f K, h = %.6g s: coupled_step refuses the "
                    "iterate (ok %d, reason %d, line_search = %d)",
                    T0, h, int(a.ok), int(a.reason), int(arche::SolveFailure::line_search));
      const bool ok_s = !a.ok && a.reason == arche::SolveFailure::line_search;
      refused += int(ok_s);
      check(ok_s, what);
      const auto b = ig::be_step<Model>(kNH, y0, T0, h, p, s, es, tbl, tol);
      const auto f = ig::fixed_T_step<Model>(kNH, y0, T0, h, p, s, es, tbl, tol);
      bool same = b.ok == f.ok;
      if (same && b.ok) same = b.T == f.T && b.y == f.y;
      be_ok = int(b.ok);
      be_reason = int(b.reason);
      ft_ok = int(f.ok);
      if (b.ok) be_ice = b.y[Sp::H2O_p];
      std::snprintf(what, sizeof what,
                    "[b] T0 = %.3f K, h = %.6g s: be_step returns fixed_T_step's "
                    "outcome (be_step ok %d, fixed_T_step ok %d)",
                    T0, h, int(b.ok), int(f.ok));
      check(same, what);
    } else {
      std::snprintf(what, sizeof what,
                    "[c] T0 = %.3f K, h = %.6g s: coupled_step solves the step in "
                    "<= %d Newton iterations (ok %d, newton %d)",
                    T0, h, kControlNewton, int(a.ok), a.newton);
      const bool ok_c = a.ok && a.newton <= kControlNewton;
      controls += int(ok_c);
      check(ok_c, what);
    }
    if (tsv)
      std::fprintf(tsv, "%.6f\t%.6f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.10e\n", T0, h,
                   int(q.refuse), int(a.ok), int(a.reason), a.newton, be_ok, be_reason,
                   ft_ok, be_ice);
  }
  if (tsv) std::fclose(tsv);
  std::printf("coupled_step_stall: %d of 5 states without a root refused, %d of 2 "
              "controls solved\n",
              refused, controls);
  std::printf("coupled_step_stall: %d/%d checks passed\n", g_total - g_fail, g_total);
  return g_fail == 0 ? 0 : 1;
}
