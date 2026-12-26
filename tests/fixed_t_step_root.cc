// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// fixed_t_step_root.cc — CTest gate for the fixed-temperature fallback of the
// backward-Euler step (integ::fixed_T_step, solve/integrator.h): a step it reports as
// solved is a backward-Euler root.  The fallback solves the species at fixed trial
// temperatures (species_at_T, a Newton iteration on y) and the energy equation as a
// bracketed root in T.  A species solve that stops before its correction is inside the
// tolerance returns a composition that is not the step's solution, and the step still
// reports success; the collapse runs pass it on, since nothing downstream checks it.
//
// State: metal_grain (Nakauchi2021), Z = 1 Z_sun, z = 0 (T_rad = 2.725 K), zeta0 = 0,
// one row of a one-zone collapse (metal_collapse, f_ret = 10): n_H = 6.013e13 cm^-3,
// T_out = 162.847 K, water ice H2O(gr) = 4.618e-6 per H nucleus, just below the
// temperature at which it evaporates (the run's next output row, at 163.44 K, has
// 4.1e-8).  Shielding inputs as metal_collapse builds them (ice_evaporation_state.inc).
//
//   For T0 = T_out + {0, 0.6, 2.0} K (at the two higher ones the ice evaporates within
//   the step) and h = {1e-4, 1e-3, 1e-2, 0.1, 1, 10} x 1e-3 t_ff:
//   [r] every step fixed_T_step reports as solved is a root of the species equations at
//       its end temperature: one more Newton correction there (the species Jacobian at
//       fixed T) has weighted RMS <= 1 (atol + rtol |y| weights of the call; a converged
//       species solve leaves it at most kNewtonKappa = 0.1).  A step it does not solve
//       is not checked: the call's error control shortens it.
//   [n] at least one solved step moves H2O(gr) by more than 1 %, so that [r] sees a
//       nonlinear solve and not only the start state.
// The species solve stopped after one Newton iteration reports all 18 steps as solved;
// 9 of them are not roots: at T0 = T_out + 0.6 K for h >= 1.8e3 s (next correction
// 10 to 37) and at T_out + 2.0 K for h >= 1.8e2 s (20 to 300).  The solve as it is
// declines exactly those 9 (50 iterations without convergence) and solves the other
// 9, whose next correction is at most 3.8e-12.  [n] rests on one step (T_out + 0.6 K,
// h = 1.8e2 s, H2O(gr) -1.3 %).
//
// Exit 0 when every check passes, 1 otherwise.  Reads data/metal_grain.h5
// (METAL_CHEM_TABLE).
// Usage: fixed_t_step_root [--out DIR]  (default: no file; DIR/fixed_t_step_root.tsv
// gets one row per step)

#include <algorithm>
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

// Weighted RMS of one Newton correction of the species equations
// F_i = y_i - y0_i - h r_i(y, T) at (y, T), T fixed.
double next_correction(const arche::MetalGrainTable& tbl, const Abundances& y0,
                       double T0, double h, const arche::ChemParams& p,
                       const arche::ChemShielding& s,
                       const arche::integ::EscOf<Model>& es,
                       const arche::integ::Tolerance& tol, const Abundances& y,
                       double T) {
  namespace ig = arche::integ;
  ig::Context<Model> c;
  if (!ig::make_context<Model>(kNH, y0, T0, h, p, s, tbl, es, nullptr, c))
    return INFINITY;
  ig::Eval<Model> ev;
  ig::evaluate<Model>(c, y, T, &ev);
  ig::ensure_jacobian<Model>(c, y, T, ev);
  std::array<double, kN * kN> A{};
  for (int i = 0; i < kN; ++i)
    for (int j = 0; j < kN; ++j)
      A[i * kN + j] = (i == j ? 1.0 : 0.0) - h * ev.J[i * kN + j];
  ig::DenseLU<kN> lu;
  if (!lu.factor(A)) return INFINITY;
  std::array<double, kN> d{};
  for (int i = 0; i < kN; ++i) d[i] = -ev.F[i];
  lu.solve(d);
  Abundances y1{};
  for (int i = 0; i < kN; ++i) y1[i] = y[i] + d[i];
  return ig::weighted_rms<kN>(y, T, y1, T, tol);
}

}  // namespace

int main(int argc, char** argv) {
  const char* out = nullptr;
  for (int k = 1; k < argc; ++k) {
    if (std::strcmp(argv[k], "--out") == 0 && k + 1 < argc) {
      out = argv[++k];
    } else {
      std::fprintf(stderr, "usage: fixed_t_step_root [--out DIR]\n");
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
  const ig::Tolerance tol{p.rtol, p.atol, p.rtol_T};
  const ig::EscOf<Model> es = arche::ChemCell<Model>{}.es;
  const double dt = 1.0e-3 * kTff;

  std::FILE* tsv = nullptr;
  if (out) {
    std::error_code ec;
    std::filesystem::create_directories(out, ec);
    const std::string path = std::string(out) + "/fixed_t_step_root.tsv";
    tsv = std::fopen(path.c_str(), "w");
    if (tsv)
      std::fprintf(tsv, "T0_K\th_s\tsolved\tT_end_K\tH2O_gr\tnext_correction\n");
  }
  int solved = 0, nonlinear = 0;
  double worst = 0.0;
  for (double dT : {0.0, 0.6, 2.0}) {
    for (double f : {1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0}) {
      const double T0 = kTout + dT, h = f * dt;
      const auto st = ig::fixed_T_step<Model>(kNH, y0, T0, h, p, s, es, tbl, tol);
      double w = NAN;
      if (st.ok) {
        ++solved;
        w = next_correction(tbl, y0, T0, h, p, s, es, tol, st.y, st.T);
        worst = std::max(worst, w);
        if (std::abs(st.y[Sp::H2O_p] - y0[Sp::H2O_p]) > 1.0e-2 * y0[Sp::H2O_p])
          ++nonlinear;
        char what[160];
        std::snprintf(what, sizeof what,
                      "[r] T0 = %.3f K, h = %.3g s: next correction %.3e <= 1", T0,
                      h, w);
        check(w <= 1.0, what);
      }
      if (tsv)
        std::fprintf(tsv, "%.6f\t%.6e\t%d\t%.6f\t%.6e\t%.6e\n", T0, h, int(st.ok),
                     st.ok ? st.T : NAN, st.ok ? st.y[Sp::H2O_p] : NAN, w);
    }
  }
  if (tsv) std::fclose(tsv);
  check(nonlinear >= 1, "[n] a solved step moves H2O(gr) by more than 1 %");
  std::printf("fixed_t_step_root: %d steps solved, %d move H2O(gr) by > 1 %%, "
              "largest next correction %.3e\n",
              solved, nonlinear, worst);
  std::printf("fixed_t_step_root: %d/%d checks passed\n", g_total - g_fail, g_total);
  return g_fail == 0 ? 0 : 1;
}
