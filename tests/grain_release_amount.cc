// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_release_amount.cc — CTest gate for the amount the grain release moves
// from a locked metal X_s to its gas species X over a width h
// (apply_grain_release_amount, solve/grain_evaporation.h).
//
// The plan sets a constant rate r = X_s (1 - f_rel) / dt.  At complete evaporation
// (f_rel = 0) the product h r with h = dt can exceed X_s by a rounding error, and
// X_s - h r then comes out about -1e-39: a negative abundance that the Saha solve
// refuses.  The amount moved is min(h r, X_s), the same on both sides.
//
//   [a] 1200 states (20 X_s = 1e-8 ... 1e-3 per H nucleus x 20 dt = 1e5 ... 1e9 s x C, O, Mg),
//       complete evaporation, h = dt: X_s >= 0 after the move, the gas species
//       gains exactly what X_s loses (X_s + X changes by at most 1 ulp of the
//       sum), and in the cases where h r > X_s (counted; there must be some, or
//       the test does not discriminate) X_s == 0.
//   [b] partial release (f_rel = 0.5, h = dt / 3): the move is h r exactly,
//       X_s + X is conserved within 1 ulp.
//   [d] the minimum Gr_v is kept: a partial evaporation to a small positive V_end
//       (about 1e-17) from Gr_v = 1 over h = dt leaves Gr_v == V_end > 0 where the raw
//       update 1 + dt (V_end - 1) / dt rounds below V_end (0 would read as "not yet
//       set"), and a second plan_grain_release at a temperature with half that
//       volume is active with the first-order rate -ln(V2 / V_end) / dt.  A bound of
//       Gr_v at 0 instead of V_end fails this (the second plan is then inactive).
//   [c] the grain-volume tracer Gr_v: it follows y += h (V_end - Gr_v) / dt, and at
//       h = dt the product can round past Gr_v (Gr_v = 2.4028401174392468e-17,
//       dt = 6.205581989605461e19 s, V_end = 0 gave -3.08e-33).  Gr_v >= 0 after the
//       move, for complete and for partial evaporation, with every locked metal of
//       the model (C, O, Mg; Na, K where the model has them) >= 0 and conserved,
//       for Nakauchi2021 and Nakauchi2021_Minimal.
//   [e] a locked metal that arrives at the start of a Saha step slightly below 0
//       (the projection shares an element's repair among its carriers) is set to 0
//       by release_start, and its gas species is unchanged.
//
// Header-only and data-free.  Exit 0 when every check passes, 1 otherwise.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "core/species_index.h"
#include "model_traits.h"
#include "solve/grain_evaporation.h"

namespace {

int g_fail = 0;
long g_neg_unclamped = 0;  // states where the unclamped Gr_v update would be < 0

void check(bool ok, const char* what) {
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what);
  }
}

template <class Model>
std::array<double, Model::N_sp> make_state(double xs, double gv) {
  using Sp = typename Model::Sp;
  std::array<double, Model::N_sp> y{};
  y[Sp::Gr] = 1.0e-12;  // grains present
  y[Sp::Gr_v] = gv;     // relative volume reached so far
  y[Sp::C_s] = xs;
  y[Sp::O_s] = 1.7 * xs;
  y[Sp::Mg_s] = 0.3 * xs;
  y[Sp::C] = 1.0e-5;
  y[Sp::O] = 2.0e-5;
  y[Sp::Mg] = 3.0e-6;
  if constexpr (Model::grain_evaporation::has_na_k) {
    y[Sp::Na_s] = 0.2 * xs;
    y[Sp::K_s] = 0.1 * xs;
    y[Sp::Na] = 1.0e-7;
    y[Sp::K] = 1.0e-8;
  }
  return y;
}

// Runs the release over `dt` from `y` (T_gr, nH) and applies it as a whole step
// h = dt.  A plan with nothing to apply is skipped.
template <class Model>
void run_case(const char* name, double nH, double T_gr, double xs, double gv, double dt,
              long& n, long& bad_gv, long& bad_locked, long& bad_sum, long& n_partial,
              long& n_complete) {
  using Sp = typename Model::Sp;
  auto y = make_state<Model>(xs, gv);
  const arche::GrainRelease<Model> rel =
      arche::plan_grain_release<Model>(nH, T_gr, dt, arche::kMassPerHConstant, y);
  if (!rel.active) return;
  ++n;
  (rel.complete ? n_complete : n_partial) += 1;
  auto out = y;
  arche::apply_grain_release_amount<Model>(rel, dt, out);
  g_neg_unclamped += (y[Sp::Gr_v] + dt * rel.src[Sp::Gr_v] < 0.0);
  bad_gv += !(out[Sp::Gr_v] >= 0.0);
  std::vector<std::pair<int, int>> pairs = {
      {int(Sp::C_s), int(Sp::C)}, {int(Sp::O_s), int(Sp::O)}, {int(Sp::Mg_s), int(Sp::Mg)}};
  if constexpr (Model::grain_evaporation::has_na_k) {
    pairs.push_back({int(Sp::Na_s), int(Sp::Na)});
    pairs.push_back({int(Sp::K_s), int(Sp::K)});
  }
  for (const auto& pr : pairs) {
    bad_locked += !(out[pr.first] >= 0.0);
    const double sum_in = y[pr.first] + y[pr.second], sum_out = out[pr.first] + out[pr.second];
    bad_sum += std::abs(sum_out - sum_in) > 2.0 * std::ldexp(sum_in, -52);
  }
  (void)name;
}

template <class Model>
void sweep(const char* name) {
  const double nH = 1.0e18;  // [cm^-3]
  long n = 0, bad_gv = 0, bad_locked = 0, bad_sum = 0, n_partial = 0, n_complete = 0;
  const double gvs[] = {1.0, 1.0e-3, 2.4028401174392468e-17, 3.7e-30};
  for (double T_gr = 300.0; T_gr <= 5000.0; T_gr += 25.0)
    for (int ix = 0; ix < 6; ++ix)
      for (int id = 0; id < 12; ++id)
        for (double gv : gvs) {
          const double xs = 1.0e-8 * std::pow(10.0, 5.0 * ix / 5.0 + 1.0e-3 * ix);  // [1/H]
          const double dt = 1.0e5 * std::pow(10.0, 15.0 * id / 11.0 + 1.3e-3 * id);  // [s]
          run_case<Model>(name, nH, T_gr, xs, gv, dt, n, bad_gv, bad_locked, bad_sum,
                          n_partial, n_complete);
        }
  // A case that rounded below 0 before the bound: Gr_v = 2.4028401174392468e-17, dt = 6.205581989605461e19 s.
  run_case<Model>(name, nH, 5000.0, 1.0e-5, 2.4028401174392468e-17, 6.205581989605461e19, n,
                  bad_gv, bad_locked, bad_sum, n_partial, n_complete);
  std::printf("%s: %ld active plans (%ld partial, %ld complete); Gr_v < 0 after: %ld; "
              "locked < 0: %ld; pair sum not conserved: %ld\n",
              name, n, n_partial, n_complete, bad_gv, bad_locked, bad_sum);
  char buf[160];
  std::snprintf(buf, sizeof buf, "[c] %s: plans exist for partial and complete evaporation", name);
  check(n_partial > 0 && n_complete > 0, buf);
  std::snprintf(buf, sizeof buf, "[c] %s: Gr_v >= 0 after the move", name);
  check(bad_gv == 0, buf);
  std::snprintf(buf, sizeof buf, "[c] %s: every locked metal >= 0", name);
  check(bad_locked == 0, buf);
  std::snprintf(buf, sizeof buf, "[c] %s: locked + gas conserved within 2 ulp", name);
  check(bad_sum == 0, buf);
}

// Temperature [K] at which the relative grain volume V = vol_gr(rho, T) / vol_gr(rho, 0)
// equals `target` (V falls with T; bisection on log V).
double temperature_for_volume(double nH, double target) {
  const double rho = nH * (arche::kMassPerHConstant * arche::phys::m_p);
  const double v0 = arche::detail::vol_gr(rho, 0.0);
  double lo = 300.0, hi = 5000.0;
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (lo + hi);
    (arche::detail::vol_gr(rho, mid) / v0 > target ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

template <class Model>
void keep_minimum(const char* name) {
  using Sp = typename Model::Sp;
  const double nH = 1.0e18;  // [cm^-3]
  // V_end of order 1e-17 is below the resolution (1.1e-16) of 1 + dt (V_end - 1) / dt.
  const double T1 = temperature_for_volume(nH, 1.0e-17), T2 = temperature_for_volume(nH, 0.5e-17);
  const double rho = nH * (arche::kMassPerHConstant * arche::phys::m_p);
  const double V2 = arche::detail::vol_gr(rho, T2) / arche::detail::vol_gr(rho, 0.0);
  long n = 0, below = 0, bad_keep = 0, bad_second = 0;
  for (int id = 0; id < 60; ++id) {
    const double dt = 1.0e5 * std::pow(10.0, 14.0 * id / 59.0 + 1.1e-3 * id);  // [s]
    auto y = make_state<Model>(1.0e-5, 1.0);
    const arche::GrainRelease<Model> r1 = arche::plan_grain_release<Model>(nH, T1, dt,
                                                                       arche::kMassPerHConstant, y);
    if (!(r1.active && !r1.complete && r1.V_end > 0.0)) { ++bad_keep; continue; }
    ++n;
    const double raw = y[Sp::Gr_v] + dt * r1.src[Sp::Gr_v];  // before the bound
    below += (raw < r1.V_end);
    auto out = y;
    arche::apply_grain_release_amount<Model>(r1, dt, out);
    bad_keep += !(out[Sp::Gr_v] >= r1.V_end && out[Sp::Gr_v] > 0.0);
    if (raw < r1.V_end) bad_keep += (out[Sp::Gr_v] != r1.V_end);
    // The second call sees the kept minimum: f_all = V2 / Gr_v < 1, so the grains decay.
    const arche::GrainRelease<Model> r2 = arche::plan_grain_release<Model>(nH, T2, dt,
                                                                       arche::kMassPerHConstant, out);
    const double f = std::min(V2 / out[Sp::Gr_v], 1.0);
    bad_second += !(r2.active && f < 1.0 &&
                    std::abs(r2.k * dt + std::log(f)) <= 1.0e-12 * std::abs(std::log(f)));
  }
  std::printf("%s: %ld partial plans; raw Gr_v update below V_end in %ld; kept minimum wrong: %ld; "
              "second plan wrong: %ld\n", name, n, below, bad_keep, bad_second);
  char buf[200];
  std::snprintf(buf, sizeof buf, "[d] %s: some updates fall below V_end (the test discriminates)", name);
  check(below > 0, buf);
  std::snprintf(buf, sizeof buf, "[d] %s: Gr_v == V_end > 0 where the raw update falls below it", name);
  check(bad_keep == 0, buf);
  std::snprintf(buf, sizeof buf, "[d] %s: the second plan is active with the rate from the kept minimum", name);
  check(bad_second == 0, buf);
}

}  // namespace

int main() {
  using Model = arche::Nakauchi2021;
  using Sp = Model::Sp;
  using St = std::array<double, Model::N_sp>;
  const int pairs[3][2] = {{Sp::C_s, Sp::C}, {Sp::O_s, Sp::O}, {Sp::Mg_s, Sp::Mg}};
  const double nH = 1.0e18;     // [cm^-3]
  const double T_gone = 5.0e3;  // [K], above the vaporization of every constituent

  long n = 0, exceeded = 0, bad_sign = 0, bad_sum = 0, bad_zero = 0;
  for (int ix = 0; ix < 20; ++ix) {
    const double xs = 1.0e-8 * std::pow(10.0, 5.0 * ix / 19.0 + 1.0e-3 * ix);  // [1/H]
    for (int id = 0; id < 20; ++id) {
      const double dt = 1.0e5 * std::pow(10.0, 4.0 * id / 19.0 + 1.3e-3 * id);  // [s]
      St y = make_state<Model>(xs, 1.0);
      const arche::GrainRelease<Model> rel =
          arche::plan_grain_release<Model>(nH, T_gone, dt, arche::kMassPerHConstant, y);
      check(rel.complete, "complete evaporation planned at T_gr = 5000 K");
      for (const auto& pr : pairs) {
        const double x_in = y[pr[0]], g_in = y[pr[1]];
        St out = y;
        arche::apply_grain_release_amount<Model>(rel, dt, out);
        ++n;
        const bool over = dt * rel.src[pr[1]] > x_in;
        exceeded += over;
        bad_sign += !(out[pr[0]] >= 0.0);
        bad_zero += over && out[pr[0]] != 0.0;
        const double sum_in = x_in + g_in, sum_out = out[pr[0]] + out[pr[1]];
        bad_sum += std::abs(sum_out - sum_in) > 2.0 * std::ldexp(sum_in, -52);
      }
    }
  }
  std::printf("states %ld, h r > X_s in %ld, X_s < 0 in %ld, sum not conserved in %ld, "
              "X_s != 0 after h r > X_s in %ld\n",
              n, exceeded, bad_sign, bad_sum, bad_zero);
  check(exceeded > 0, "[a] some states have h r > X_s (the test discriminates)");
  check(bad_sign == 0, "[a] X_s >= 0 after the move");
  check(bad_sum == 0, "[a] X_s + X conserved within 2 ulp");
  check(bad_zero == 0, "[a] X_s == 0 where h r > X_s");

  // [b] partial release.
  {
    St y = make_state<Model>(1.0e-4, 1.0);
    const double dt = 3.0e7;  // [s]
    arche::GrainRelease<Model> rel{};
    rel.active = true;
    const double r = 0.5 * y[Sp::C_s] / dt;  // f_rel = 0.5
    rel.src[Sp::C] = r;
    rel.src[Sp::C_s] = -r;
    St out = y;
    arche::apply_grain_release_amount<Model>(rel, dt / 3.0, out);
    const double t = (dt / 3.0) * r;
    check(out[Sp::C_s] == y[Sp::C_s] - t && out[Sp::C] == y[Sp::C] + t,
          "[b] partial release moves h r exactly");
  }

  // [e] a reservoir that arrives slightly negative is brought to 0 by release_start,
  // and the amount moved to the gas stays 0.
  {
    St y = make_state<Model>(1.0e-4, 1.0);
    y[Sp::C_s] = -1.0e-20;
    arche::GrainRelease<Model> rel{};
    rel.active = true;
    const double dt = 3.0e7;  // [s]
    rel.src[Sp::C] = 1.0e-30;
    rel.src[Sp::C_s] = -1.0e-30;
    St out = y;
    arche::grain_evap::release_start<Model>(rel, dt, out);
    check(out[Sp::C_s] == 0.0 && out[Sp::C] == y[Sp::C],
          "[e] negative reservoir arrives at 0, gas unchanged");
  }

  // [c]
  sweep<arche::Nakauchi2021>("Nakauchi2021");
  sweep<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal");
  keep_minimum<arche::Nakauchi2021>("Nakauchi2021");
  keep_minimum<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal");
  std::printf("states where the unclamped Gr_v update is < 0 (all models): %ld\n", g_neg_unclamped);
  check(g_neg_unclamped > 0, "[c] some states have an unclamped Gr_v < 0 (the test discriminates)");

  std::printf("grain_release_amount: %s (%d failure%s)\n", g_fail == 0 ? "PASS" : "FAIL",
              g_fail, g_fail == 1 ? "" : "s");
  return g_fail == 0 ? 0 : 1;
}
