// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_release_start.cc — CTest gate for the start of the grain evaporation
// (plan_grain_release, solve/grain_evaporation.h; chem_full_step): a cell whose
// grain-volume tracer Gr_v is not yet set (0), and positive grains that evaporate
// with less neutral K than their charge.
//
// T_rel = 0.975 T_pyr(rho) is the onset of the release, V(T) = vol_gr(rho, T) /
// vol_gr(rho, 0).  The state is that of a metal_grain collapse (Z = 1 Z_sun) at
// n_H = 7.54e14 cm^-3, T = 1004 K, species above 1e-14 per H nucleus, the electrons
// from neutrality; T_pyr = 1289 K, T_ol = 1357 K there.  Nakauchi2021 and
// Nakauchi2021_Minimal, except [k] (the full network only: the minimal has no K).
//
//   [p] The plan from Gr_v = 0.  T_gr < T_rel (10, 600 K, T_rel - 0.01 K): Gr_v = V(T_gr)
//       and no release.  T_gr = T_rel, 1353, 2036 K: k, src, V_end and Gr_v equal, bit
//       for bit, those from Gr_v = V(T_rel).  Continuity: the volume set at
//       T_rel - 0.01 K is within 1e-3 of V(T_rel).
//   [s] Four calls of chem_full_step from Gr_v = 0, T_gas = T_rad, dt = 1.2e5 s.
//       1353 K: Mg_s ends at V(1353 K) / V(T_rel) of its input (1e-6 relative).
//       2036 K: no grains, every locked metal below 1e-9 of its input.  The element
//       totals hold to 1e-10 relative and the net charge to 1e-14 per H nucleus.
//   [k] Every grain singly positive, no K_s, y_K / q = 0, 0.5, 1 and 2 (q the grain
//       charge; the other K is K+), 2036 K, dt = 1.2e-6, 0.12 and 120 s: the call
//       succeeds within 2000 attempted steps, y >= 0, no grains, elements and charge as
//       in [s].  (With the whole charge given to K+ the calls with y_K < q take 1e4
//       attempts or more.)  The plan's share is min(1, y_K / q), and 1 with y_K = 0 and
//       all K locked in the dust.
//
// Exit 0 when every check passes, 1 otherwise.  Reads data/metal_grain.h5.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <utility>

#include "model_traits.h"
#include "solve/chemistry.h"

namespace {

using arche::SpId;

constexpr double kNH = 7.54e14;  // [cm^-3]

int g_fail = 0;

void check(bool ok, const char* model, const char* what) {
  if (ok) return;
  ++g_fail;
  std::printf("  FAIL: %s: %s\n", model, what);
}

double rho_of(double nH) { return nH * (arche::kMassPerHConstant * arche::phys::m_p); }

double volume(double T_gr) {  // V(T_gr)
  return arche::detail::vol_gr(rho_of(kNH), T_gr) / arche::detail::vol_gr(rho_of(kNH), 0.0);
}

double onset() {  // T_rel [K]
  double T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol;
  arche::detail::vaptemp(rho_of(kNH), T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol);
  return arche::grain_evap::kReleaseFraction * T_pyr;
}

template <class Model>
using State = std::array<double, Model::N_sp>;

template <class Model>
double net_charge(const State<Model>& y) {
  double q = 0.0;
  for (int i = 0; i < Model::N_sp; ++i)
    q += arche::composition::composition_of(Model::Species::canonical(i)).q * y[i];
  return q;
}

template <class Model>
void neutralize(State<Model>& y) {
  using Sp = typename Model::Sp;
  y[Sp::e] = 0.0;
  y[Sp::e] = net_charge<Model>(y);
}

template <class Model>
State<Model> make_state(double gr_v) {
  constexpr std::pair<SpId, double> kState[] = {
      {SpId::H, 3.940e-07},   {SpId::H2, 4.998e-01},  {SpId::He, 8.330e-02},
      {SpId::D, 7.833e-12},   {SpId::HD, 2.580e-05},  {SpId::OH, 4.549e-13},
      {SpId::CO, 7.121e-05},  {SpId::H2O, 1.852e-04}, {SpId::Li, 4.648e-10},
      {SpId::Mg, 7.960e-07},  {SpId::Gr, 4.954e-11},  {SpId::Grp, 2.504e-14},
      {SpId::Grm, 2.504e-14}, {SpId::C_s, 1.937e-04}, {SpId::O_s, 2.254e-04},
      {SpId::Mg_s, 3.900e-05}, {SpId::Na_s, 1.740e-06}, {SpId::K_s, 1.070e-07}};
  State<Model> y{};
  for (int i = 0; i < Model::N_sp; ++i)
    for (const auto& [id, value] : kState)
      if (Model::Species::canonical(i) == id) y[i] = value;
  y[Model::Sp::Gr_v] = gr_v;
  neutralize<Model>(y);
  return y;
}

template <class Model>
double grains(const State<Model>& y) {
  using Sp = typename Model::Sp;
  double g = y[Sp::Gr] + y[Sp::Grp] + y[Sp::Grm] + y[Sp::Gr2m];
  if constexpr (Model::grain_evaporation::has_gr2p) g += y[Sp::Gr2p];
  return g;
}

template <class Model>
void check_budget(const char* name, const State<Model>& in, const State<Model>& out) {
  double worst = 0.0;
  for (int e = 0; e < arche::composition::kNElements; ++e) {
    const double a = arche::composition::element_total<typename Model::Species>(in, e);
    const double b = arche::composition::element_total<typename Model::Species>(out, e);
    if (a > 0.0) worst = std::max(worst, std::abs(b / a - 1.0));
  }
  const double q = std::abs(net_charge<Model>(out));
  std::printf("    elements %.1e (relative), charge %.1e (per H)\n", worst, q);
  check(worst <= 1.0e-10, name, "element totals conserved");
  check(q <= 1.0e-14, name, "net charge 0");
  check(std::all_of(out.begin(), out.end(), [](double v) { return v >= 0.0; }), name,
        "abundances >= 0");
}

template <class Model>
void plan_checks(const char* name) {
  using Sp = typename Model::Sp;
  const double dt = 1.2e5, T_rel = onset();
  auto plan = [dt](double T_gr, State<Model>& y) {
    return arche::plan_grain_release<Model>(kNH, T_gr, dt, arche::kMassPerHConstant, y);
  };
  for (double T : {10.0, 600.0, T_rel - 0.01}) {
    auto y = make_state<Model>(0.0);
    const auto rel = plan(T, y);
    check(!rel.active && y[Sp::Gr_v] == volume(T), name,
          "[p] below the onset: Gr_v = V(T_gr), no release");
  }
  check(std::abs(volume(T_rel - 0.01) / volume(T_rel) - 1.0) < 1.0e-3, name,
        "[p] the volume set is continuous at the onset");
  for (double T : {T_rel, 1353.0, 2036.0}) {
    auto y0 = make_state<Model>(0.0);
    auto y1 = make_state<Model>(volume(T_rel));
    const auto a = plan(T, y0), b = plan(T, y1);
    check(y0 == y1 && a.k == b.k && a.src == b.src && a.V_end == b.V_end &&
              a.active == b.active && a.complete == b.complete,
          name, "[p] from the onset on: the plan from Gr_v = V(0.975 T_pyr)");
    check(a.active == (T > T_rel), name, "[p] releases above the onset");
  }
}

template <class Model, class Table>
void start_checks(const char* name, const Table& tbl) {
  using Sp = typename Model::Sp;
  for (double T : {1353.0, 2036.0}) {
    auto cell = std::make_unique<arche::ChemCell<Model>>();
    cell->state.nH = kNH;
    cell->state.T_K = T;
    const auto in = make_state<Model>(0.0);
    cell->state.y = in;
    arche::ChemParams p{};
    p.T_rad = p.T_gr_K = T;
    bool ok = true;
    for (int call = 0; call < 4; ++call)
      ok = ok && !arche::chem_full_step<Model>(*cell, 1.2e5, p, {}, tbl).solver_failed;
    const auto& y = cell->state.y;
    std::printf("[s] %s %.0f K: grains %.3e -> %.3e, Mg_s %.3e -> %.3e\n", name, T,
                grains<Model>(in), grains<Model>(y), in[Sp::Mg_s], y[Sp::Mg_s]);
    check(ok, name, "[s] the calls succeed");
    if (T < 2000.0) {
      const double want = volume(T) / volume(onset());
      check(std::abs(y[Sp::Mg_s] / in[Sp::Mg_s] / want - 1.0) < 1.0e-6, name,
            "[s] 1353 K: Mg_s follows the volume from the onset");
    } else {
      check(grains<Model>(y) == 0.0, name, "[s] 2036 K: no grains");
      bool gone = true;
      arche::grain_evap::for_each_release_pair<Model>(
          [&](int locked, int) { gone = gone && y[locked] <= 1.0e-9 * in[locked]; });
      check(gone, name, "[s] 2036 K: the locked metals are released");
    }
    check_budget<Model>(name, in, y);
  }
}

template <class Table>
void k_checks(const Table& tbl) {
  using Model = arche::Nakauchi2021;
  using Sp = Model::Sp;
  const char* name = "Nakauchi2021";
  const double T = 2036.0;
  auto positive = [](double ratio, bool locked) {
    auto y = make_state<Model>(volume(1004.0));
    const double g = grains<Model>(y), K = y[Sp::K_s];
    y[Sp::Gr] = y[Sp::Grm] = y[Sp::Gr2m] = y[Sp::Gr2p] = 0.0;
    y[Sp::Grp] = g;
    y[Sp::K] = ratio * g;
    y[Sp::K_s] = locked ? K - y[Sp::K] : 0.0;
    y[Sp::Kp] = locked ? 0.0 : K - y[Sp::K];
    neutralize<Model>(y);
    return y;
  };
  auto share = [&](State<Model> y) {
    return arche::plan_grain_release<Model>(kNH, T, 0.12, arche::kMassPerHConstant, y).k_share;
  };
  for (double ratio : {0.0, 0.5, 1.0, 2.0}) {
    check(std::abs(share(positive(ratio, false)) - std::min(ratio, 1.0)) < 1.0e-14, name,
          "[k] the share of K+ is min(1, y_K / q)");
    for (double dt : {1.2e-6, 0.12, 120.0}) {
      auto cell = std::make_unique<arche::ChemCell<Model>>();
      cell->state.nH = kNH;
      cell->state.T_K = T;
      const auto in = positive(ratio, false);
      cell->state.y = in;
      arche::ChemParams p{};
      p.T_rad = p.T_gr_K = T;
      p.internal_max_steps = 2000;
      const auto r = arche::chem_full_step<Model>(*cell, dt, p, {}, tbl);
      std::printf("[k] y_K / q = %.1f, dt = %.1e s: failed %d, attempts %d\n", ratio, dt,
                  r.solver_failed, r.status.attempted_substeps);
      check(!r.solver_failed, name, "[k] the call succeeds within 2000 attempts");
      check(grains<Model>(cell->state.y) == 0.0, name, "[k] no grains");
      check_budget<Model>(name, in, cell->state.y);
    }
  }
  check(share(positive(0.0, true)) == 1.0, name, "[k] K released from K_s counts as supply");
}

}  // namespace

int main() {
  plan_checks<arche::Nakauchi2021>("Nakauchi2021");
  plan_checks<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal");
  const auto full = arche::make_metal_grain_table(METAL_CHEM_TABLE);
  const auto minimal = arche::make_metal_minimal_table(full);
  start_checks<arche::Nakauchi2021>("Nakauchi2021", full);
  start_checks<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal", minimal);
  k_checks(full);
  std::printf("grain_release_start: %s (%d failure%s)\n", g_fail == 0 ? "PASS" : "FAIL",
              g_fail, g_fail == 1 ? "" : "s");
  return g_fail == 0 ? 0 : 1;
}
