// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// per_species_substep_gate — CTest gate for ChemSolver::per_species_substep
// (solve/per_species_substep.h) on the 23-species primordial network, at two states of
// the z = 20 free-fall track (backward_euler_adaptive at PRIM_DT_FACTOR = 2e-4): n_H = 1.0e3 cm^-3,
// T = 228 K, and n_H = 3.0e12 cm^-3, T = 1512 K, where Li+ carries the charge and
// LiH + H <-> Li + H2 exchanges ~140 times per second.
// One host step of 0.02 t_ff with eps = 5e-4 agrees with backward_euler_adaptive: y(e) to 1e-3,
// y(H2) to 1e-4, y(HD) to 5e-3 (relative); the y(HD) difference at eps = 5e-2 is at
// least twice that at 5e-4 (or below 1e-5); the H, He, D and Li nuclei are conserved
// to 1e-12 (relative); the end state is charge neutral to 1e-12; Lambda_net agrees
// with backward_euler_adaptive to 1e-2; with substep_max_n_nuclei below the state's density the
// call is backward_euler_adaptive's, bit for bit; that density uses the m_H of the call
// (MassPerH), whatever the caller left in mass_factor_per_h_nucleus.
// Abundances are per H nucleus.  Reads data/primordial.h5.
#include <array>
#include <cmath>
#include <cstdio>

#include "core/species_composition.h"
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

// Rows of a free-fall prim_collapse run (backward_euler_adaptive), species in Sp order.
const State kStates[2] = {
    {1001.2604864192095, 227.71165850645585, 44550362615216.797,
     {9.989889e-01, 5.038704e-04, 3.250088e-06, 3.249987e-06, 1.569501e-15,
      7.059401e-15, 1.868389e-13, 8.188800e-02, 4.369091e-29, 2.298454e-28,
      2.156918e-17, 2.513955e-05, 1.303820e-07, 6.781716e-11, 4.230376e-20,
      5.992125e-18, 4.310340e-10, 4.857932e-20, 3.396600e-11, 4.909923e-21,
      4.814549e-21, 0.0, 0.0}},
    {3004147456325.3735, 1511.6560216257337, 813325069.84752607,
     {5.500901e-02, 4.724835e-01, 2.650877e-11, 1.477547e-26, 8.962454e-31,
      7.480290e-25, 1.418554e-17, 8.188800e-02, 4.075089e-32, 1.540982e-23,
      1.772096e-33, 1.230241e-06, 2.403976e-05, 3.220762e-31, 4.473763e-35,
      3.430654e-22, 4.384865e-10, 4.681796e-15, 2.650878e-11, 2.058266e-24,
      7.871774e-23, 6.503820e-250, 0.0}},
};

// Nuclei of element k (H, He, D, Li = composition columns 0..3) per H nucleus.
double nuclei(const Y& y, int k) {
  double s = 0.0;
  for (int i = 0; i < M::N_sp; ++i)
    s += arche::composition::composition_of(M::Species::canonical(i)).n[k] * y[i];
  return s;
}

arche::ChemCell<M> make_cell(const State& st) {
  arche::ChemCell<M> c;
  c.state.y = st.y;
  c.state.nH = st.nH;
  c.state.T_K = st.T;
  auto ec = arche::thermo::make_eos_composition<M>(st.y, arche::kMassPerHConstant);
  c.state.mu = arche::thermo::mean_molecular_weight(ec);
  c.state.gamma = arche::thermo::adiabatic_index(ec, st.T);
  return c;
}

}  // namespace

int main() {
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  int failures = 0;
  auto check = [&](bool ok, const char* what, int s, double v) {
    std::printf("%s state %d: %s (%.3e)\n", ok ? "ok  " : "FAIL", s, what, v);
    if (!ok) ++failures;
  };
  for (int s = 0; s < 2; ++s) {
    const State& st = kStates[s];
    arche::ChemParams p{};
    p.T_rad = 57.225;
    arche::ChemShielding sh{};
    // One host step, per_species_substep against backward_euler_adaptive.
    const double dt = 0.02 * st.t_ff;
    auto c1 = make_cell(st);
    auto rs1 = arche::chem_full_step<M>(c1, dt, p, sh, tbl);
    arche::ChemParams p2 = p;
    p2.solver = arche::ChemSolver::per_species_substep;
    p2.substep_eps = 5.0e-4;
    auto c2 = make_cell(st);
    auto rs2 = arche::chem_full_step<M>(c2, dt, p2, sh, tbl);
    check(!rs1.solver_failed && !rs2.solver_failed, "both solvers succeed", s, dt);
    auto rel = [&](int i) { return std::abs(c2.state.y[i] / c1.state.y[i] - 1.0); };
    check(rel(Sp::e) <= 1.0e-3, "y(e) vs backward_euler_adaptive", s, rel(Sp::e));
    check(rel(Sp::H2) <= 1.0e-4, "y(H2) vs backward_euler_adaptive", s, rel(Sp::H2));
    check(rel(Sp::HD) <= 5.0e-3, "y(HD) vs backward_euler_adaptive", s, rel(Sp::HD));
    // The y(HD) difference shrinks with eps (first order): eps = 5e-2 against 5e-4.
    {
      arche::ChemParams p3 = p2;
      p3.substep_eps = 5.0e-2;
      auto c3 = make_cell(st);
      auto rs3 = arche::chem_full_step<M>(c3, dt, p3, sh, tbl);
      const double big = std::abs(c3.state.y[Sp::HD] / c1.state.y[Sp::HD] - 1.0);
      check(!rs3.solver_failed && (rel(Sp::HD) <= 0.5 * big || big <= 1.0e-5),
            "y(HD) difference shrinks from eps = 5e-2 to 5e-4", s, big);
    }
    // Charge neutrality of the end state.
    {
      double q = 0.0, qa = 0.0;
      for (int i = 0; i < M::N_sp; ++i) {
        const int qi = arche::composition::composition_of(M::Species::canonical(i)).q;
        q += qi * c2.state.y[i];
        qa += std::abs(qi) * c2.state.y[i];
      }
      check(std::abs(q) <= 1.0e-12 * qa, "charge neutral", s, std::abs(q) / qa);
    }
    // The energy equation: the mean net cooling rate against backward_euler_adaptive.
    {
      const double d = std::abs(rs2.Lambda_net / rs1.Lambda_net - 1.0);
      check(d <= 1.0e-2, "Lambda_net vs backward_euler_adaptive", s, d);
    }
    // Above substep_max_n_nuclei the call is backward_euler_adaptive's, bit for bit.
    {
      arche::ChemParams p4 = p2;
      p4.substep_max_n_nuclei = 1.0;
      auto c4 = make_cell(st);
      auto rs4 = arche::chem_full_step<M>(c4, dt, p4, sh, tbl);
      check(!rs4.solver_failed && c4.state.y == c1.state.y &&
                rs4.Lambda_net == rs1.Lambda_net,
            "density switch gives backward_euler_adaptive", s, rs4.Lambda_net);
    }
    // The density of the switch is rho/m_p with the mass per H nucleus of the call
    // (MassPerH), not the caller's ChemParams::mass_factor_per_h_nucleus: a limit between
    // the constant and the composition value (y_He = 0.24: above it, y_He = 0: below it).
    for (const double yHe : {0.24, 0.0}) {
      State hs = st;
      hs.y[Sp::He] = yHe;
      const double comp = arche::thermo::mass_factor_per_h_nucleus<M>(
          hs.y, arche::MassPerH::Composition);
      arche::ChemParams p5 = p;
      p5.mass_per_h = arche::MassPerH::Composition;
      p5.substep_max_n_nuclei = 0.5 * st.nH * (comp + arche::kMassPerHConstant);
      auto ca = make_cell(hs), cs = make_cell(hs);
      auto ra = arche::chem_full_step<M>(ca, dt, p5, sh, tbl);
      p5.solver = arche::ChemSolver::per_species_substep;
      auto rs = arche::chem_full_step<M>(cs, dt, p5, sh, tbl);
      const bool adaptive = ca.state.y == cs.state.y;
      check(!ra.solver_failed && !rs.solver_failed &&
                adaptive == (comp > arche::kMassPerHConstant),
            "density switch uses the composition's m_H", s, comp);
    }
    {
      arche::ChemParams p6 = p2;
      p6.mass_factor_per_h_nucleus = 1.0e30;  // overwritten by the kernel
      auto c6 = make_cell(st);
      arche::chem_full_step<M>(c6, dt, p6, sh, tbl);
      check(c6.state.y == c2.state.y, "density switch ignores the caller's m_H", s,
            p6.mass_factor_per_h_nucleus);
    }
    for (int k = 0; k < 4; ++k) {
      const double n0 = nuclei(st.y, k), n1 = nuclei(c2.state.y, k);
      const double d = std::abs(n1 / n0 - 1.0);
      check(d <= 1.0e-12, "nuclei conserved (H, He, D, Li)", s, d);
    }
  }
  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
