// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// rosenbrock_gate — CTest gate for ChemSolver::rosenbrock_rodas3 (solve/rosenbrock.h,
// rosenbrock_attempt) on the 23-species primordial network, at the two states of
// per_species_substep_gate.cc (z = 20 free fall, n_H = 1.0e3 cm^-3, T = 228 K and
// n_H = 3.0e12 cm^-3, T = 1512 K).  One host step of 0.02 t_ff (default tolerances
// rtol = rtol_T = 1e-4, atol = 1e-14) agrees with backward_euler_adaptive at 1e-6: y(e), y(H2), y(HD) to
// 2e-3 (relative; each solver is accurate to about its tolerance times the number of
// steps); the end state is charge neutral to 1e-12 and conserves the H, He, D and Li
// nuclei to 1e-12 (relative; the projection); Lambda_net agrees to 2e-2; with rtol and
// rtol_T = 1e-6 y(H2) agrees with backward_euler_adaptive at 1e-6 to 1e-5; with Lyman-Werner
// radiation (J_LW21 = 1, N(H2) = 1e14 cm^-2, the H- photodetachment of a 1e4 K black body)
// the same comparison holds for y(e), y(H2), y(HD) and y(H-) (2e-3), Lambda_net (2e-2) and
// the nuclei, and rosenbrock at rtol = rtol_T = 1e-6 agrees with backward_euler_adaptive at
// 1e-8 in y(H2) to 2e-4 and y(H-) to 1e-5; at a third state above n_H = 1e13 cm^-3, where
// the chemistry heat reads the change of y(H2), with J_LW21 = 1e3 Lambda_net agrees to 2e-2
// and y(H2) to 2e-3 (the LW channels stay out of the heat); Integrator::BackwardEulerBDF2 with
// backward_euler_one_step_checked, per_species_substep (also above substep_max_n_nuclei) or
// rosenbrock throws.  The reference is backward_euler_adaptive at rtol = rtol_T = 1e-6, not at the default.
// Abundances are per H nucleus.  Reads data/primordial.h5.
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "core/species_composition.h"
#include "kinetics/lw_spectrum.h"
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

// A row above n_H = 1e13 cm^-3 of the z = 20, zeta0 = 0 free fall (prim_collapse at its
// defaults, backward_euler_adaptive), where compute_chemistry_cooling takes the H2 heat from
// the change of y(H2) itself.
const State kStateDense = {
    99922206888152.78, 1806.168832939049, 140727884.37907746,
    {5.149304e-02, 4.742412e-01, 1.921124e-10, 5.483368e-24, 3.632997e-27,
     3.834311e-22, 2.909556e-16, 8.330000e-02, 1.135481e-31, 2.366485e-24,
     2.195036e-29, 1.223228e-06, 2.457677e-05, 1.272645e-28, 1.886323e-31,
     7.125568e-21, 2.728426e-10, 4.477353e-14, 1.921127e-10, 1.083702e-23,
     1.242827e-19, 6.311480e-208, 0.0}};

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
    const double dt = 0.02 * st.t_ff;
    // Reference: backward_euler_adaptive at 1e-6 (the tolerance of the tightened run below).
    arche::ChemParams pref = p;
    pref.rtol = pref.rtol_T = 1.0e-6;
    auto c0 = make_cell(st);
    auto rs0 = arche::chem_full_step<M>(c0, dt, pref, sh, tbl);
    auto c1 = make_cell(st);
    auto rs1 = arche::chem_full_step<M>(c1, dt, p, sh, tbl);
    arche::ChemParams p2 = p;
    p2.solver = arche::ChemSolver::rosenbrock_rodas3;
    auto c2 = make_cell(st);
    auto rs2 = arche::chem_full_step<M>(c2, dt, p2, sh, tbl);
    check(!rs0.solver_failed && !rs1.solver_failed && !rs2.solver_failed,
          "all solvers succeed", s, dt);
    check(rs2.status.ros_be_attempts == 0, "no backward_euler_adaptive fallback (stall rule)", s,
          rs2.status.ros_be_attempts);
    std::printf("      substeps: backward_euler_adaptive %d, rosenbrock %d\n",
                rs1.status.accepted_substeps, rs2.status.accepted_substeps);
    auto rel = [&](const arche::ChemCell<M>& c, int i) {
      return std::abs(c.state.y[i] / c0.state.y[i] - 1.0);
    };
    check(rel(c2, Sp::e) <= 2.0e-3, "y(e) vs backward_euler_adaptive 1e-6", s, rel(c2, Sp::e));
    check(rel(c2, Sp::H2) <= 2.0e-3, "y(H2) vs backward_euler_adaptive 1e-6", s, rel(c2, Sp::H2));
    check(rel(c2, Sp::HD) <= 2.0e-3, "y(HD) vs backward_euler_adaptive 1e-6", s, rel(c2, Sp::HD));
    std::printf("      (backward_euler_adaptive 1e-4 vs 1e-6: e %.2e H2 %.2e HD %.2e)\n",
                rel(c1, Sp::e), rel(c1, Sp::H2), rel(c1, Sp::HD));
    {
      double q = 0.0, qa = 0.0;
      for (int i = 0; i < M::N_sp; ++i) {
        const int qi = arche::composition::composition_of(M::Species::canonical(i)).q;
        q += qi * c2.state.y[i];
        qa += std::abs(qi) * c2.state.y[i];
      }
      check(std::abs(q) <= 1.0e-12 * qa, "charge neutral", s, std::abs(q) / qa);
    }
    {
      const double d = std::abs(rs2.Lambda_net / rs0.Lambda_net - 1.0);
      check(d <= 2.0e-2, "Lambda_net vs backward_euler_adaptive 1e-6", s, d);
    }
    for (int k = 0; k < 4; ++k) {
      const double n0 = nuclei(st.y, k), n1 = nuclei(c2.state.y, k);
      const double d = std::abs(n1 / n0 - 1.0);
      check(d <= 1.0e-12, "nuclei conserved (H, He, D, Li)", s, d);
    }
    // Tighter tolerance: closer to the 1e-6 reference.
    {
      arche::ChemParams p3 = p2;
      p3.rtol = p3.rtol_T = 1.0e-6;
      auto c3 = make_cell(st);
      auto rs3 = arche::chem_full_step<M>(c3, dt, p3, sh, tbl);
      check(!rs3.solver_failed && rel(c3, Sp::H2) <= 1.0e-5,
            "y(H2) at rtol 1e-6 within 1e-5 of backward_euler_adaptive 1e-6", s,
            rel(c3, Sp::H2));
    }
  }
  // Lyman-Werner radiation (J_LW21 = 1, N(H2) = 1e14 cm^-2, N(HD) = 1e10 cm^-2): the same
  // comparison with backward_euler_adaptive at 1e-6, which carries the LW channels as
  // first-order sinks outside the chemistry heat; the field must change y(H2) by more than
  // 1e-2 (relative) at state 0 so that the check is not empty.  The H- photodetachment is
  // that of a 1e4 K black body (Hm_photodetach = 595): with the flat default (1) it moves
  // y(H-) at state 0 by 2.7e-5 only, within a factor 3 of the 1e-5 bound below; here it must
  // move y(H-) by more than 5e-3 at state 0 (measured 1.6e-2).
  for (int s = 0; s < 2; ++s) {
    const State& st = kStates[s];
    arche::ChemParams p{};
    p.T_rad = 57.225;
    arche::ChemShielding sh{};
    sh.J_LW21 = 1.0;
    sh.Nc_H2 = 1.0e14;
    sh.Nc_HD = 1.0e10;
    sh.Hm_photodetach = arche::hminus_photodetach_factor(arche::LwSpectrum::Blackbody, 1.0e4);
    const double dt = 0.02 * st.t_ff;
    arche::ChemParams pref = p;
    pref.rtol = pref.rtol_T = 1.0e-6;
    auto c0 = make_cell(st);
    auto rs0 = arche::chem_full_step<M>(c0, dt, pref, sh, tbl);
    arche::ChemParams p2 = p;
    p2.solver = arche::ChemSolver::rosenbrock_rodas3;
    auto c2 = make_cell(st);
    auto rs2 = arche::chem_full_step<M>(c2, dt, p2, sh, tbl);
    auto cn = make_cell(st);
    (void)arche::chem_full_step<M>(cn, dt, pref, arche::ChemShielding{}, tbl);
    check(!rs0.solver_failed && !rs2.solver_failed, "LW: both solvers succeed", s, dt);
    check(rs2.status.ros_be_attempts == 0, "LW: no backward_euler_adaptive fallback", s,
          rs2.status.ros_be_attempts);
    auto rel = [&](const arche::ChemCell<M>& c, int i) {
      return std::abs(c.state.y[i] / c0.state.y[i] - 1.0);
    };
    const double eff = std::abs(c0.state.y[Sp::H2] / cn.state.y[Sp::H2] - 1.0);
    std::printf("      LW effect on y(H2) (backward_euler_adaptive 1e-6): %.3e\n", eff);
    if (s == 0) check(eff > 1.0e-2, "LW: the field changes y(H2)", s, eff);
    if (s == 0) {
      arche::ChemShielding sh0 = sh;
      sh0.Hm_photodetach = 0.0;
      auto ch = make_cell(st);
      auto rsh = arche::chem_full_step<M>(ch, dt, pref, sh0, tbl);
      const double eff_hm = std::abs(c0.state.y[Sp::Hm] / ch.state.y[Sp::Hm] - 1.0);
      check(!rsh.solver_failed && eff_hm > 5.0e-3, "LW: the photodetachment changes y(H-)", s,
            eff_hm);
    }
    check(rel(c2, Sp::e) <= 2.0e-3, "LW: y(e) vs backward_euler_adaptive 1e-6", s, rel(c2, Sp::e));
    check(rel(c2, Sp::H2) <= 2.0e-3, "LW: y(H2) vs backward_euler_adaptive 1e-6", s,
          rel(c2, Sp::H2));
    check(rel(c2, Sp::HD) <= 2.0e-3, "LW: y(HD) vs backward_euler_adaptive 1e-6", s,
          rel(c2, Sp::HD));
    {
      const double d = std::abs(rs2.Lambda_net / rs0.Lambda_net - 1.0);
      check(d <= 2.0e-2, "LW: Lambda_net vs backward_euler_adaptive 1e-6", s, d);
    }
    check(rel(c2, Sp::Hm) <= 2.0e-3, "LW: y(H-) vs backward_euler_adaptive 1e-6", s,
          rel(c2, Sp::Hm));
    for (int k = 0; k < 4; ++k) {
      const double n0 = nuclei(st.y, k), n1 = nuclei(c2.state.y, k);
      const double d = std::abs(n1 / n0 - 1.0);
      check(d <= 1.0e-12, "LW: nuclei conserved (H, He, D, Li)", s, d);
    }
    // Convergence with the tolerance: rosenbrock at rtol = rtol_T = 1e-6 against
    // backward_euler_adaptive at 1e-8 (at 1e-6 backward Euler's own error of y(H2) under the
    // field is 7e-4 at state 0, where the field destroys 63 % of the H2): y(H-) within 1e-5,
    // y(H2) within 2e-4 (measured 1e-4 at state 0, 1e-7 at state 1).
    {
      arche::ChemParams p8 = pref;
      p8.rtol = p8.rtol_T = 1.0e-8;
      auto c8 = make_cell(st);
      (void)arche::chem_full_step<M>(c8, dt, p8, sh, tbl);
      arche::ChemParams p3 = p2;
      p3.rtol = p3.rtol_T = 1.0e-6;
      auto c3 = make_cell(st);
      auto rs3 = arche::chem_full_step<M>(c3, dt, p3, sh, tbl);
      auto rel = [&](const arche::ChemCell<M>& c, int i) {
        return std::abs(c.state.y[i] / c8.state.y[i] - 1.0);
      };
      check(!rs3.solver_failed && rel(c3, Sp::H2) <= 2.0e-4,
            "LW: y(H2) at rtol 1e-6 within 2e-4 of backward_euler_adaptive 1e-8", s,
            rel(c3, Sp::H2));
      check(!rs3.solver_failed && rel(c3, Sp::Hm) <= 1.0e-5,
            "LW: y(H-) at rtol 1e-6 within 1e-5 of backward_euler_adaptive 1e-8", s,
            rel(c3, Sp::Hm));
    }
  }
  // Lyman-Werner radiation above n_H = 1e13 cm^-3 (kStateDense, reported as state 2;
  // J_LW21 = 1e3, no shielding columns).  There the chemistry heat reads the change of y(H2)
  // itself (L_H2 = -7.18e-12 erg dy(H2)/dt), so the LW sinks, which act at fixed specific
  // internal energy, must stay out of it as in backward_euler_adaptive: Lambda_net agrees with
  // backward_euler_adaptive at 1e-6 to 2e-2 and y(H2) to 2e-3.  The field must change y(H2)
  // by more than 1e-3 (relative) so that the check is not empty (measured 3.1e-3; with the
  // LW sinks in the heat, Lambda_net would differ by 0.43).
  {
    const State& st = kStateDense;
    arche::ChemParams p{};
    p.T_rad = 57.225;
    arche::ChemShielding sh{};
    sh.J_LW21 = 1.0e3;
    const double dt = 0.02 * st.t_ff;
    arche::ChemParams pref = p;
    pref.rtol = pref.rtol_T = 1.0e-6;
    arche::ChemParams p2 = p;
    p2.solver = arche::ChemSolver::rosenbrock_rodas3;
    auto c0 = make_cell(st);
    auto rs0 = arche::chem_full_step<M>(c0, dt, pref, sh, tbl);
    auto c2 = make_cell(st);
    auto rs2 = arche::chem_full_step<M>(c2, dt, p2, sh, tbl);
    auto cn = make_cell(st);
    auto rsn = arche::chem_full_step<M>(cn, dt, pref, arche::ChemShielding{}, tbl);
    check(!rs0.solver_failed && !rs2.solver_failed && !rsn.solver_failed,
          "LW dense: all runs succeed", 2, dt);
    check(rs2.status.ros_be_attempts == 0, "LW dense: no backward_euler_adaptive fallback", 2,
          rs2.status.ros_be_attempts);
    const double eff = std::abs(c0.state.y[Sp::H2] / cn.state.y[Sp::H2] - 1.0);
    check(eff > 1.0e-3, "LW dense: the field changes y(H2)", 2, eff);
    const double dL = std::abs(rs2.Lambda_net / rs0.Lambda_net - 1.0);
    check(dL <= 2.0e-2, "LW dense: Lambda_net vs backward_euler_adaptive 1e-6", 2, dL);
    const double dH2 = std::abs(c2.state.y[Sp::H2] / c0.state.y[Sp::H2] - 1.0);
    check(dH2 <= 2.0e-3, "LW dense: y(H2) vs backward_euler_adaptive 1e-6", 2, dH2);
    for (int k = 0; k < 4; ++k) {
      const double d = std::abs(nuclei(c2.state.y, k) / nuclei(st.y, k) - 1.0);
      check(d <= 1.0e-12, "LW dense: nuclei conserved (H, He, D, Li)", 2, d);
    }
  }
  // Integrator::BackwardEulerBDF2 with a solver other than backward_euler_adaptive is refused, also
  // for per_species_substep above substep_max_n_nuclei (where it would call backward_euler_adaptive).
  {
    const arche::ChemSolver solvers[3] = {arche::ChemSolver::backward_euler_one_step_checked,
                                          arche::ChemSolver::per_species_substep,
                                          arche::ChemSolver::rosenbrock_rodas3};
    const char* names[3] = {"backward_euler_one_step_checked", "per_species_substep",
                            "rosenbrock_rodas3"};
    for (int k = 0; k < 4; ++k) {
      arche::ChemParams p{};
      p.T_rad = 57.225;
      p.integrator = arche::Integrator::BackwardEulerBDF2;
      p.solver = solvers[k < 3 ? k : 1];
      if (k == 3) p.substep_max_n_nuclei = 1.0;  // state 0 is above: backward_euler_adaptive path
      arche::ChemShielding sh{};
      auto c = make_cell(kStates[0]);
      bool threw = false;
      try {
        (void)arche::chem_full_step<M>(c, 1.0e10, p, sh, tbl);
      } catch (const std::invalid_argument&) {
        threw = true;
      }
      std::printf("      bdf2 + %s%s\n", names[k < 3 ? k : 1],
                  k == 3 ? " above substep_max_n_nuclei" : "");
      check(threw, "BDF2 with a solver other than backward_euler_adaptive throws", 0, 0.0);
    }
  }
  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
