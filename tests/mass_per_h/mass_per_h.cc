// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// mass_per_h.cc — test of the mass per H nucleus choice (ChemParams::mass_per_h,
// MassPerH in core/state.h), through the C++ facade (api/arche_api.h) only.
//
// Checks, for every registered model:
//   1. hand values: model_mass_per_h is 1 + 4 * 8.33e-2 (Constant, bit for bit)
//      and sum_i A_i y_i (Composition) for a composition whose sum is written
//      out by hand below (relative 1e-14);
//   2. the switch: the thermo queries without the argument are those of
//      Constant (bit for bit); mu of Composition is m_H / m_p over the particle
//      sum, i.e. mu(Constant) * m_H(Composition) / m_H(Constant) (relative
//      4 epsilon);
//   3. EOS round trip: T_from_e(e_from_T(T)) = T to relative 1e-12 with the
//      Composition queries, and e_from_T(Composition) = e_from_T(Constant)
//      m_H(Constant) / m_H(Composition) (relative 4 epsilon), for He/H =
//      0.0789, 0.0822 and 0.0833 and T = 10 .. 1e5 K;
//   4. rejection: a mass_per_h outside the enumeration and a Composition whose
//      sum is zero throw std::invalid_argument;
//   5. one step in each mode from the same input (the metal models without
//      grains, Z_metal = 0, the metals in the gas and the dust reservoirs): the
//      chemistry does not depend on which m_H converts between the per-volume
//      rates and the per-mass quantities, as long as every part of the kernel
//      uses the same one.  The end abundances agree to kStepTol, and every
//      cooling/heating channel except the continuum satisfies
//      m_H(Composition) Lambda(Composition) = m_H(Constant) Lambda(Constant)
//      to kStepTol.  The continuum is excluded: its opacity table is for one
//      fixed composition and is read at rho = n_H m_H, which differs between
//      the modes (docs/parameters.md, Mass per H nucleus); that and the
//      rounding of the two modes' energy scales leave up to 2.3e-8.  A part of
//      the kernel left at the constant m_H breaks one of these relations by up
//      to m_H(Constant) / m_H(Composition) - 1 = 1.3e-2.  The grain parts are
//      outside this check: their tables are per unit gas mass, so the dust per
//      H nucleus scales with m_H and the two modes differ physically.
//      The cell's mu after the step is mu_from_y of the mode (relative 1e-14).
//   6. the continuum reads the opacity at rho = n_H m_H of the mode: where the
//      table's opacity depends on rho, the ratio of the two steps' end-state
//      k_gas equals k_prm(T, rho_Comp) / k_prm(T, rho_Const) at the input T to
//      a tenth of its distance from 1 (a continuum left at the constant gives
//      a ratio of 1), at n_H = 1e14 cm^-3, T = 2000 K and a step of 1e-3 s (the
//      T change in the step stays below the opacity's resolution of the
//      check).  Checks 5 do not apply there: the continuum emission competes
//      with the other channels.  k_prm is read from kinetics/rates.h (data-free), the one
//      internal header of this test.  The same steps, with a continuum column,
//      give tau_cnt = (k_gas + k_gr) cnt_column (relative 1e-12): the depth and
//      the opacity read the same rho (the primordial depth is computed apart
//      from the opacity, integ::continuum_at);
//   7. the Saha regime with Lyman-Werner radiation (primordial models, n_H =
//      1e19 cm^-3, T = 3000 K, J_LW21 = 1e5, dt = 1e3 s): the photo channels
//      re-solve T from e after the Saha step, with the call's m_H in e and in
//      T(e).  The Composition step succeeds and takes the Constant step's
//      accepted substeps to within 1, with and without LW.
//      An e or a T(e) left at the constant m_H fails the step or multiplies its
//      substeps (11 -> 56 measured);
//   8. the facade's Composition maps of a cell whose sum_i A_i y_i is not
//      finite and positive (every y zero) are quiet NaN.
//
// Usage:  mass_per_h [primordial.h5] [metal_grain.h5]
// Exit status 0 on success, 1 on a failure.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "api/arche_api.h"
#include "kinetics/rates.h"  // detail::eval_opacity (check 6)

namespace {

constexpr double kProtonMassCgs = 1.672621926e-24;
constexpr double kEps = std::numeric_limits<double>::epsilon();
// Agreement of the two modes' steps (check 5): far below the 1.3e-2 of a part
// left at the constant, far above the rounding the two modes' different
// e-scales leave after the Newton iterations.
constexpr double kStepTol = 1.0e-6;

int g_failures = 0;

void fail(const std::string& what) {
  std::fprintf(stderr, "mass_per_h: FAIL: %s\n", what.c_str());
  ++g_failures;
}

bool same_bits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

double rel(double a, double b) {
  const double s = std::max(std::abs(a), std::abs(b));
  return s > 0.0 ? std::abs(a - b) / s : 0.0;
}

int species_index(const arche::ModelRuntime& m, const char* name) {
  const char* const* names = arche::model_species(m);
  for (int i = 0; i < arche::model_n_species(m); ++i)
    if (std::strcmp(names[i], name) == 0) return i;
  return -1;
}

// Sets y[name] when the model carries the species; returns whether it does.
bool set(const arche::ModelRuntime& m, arche::ModelCell& c, const char* name,
         double v) {
  const int i = species_index(m, name);
  if (i < 0) return false;
  arche::model_cell_y(c)[i] = v;
  return true;
}

bool is_metal(const arche::ModelRuntime& m) {
  return std::strncmp(arche::model_name(m), "Nakauchi2021", 12) == 0;
}

// A charge-neutral composition with He/H = yHe (all of it in He and He+), and,
// for the metal models, C/O in the gas, the dust and the ices.  Returns the hand
// value of sum_i A_i y_i over the species the model carries (A_i written out
// below; a species the model lacks is skipped).
double load_state(const arche::ModelRuntime& m, arche::ModelCell& c,
                  double yHe, bool grains = true) {
  double* y = arche::model_cell_y(c);
  for (int i = 0; i < arche::model_n_species(m); ++i) y[i] = 0.0;
  double sum = 0.0;      // sum_i A_i y_i
  double h_bound = 0.0;  // H nuclei outside atomic H
  double ye = 0.0;       // electrons balancing the cations
  // name, y, A (nucleons), H nuclei, charge
  auto add = [&](const char* name, double v, double A, double nh, double q) {
    if (!set(m, c, name, v)) return;
    sum += A * v;
    h_bound += nh * v;
    ye += q * v;
  };
  const double y_Hep = 1.0e-5, y_HD = 5.0e-6;
  add("H2", 0.09, 2.0, 2.0, 0.0);
  add("H+", 1.0e-3, 1.0, 1.0, 1.0);
  add("He", yHe - y_Hep, 4.0, 0.0, 0.0);
  add("He+", y_Hep, 4.0, 0.0, 1.0);
  add("D", 2.58e-5 - y_HD, 2.0, 0.0, 0.0);
  add("HD", y_HD, 3.0, 1.0, 0.0);
  add("Li+", 4.65e-10, 7.0, 0.0, 1.0);
  if (is_metal(m)) {
    add("C", 1.0e-7, 12.0, 0.0, 0.0);
    add("C+", 2.0e-8, 12.0, 0.0, 1.0);
    add("O", 2.0e-7, 16.0, 0.0, 0.0);
    add("CO", 3.0e-8, 28.0, 0.0, 0.0);
    add("H2O_p", 4.0e-9, 18.0, 2.0, 0.0);
    add("C_s", 1.5e-7, 12.0, 0.0, 0.0);
    add("O_s", 2.5e-7, 16.0, 0.0, 0.0);
    if (grains) add("Gr", 1.0e-12, 0.0, 0.0, 0.0);  // grain charge states: 0
  }
  add("H", 1.0 - h_bound, 1.0, 0.0, 0.0);
  add("e", ye, 0.0, 0.0, 0.0);  // the electron counts 0
  return sum;
}

void check_thermo(const arche::ModelRuntime& m, arche::ModelCell& c) {
  const std::string nm = arche::model_name(m);
  using arche::MassPerH;
  for (double yHe : {0.0789, 0.0822, 0.0833}) {
    const double hand = load_state(m, c, yHe);
    const double mc = arche::model_mass_per_h(c, MassPerH::Composition);
    const double mk = arche::model_mass_per_h(c, MassPerH::Constant);
    if (!same_bits(mk, 1.0 + 4.0 * 8.33e-2))
      fail(nm + ": Constant mass per H is not 1 + 4 * 8.33e-2");
    if (!same_bits(arche::model_mass_per_h(c), mk))
      fail(nm + ": model_mass_per_h default is not Constant");
    if (!(rel(mc, hand) <= 1.0e-14))
      fail(nm + ": Composition mass per H " + std::to_string(mc) +
           " != hand value " + std::to_string(hand));
    // Switch: the old signatures are Constant; Composition scales mu by m_H.
    const double mu_k = arche::model_mu_from_y(c, MassPerH::Constant);
    const double mu_c = arche::model_mu_from_y(c, MassPerH::Composition);
    if (!same_bits(arche::model_mu_from_y(c), mu_k) ||
        !same_bits(arche::model_gamma_from_y(c, 300.0),
                   arche::model_gamma_from_y(c, 300.0, MassPerH::Constant)) ||
        !same_bits(arche::model_T_from_e(c, 1.0e10),
                   arche::model_T_from_e(c, 1.0e10, MassPerH::Constant)) ||
        !same_bits(arche::model_e_from_T(c, 300.0),
                   arche::model_e_from_T(c, 300.0, MassPerH::Constant)))
      fail(nm + ": thermo queries without the argument are not Constant");
    if (!(rel(mu_c, mu_k * mc / mk) <= 4.0 * kEps))
      fail(nm + ": mu(Composition) != mu(Constant) m_H(Comp) / m_H(Const)");
    // EOS round trip with the Composition maps.
    double worst = 0.0;
    for (int k = 0; k <= 40; ++k) {
      const double T = std::pow(10.0, 1.0 + 0.1 * k);  // 10 .. 1e5 K
      const double e = arche::model_e_from_T(c, T, MassPerH::Composition);
      const double e_k = arche::model_e_from_T(c, T, MassPerH::Constant);
      if (!(rel(e, e_k * mk / mc) <= 4.0 * kEps))
        fail(nm + ": e(Composition) != e(Constant) m_H(Const) / m_H(Comp)");
      const double T2 = arche::model_T_from_e(c, e, MassPerH::Composition);
      worst = std::max(worst, std::abs(T2 - T) / T);
      // The Constant inversion of the same e is off by m_H(Comp)/m_H(Const) at
      // fixed composition: the check is sensitive to the mode.
    }
    std::printf("[%-20s] He/H=%.4f  m_H/m_p: const=%.6f comp=%.10f (hand %.10f)"
                "  max|T_from_e(e(T))/T-1|=%.2e\n",
                nm.c_str(), yHe, mk, mc, hand, worst);
    if (!(worst <= 1.0e-12))
      fail(nm + ": T -> e -> T round trip " + std::to_string(worst));
  }
}

arche::ChemParams base_params(bool metal) {
  arche::ChemParams p;
  p.T_rad = 2.725;
  // The LTE table's continuum: check 5 excludes the continuum channel, which under
  // abundances_tau also sets the depth of the lines and of the photo reverses.
  p.cont_emission = arche::ContEmission::lte_table;
  p.T_gr_K = metal ? 20.0 : 0.0;
  p.Z_metal = metal ? 1.0e-3 : 0.0;
  return p;
}

void check_rejection(const arche::ModelRuntime& m, arche::ModelCell& c) {
  const std::string nm = arche::model_name(m);
  arche::ChemShielding sh;
  sh.zeta = 1.0e-17;
  arche::ChemParams p = base_params(is_metal(m));
  load_state(m, c, 0.0789);
  arche::model_cell_nH(c) = 1.0e4;
  arche::model_cell_T_K(c) = 100.0;
  for (int bad : {-1, 2}) {
    p.mass_per_h = static_cast<arche::MassPerH>(bad);
    bool threw = false;
    try {
      arche::model_step(m, c, 1.0e8, p, sh);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    if (!threw) fail(nm + ": mass_per_h = " + std::to_string(bad) + " accepted");
  }
  // Composition with sum_i A_i y_i = 0 (every abundance zero).
  p.mass_per_h = arche::MassPerH::Composition;
  double* y = arche::model_cell_y(c);
  for (int i = 0; i < arche::model_n_species(m); ++i) y[i] = 0.0;
  bool threw = false;
  try {
    arche::model_step(m, c, 1.0e8, p, sh);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  if (!threw) fail(nm + ": Composition with a zero mass accepted");
  // Check 8: the facade maps of the same cell (every y zero).
  using arche::MassPerH;
  if (!std::isnan(arche::model_mass_per_h(c, MassPerH::Composition)) ||
      !std::isnan(arche::model_mu_from_y(c, MassPerH::Composition)) ||
      !std::isnan(arche::model_gamma_from_y(c, 300.0, MassPerH::Composition)) ||
      !std::isnan(arche::model_T_from_e(c, 1.0e10, MassPerH::Composition)) ||
      !std::isnan(arche::model_e_from_T(c, 300.0, MassPerH::Composition)))
    fail(nm + ": Composition maps of a zero mass are not NaN");
  if (!same_bits(arche::model_mass_per_h(c, MassPerH::Constant),
                 1.0 + 4.0 * 8.33e-2))
    fail(nm + ": Constant mass per H depends on y");
}

// continuum_only: the continuum emission, whose opacity table depends on rho,
// competes with the other channels there, so only check 6 applies.
// cnt_column: the continuum column [g cm^-2] (check 6's tau_cnt relation).
struct StepState {
  double nH, T, dt, zeta, J_LW21;
  bool continuum_only;
  double cnt_column = 0.0;
};

void check_step_invariance(const arche::ModelRuntime& m) {
  const std::string nm = arche::model_name(m);
  using arche::MassPerH;
  // Diffuse to dense primordial gas: H2 formation and cooling, CR heating,
  // Ly-alpha (8000 K), three-body H2 formation (1e10 cm^-3), LW.
  const std::vector<StepState> states = {
      {1.0e2, 300.0, 1.0e12, 1.0e-17, 0.0, false},
      {1.0e4, 1000.0, 1.0e10, 1.0e-17, 1.0, false},
      {1.0e3, 8000.0, 1.0e9, 1.0e-17, 0.0, false},
      {1.0e10, 1500.0, 1.0e5, 0.0, 0.0, false},
      {1.0e14, 2000.0, 1.0e-3, 0.0, 0.0, true},
      {1.0e14, 2000.0, 1.0e-3, 0.0, 0.0, true, 1.0e2},
  };
  const int nsp = arche::model_n_species(m);
  for (const StepState& s : states) {
    arche::ChemFullRates r[2];
    std::vector<double> y_end[2];
    double mh[2];
    for (int k = 0; k < 2; ++k) {
      arche::ModelCellPtr c = arche::model_cell_create_owned(m);
      load_state(m, *c, 0.0789, false);
      arche::model_cell_nH(*c) = s.nH;
      arche::model_cell_T_K(*c) = s.T;
      const MassPerH mode = k == 0 ? MassPerH::Constant : MassPerH::Composition;
      mh[k] = arche::model_mass_per_h(*c, mode);
      arche::model_cell_mu(*c) = arche::model_mu_from_y(*c, mode);
      arche::model_cell_gamma(*c) = arche::model_gamma_from_y(*c, s.T, mode);
      arche::ChemParams p = base_params(is_metal(m));
      p.Z_metal = 0.0;  // no grains (see the header)
      p.mass_per_h = mode;
      arche::ChemShielding sh;
      sh.zeta = s.zeta;
      sh.J_LW21 = s.J_LW21;
      sh.cnt_column = s.cnt_column;
      r[k] = arche::model_step(m, *c, s.dt, p, sh);
      // Check 6: the depth reads the opacities of the same rho.
      if (s.cnt_column > 0.0 && !r[k].solver_failed &&
          !(rel(r[k].tau_cnt, (r[k].k_gas + r[k].k_gr) * s.cnt_column) <=
            1.0e-12))
        fail(nm + ": tau_cnt != (k_gas + k_gr) cnt_column for mass_per_h = " +
             std::to_string(k));
      y_end[k].assign(arche::model_cell_y(*c), arche::model_cell_y(*c) + nsp);
      // The step's mu of the end state is that of the mode: m_H of the input
      // over the particle sum of the end state; the facade takes m_H of the end
      // state, equal up to the rounding of the conserved sum.
      if (!r[k].solver_failed &&
          !(rel(arche::model_cell_mu(*c), arche::model_mu_from_y(*c, mode)) <=
            1.0e-14))
        fail(nm + ": the step's mu is not that of mass_per_h = " +
             std::to_string(k));
    }
    char tag[96];
    std::snprintf(tag, sizeof(tag), "%s nH=%.0e T=%.0f", nm.c_str(), s.nH, s.T);
    if (r[0].solver_failed || r[1].solver_failed) {
      fail(std::string(tag) + ": a step failed");
      continue;
    }
    double dy = 0.0;
    for (int i = 0; i < nsp; ++i)
      dy = std::max(dy, std::abs(y_end[1][i] - y_end[0][i]) /
                            std::max(std::abs(y_end[0][i]), 1.0e-14));
    struct Channel {
      const char* name;
      double arche::ChemFullRates::*f;
    };
    const Channel ch[] = {{"Lambda_line", &arche::ChemFullRates::Lambda_line},
                          {"Lambda_H2", &arche::ChemFullRates::Lambda_H2},
                          {"Lambda_HD", &arche::ChemFullRates::Lambda_HD},
                          {"Lambda_Lya", &arche::ChemFullRates::Lambda_Lya},
                          {"Lambda_chem", &arche::ChemFullRates::Lambda_chem},
                          {"Lambda_CO", &arche::ChemFullRates::Lambda_CO},
                          {"Lambda_OH", &arche::ChemFullRates::Lambda_OH},
                          {"Lambda_H2O", &arche::ChemFullRates::Lambda_H2O},
                          {"Lambda_CII", &arche::ChemFullRates::Lambda_CII},
                          {"Lambda_CI", &arche::ChemFullRates::Lambda_CI},
                          {"Lambda_OI", &arche::ChemFullRates::Lambda_OI},
                          {"Gamma_CR", &arche::ChemFullRates::Gamma_CR}};
    double dl = 0.0;
    const char* worst = "";
    // Channels far below the dominant one are compared on the scale of the
    // largest per-volume channel.
    double scale = 0.0;
    for (const Channel& c : ch)
      scale = std::max(scale, std::abs(mh[0] * (r[0].*(c.f))));
    for (const Channel& c : ch) {
      const double a = mh[0] * (r[0].*(c.f)), b = mh[1] * (r[1].*(c.f));
      const double d = std::abs(a - b) /
                       std::max({std::abs(a), std::abs(b), 1.0e-6 * scale});
      if (d > dl) {
        dl = d;
        worst = c.name;
      }
    }
    if (!s.continuum_only)
      std::printf("[%-34s] max rel dy=%.2e  max rel d(m_H Lambda)=%.2e (%s)\n",
                  tag, dy, dl, worst);
    // Check 6: the continuum's opacity at rho = n_H m_H of each mode.
    const double k_exp =
        arche::detail::eval_opacity(s.T, s.nH * mh[1] * kProtonMassCgs) /
        arche::detail::eval_opacity(s.T, s.nH * mh[0] * kProtonMassCgs);
    const double k_obs = r[1].k_gas / r[0].k_gas;
    if (s.cnt_column == 0.0 && std::isfinite(k_exp) &&
        std::abs(k_exp - 1.0) > 1.0e-4) {
      std::printf("[%-34s] k_gas(Comp)/k_gas(Const)=%.6f  table ratio=%.6f\n",
                  tag, k_obs, k_exp);
      if (!(std::abs(k_obs - k_exp) <= 0.1 * std::abs(k_exp - 1.0)))
        fail(std::string(tag) + ": k_gas does not follow rho = n_H m_H");
    }
    if (s.continuum_only) continue;
    if (!(dy <= kStepTol)) fail(std::string(tag) + ": end abundances differ");
    if (!(dl <= kStepTol))
      fail(std::string(tag) + ": m_H " + worst + " differs between the modes");
  }
}

// Check 7 (see the header).
void check_saha_lw(const arche::ModelRuntime& m) {
  const std::string nm = arche::model_name(m);
  using arche::MassPerH;
  int sub[2][2] = {{0, 0}, {0, 0}};  // [J_LW21 = 0, 1e5][Constant, Composition]
  for (int j = 0; j < 2; ++j) {
    for (int k = 0; k < 2; ++k) {
      arche::ModelCellPtr c = arche::model_cell_create_owned(m);
      for (int i = 0; i < arche::model_n_species(m); ++i)
        arche::model_cell_y(*c)[i] = 0.0;
      set(m, *c, "H2", 0.3);
      set(m, *c, "H+", 1.0e-6);
      set(m, *c, "e", 1.0e-6);
      set(m, *c, "He", 0.0789);
      set(m, *c, "D", 2.5e-5 - 1.0e-8);
      set(m, *c, "HD", 1.0e-8);
      set(m, *c, "Li", 4.6e-10);
      set(m, *c, "H", 1.0 - 0.6 - 1.0e-6 - 1.0e-8);
      const double T = 3000.0;
      arche::model_cell_nH(*c) = 1.0e19;
      arche::model_cell_T_K(*c) = T;
      // The Constant side pairs He/H = 0.0789 with the constant m_H, a pair the
      // collapse applications refuse; here it only gives the substep count to
      // compare with (the check is that Composition is not harder to solve).
      const MassPerH mode = k == 0 ? MassPerH::Constant : MassPerH::Composition;
      arche::model_cell_mu(*c) = arche::model_mu_from_y(*c, mode);
      arche::model_cell_gamma(*c) = arche::model_gamma_from_y(*c, T, mode);
      arche::ChemParams p = base_params(false);
      p.mass_per_h = mode;
      arche::ChemShielding sh;
      sh.zeta = 0.0;
      sh.J_LW21 = j == 0 ? 0.0 : 1.0e5;
      const arche::ChemFullRates r = arche::model_step(m, *c, 1.0e3, p, sh);
      sub[j][k] = r.status.accepted_substeps;
      if (r.solver_failed)
        fail(nm + ": Saha step failed (J_LW21 = " +
             std::to_string(sh.J_LW21) + ", mass_per_h = " +
             std::to_string(k) + ")");
    }
  }
  std::printf("[%-20s] Saha n_H=1e19 T=3000: substeps J=0 %d/%d, J_LW21=1e5 "
              "%d/%d (Constant/Composition)\n",
              nm.c_str(), sub[0][0], sub[0][1], sub[1][0], sub[1][1]);
  if (std::abs(sub[0][1] - sub[0][0]) > 1)
    fail(nm + ": Saha substeps without LW differ between the modes by more "
              "than 1");
  if (std::abs(sub[1][1] - sub[1][0]) > 1)
    fail(nm + ": Saha + LW substeps differ between the modes by more than 1");
}

}  // namespace

int main(int argc, char** argv) {
  const std::string prim_table = (argc > 1) ? argv[1] : PRIM_CHEM_TABLE;
  const std::string metal_table = (argc > 2) ? argv[2] : METAL_CHEM_TABLE;
  try {
    for (int i = 0; i < arche::model_count(); ++i) {
      const std::string nm = arche::model_registry_name(i);
      const bool metal = nm.rfind("Nakauchi2021", 0) == 0;
      arche::ModelRuntimePtr m =
          arche::model_create_owned(nm, metal ? metal_table : prim_table);
      arche::ModelCellPtr c = arche::model_cell_create_owned(*m);
      check_thermo(*m, *c);
      check_rejection(*m, *c);
      check_step_invariance(*m);
      if (!metal) check_saha_lw(*m);
    }
  } catch (const std::exception& e) {
    fail(std::string("exception: ") + e.what());
  }
  if (g_failures) {
    std::fprintf(stderr, "mass_per_h: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("mass_per_h: OK\n");
  return 0;
}
