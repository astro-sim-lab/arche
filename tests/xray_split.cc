// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// xray_split.cc — CTest gate (ARCHE_XRAY builds only) for the wiring of
// xray::ionization_rates into chem_full_step (solve/chemistry.h apply_photo_split), on the
// 23-species primordial network at the free-fall state n_H = 1.0e3 cm^-3, T = 228 K
// (z = 20; atomic gas, y(H) = 0.999, y(He) = 0.0819 per H nucleus).
//   One call of dt = 1e3 s with zeta_X = 1e-12 s^-1 (E_X = 300 eV) against the same call
//   with zeta_X = 0: the extra H+ and He+ equal y_H [1 - exp(-zeta_eff,H dt)] and
//   y_He [1 - exp(-zeta_eff,He dt)] with the rates of ionization_rates at the start state,
//   relative 1e-3 (over 1e3 s recombination and charge exchange move less than that), and
//   the extra electrons their sum to 1e-3.  Exchanging the abundances of the cross terms
//   (the form before the fix, or y_H and y_He swapped) changes the extra H+ by a factor 8.
// Abundances are per H nucleus.  Reads data/primordial.h5.
#include <array>
#include <cmath>
#include <cstdio>

#include "cooling/xray_secondary.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "thermo/eos.h"

using M = arche::Nakauchi2019;
using Sp = M::Sp;

int main() {
#ifndef ARCHE_XRAY
  std::printf("xray_split: needs ARCHE_XRAY\n");
  return 1;
#else
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  const std::array<double, M::N_sp> y0 = {
      9.989889e-01, 5.038704e-04, 3.250088e-06, 3.249987e-06, 1.569501e-15,
      7.059401e-15, 1.868389e-13, 8.188800e-02, 4.369091e-29, 2.298454e-28,
      2.156918e-17, 2.513955e-05, 1.303820e-07, 6.781716e-11, 4.230376e-20,
      5.992125e-18, 4.310340e-10, 4.857932e-20, 3.396600e-11, 4.909923e-21,
      4.814549e-21, 0.0, 0.0};
  const double nH = 1001.2604864192095, T = 227.71165850645585;
  auto make_cell = [&]() {
    arche::ChemCell<M> c;
    c.state.y = y0;
    c.state.nH = nH;
    c.state.T_K = T;
    auto ec = arche::thermo::make_eos_composition<M>(y0, arche::kMassPerHConstant);
    c.state.mu = arche::thermo::mean_molecular_weight(ec);
    c.state.gamma = arche::thermo::adiabatic_index(ec, T);
    return c;
  };
  arche::ChemParams p{};
  p.T_rad = 57.225;
  const double dt = 1.0e3, zeta_X = 1.0e-12, E_X = 300.0;
  arche::ChemShielding off{}, on{};
  on.zeta_X = zeta_X;
  on.E_X_eV = E_X;
  auto c0 = make_cell();
  auto r0 = arche::chem_full_step<M>(c0, dt, p, off, tbl);
  auto c1 = make_cell();
  auto r1 = arche::chem_full_step<M>(c1, dt, p, on, tbl);
  int fail = 0;
  auto check = [&](bool ok, const char* what, double v) {
    std::printf("%s %s (%.3e)\n", ok ? "ok  " : "FAIL", what, v);
    if (!ok) ++fail;
  };
  check(!r0.solver_failed && !r1.solver_failed, "both calls succeed", dt);
  // x_e as apply_photo_split forms it (He nuclei per H nucleus: He + He+ + He++).
  const double yHe_nuc = y0[Sp::He] + y0[Sp::Hep] + y0[Sp::Hepp];
  const double xe = std::fmin(1.0, std::fmax(0.0, y0[Sp::e] / (1.0 + yHe_nuc)));
  const arche::xray::IonizationRates xr =
      arche::xray::ionization_rates(zeta_X, E_X, y0[Sp::H], y0[Sp::He], xe);
  const double dH = y0[Sp::H] * -std::expm1(-xr.zeta_eff_H * dt);
  const double dHe = y0[Sp::He] * -std::expm1(-xr.zeta_eff_He * dt);
  const double gH = c1.state.y[Sp::Hp] - c0.state.y[Sp::Hp];
  const double gHe = c1.state.y[Sp::Hep] - c0.state.y[Sp::Hep];
  const double ge = c1.state.y[Sp::e] - c0.state.y[Sp::e];
  std::printf("      extra H+ %.6e (expected %.6e), He+ %.6e (%.6e), e %.6e\n", gH, dH, gHe,
              dHe, ge);
  check(std::abs(gH / dH - 1.0) < 1e-3, "extra H+ = y_H (1 - exp(-zeta_eff,H dt))",
        std::abs(gH / dH - 1.0));
  check(std::abs(gHe / dHe - 1.0) < 1e-3, "extra He+ = y_He (1 - exp(-zeta_eff,He dt))",
        std::abs(gHe / dHe - 1.0));
  check(std::abs(ge / (dH + dHe) - 1.0) < 1e-3, "extra electrons = extra H+ + He+",
        std::abs(ge / (dH + dHe) - 1.0));
  check(r1.Gamma_X > 0.0, "Gamma_X > 0", r1.Gamma_X);
  std::printf("%d failure(s)\n", fail);
  return fail == 0 ? 0 : 1;
#endif
}
