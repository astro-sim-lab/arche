// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <array>
#include <cmath>
#include <cstdio>

#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

// Radiative recombinations H+ + e (row 2), He+ + e (row 4) and He++ + e
// (row 6) in the full networks, alone and together, without and with the
// cosmic-ray production terms and the photon reverses.  Below nH = 1e13 cm^-3 the chemical heat
// excludes the ion changes of these reactions and of the cosmic-ray
// channels, so a step made only of them heats nothing; from 1e13 cm^-3 the
// heat is the net ion changes times the ionization energies
// (H 2.18e-11, He 3.94e-11, He + He+ 12.66e-11 erg).
// dy(H+) = -R2 + C_H, dy(He+) = -R4 + R6 + C_He, dy(He++) = -R6, with
// R_i = (k_i y_ion y_e nH - k_rev,i y_product) dt the net recombinations and C the
// cosmic-ray production per H nucleus.
template <class Model>
int check_heat() {
  using Sp = typename Model::Sp;
  constexpr double E_H = 2.18e-11, E_He = 3.94e-11, E_HeHep = 12.66e-11;  // erg
  struct Case {
    bool r2, r4, r6, cr, rev;
  };
  const Case cases[] = {
      {true, false, false, false, false}, {false, true, false, false, false},
      {false, false, true, false, false}, {false, true, true, false, false},
      {true, true, true, false, false},   {true, true, true, true, false},
      {false, false, true, true, false},  {true, false, false, false, true},
      {false, true, false, false, true},  {false, false, true, false, true},
      {true, true, true, true, true}};
  std::array<double, Model::N_sp> y{};
  y[Sp::H] = 0.7;
  y[Sp::H2] = 0.05;
  y[Sp::Hp] = 0.25;
  y[Sp::He] = 0.03125;
  y[Sp::Hep] = y[Sp::Hepp] = 0.03125;
  y[Sp::e] = 0.34375;
  constexpr double dt = 0.01;  // s
  constexpr double mH = arche::kMassPerHConstant;
  using Hp = typename Model::cooling::Hp_producers;
  using Hep = typename Model::cooling::Hep_producers;
  using cidx = typename Model::cooling::rate_idx;
  int failures = 0;
  for (const auto& c : cases)
    for (double nH : {16.0, 0.99e13, 1e13}) {
      std::array<double, 2 * Model::N_react> k{};
      if (c.r2) k[cidx::Hp_rec_caseB] = 1e-12;  // cm^3 s^-1
      if (c.r4) k[cidx::Hep_rec] = 2e-12;
      if (c.r6) k[cidx::Hepp_rec_caseB] = 3e-12;
      if (c.rev) {  // s^-1; larger and smaller than the forward rates over the nH here
        if (c.r2) k[cidx::Hp_rec_caseB + Model::N_react] = 3e-10;
        if (c.r4) k[cidx::Hep_rec + Model::N_react] = 5e-10;
        if (c.r6) k[cidx::Hepp_rec_caseB + Model::N_react] = 7e-10;
      }
      double cH = 0.0, cHe = 0.0;  // s^-1 per H nucleus x dt
      if (c.cr) {
        k[Hp::H_CR] = 4e-9;  // s^-1
        k[Hp::H_CRph] = 5e-9;
        k[Hp::H2_CR_ch1] = 6e-9;
        if constexpr (Hp::H2_CR_ch2 >= 0) k[Hp::H2_CR_ch2] = 7e-9;
        k[Hep::He_CR] = 8e-9;
        k[Hep::He_CRph] = 9e-9;
        cH = (k[Hp::H_CR] + k[Hp::H_CRph]) * y[Sp::H] * dt +
             (k[Hp::H2_CR_ch1] + (Hp::H2_CR_ch2 >= 0 ? k[Hp::H2_CR_ch2] : 0.0)) *
                 y[Sp::H2] * dt;
        cHe = (k[Hep::He_CR] + k[Hep::He_CRph]) * y[Sp::He] * dt;
      }
      const double F2 = k[cidx::Hp_rec_caseB] * y[Sp::Hp] * y[Sp::e] * nH * dt;
      const double F4 = k[cidx::Hep_rec] * y[Sp::Hep] * y[Sp::e] * nH * dt;
      const double F6 = k[cidx::Hepp_rec_caseB] * y[Sp::Hepp] * y[Sp::e] * nH * dt;
      const double B2 = k[cidx::Hp_rec_caseB + Model::N_react] * y[Sp::H] * dt;
      const double B4 = k[cidx::Hep_rec + Model::N_react] * y[Sp::He] * dt;
      const double B6 = k[cidx::Hepp_rec_caseB + Model::N_react] * y[Sp::Hep] * dt;
      const double R2 = F2 - B2, R4 = F4 - B4, R6 = F6 - B6;
      std::array<double, Model::N_sp> dy{};
      dy[Sp::Hp] = -R2 + cH;
      dy[Sp::Hep] = -R4 + R6 + cHe;
      dy[Sp::Hepp] = -R6;
      dy[Sp::e] = -(R2 + R4 + R6);
      double lambda = 0.0;
      arche::compute_chemistry_cooling<Model>(
          y, dy, k, nH, 3e4, dt, arche::H2HeatNcr::Omukai2000, nullptr, mH, lambda);
      const double energy = lambda * mH * arche::phys::m_p * dt;  // erg per H nucleus
      const double expected =
          nH < 1e13 ? 0.0 : E_H * dy[Sp::Hp] + E_He * dy[Sp::Hep] + E_HeHep * dy[Sp::Hepp];
      const double scale = E_H * (F2 + B2 + cH) +
                           E_He * (F4 + B4 + F6 + B6 + cHe) + E_HeHep * (F6 + B6);
      if (!(std::abs(energy - expected) <= 1e-12 * scale)) {
        std::printf("%d species, rows %d%d%d cr=%d rev=%d, nH=%g cm^-3: got %g, expected %g erg\n",
                    int(Model::N_sp), c.r2, c.r4, c.r6, c.cr, c.rev, nH, energy, expected);
        ++failures;
      }
    }
  return failures;
}

int main() {
  return check_heat<arche::Nakauchi2019>() + check_heat<arche::Nakauchi2021>();
}
