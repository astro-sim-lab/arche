// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>

#include "half_jeans_column.h"
#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

// Reverses of the reactions that leave an excited H or D atom, in both full networks: rows 15,
// 64, 65, 82 (mutual neutralization) and 17, 62 (H2+, HD+ + e).  With R = k_rev / k_fwd:
//  [a] thermodynamic cycles, which hold in and out of LTE because the isotope variants carry
//      the same entrance-state weight:
//        R_82 R_52 = R_15,  R_65 = R_64 R_52,  R_65 R_66 = R_15,  R_62 R_72 = R_17
//      (52: D + H+ <-> D+ + H, 66: H- + D <-> H + D-, 72: H2+ + D <-> H + HD+);
//  [b] R at low density over R in a Planck field at T (LTE, weight 1) is the weight formed
//      from the level populations of hydrogen_excitation::solve.
//      The states have J_LW21 = 1e3, whose photons lift the levels above LTE at 3000 K.
namespace {

namespace hx = arche::hydrogen_excitation;
constexpr double kMassPerH = 1.3333;
constexpr double kMu = 1.23;

template <class Model, class Table>
double ratio(const Table& tbl, int row, double nH, double T, double ye,
             const std::array<double, 10>& photons) {
  static auto k = std::make_unique<std::array<double, 2 * Model::N_react>>();
  arche::ChemParams c;
  c.T_rad = 2.725;
  c.H = 1.0;
  c.He = 0.0833;
  c.electron_fraction = ye;
  c.mass_factor_per_h_nucleus = kMassPerH;
  c.h_line_photons = photons;
  arche::compute_base_rates<Model>(nH, T, kMu, c, tbl, *k,
                                   half_jeans_column(nH, T, kMu, kMassPerH));
  return (*k)[row - 1 + Model::N_react] / (*k)[row - 1];
}

std::array<double, 10> planck(double T) {
  std::array<double, 10> q;
  for (unsigned i = 0; i < hx::lines.size(); ++i)
    q[i] = 1. / std::expm1((hx::energy(hx::lines[i].upper + 1) -
                            hx::energy(hx::lines[i].lower + 1)) /
                           (arche::phys::k_B_eV * T));
  return q;
}

template <class Model, class Table>
int check(const char* name, const Table& tbl) {
  int bad = 0;
  auto report = [&](bool ok, const char* what, double T, double nH,
                    double value) {
    std::printf("%s %s T=%.0f n_H=%.0e %s: %.6e\n", ok ? "PASS" : "FAIL", name,
                T, nH, what, value);
    bad += !ok;
  };
  const auto lw = hx::photon_occupations(1.e3, arche::LwSpectrum::Flat, 0.);
  for (const double T : {3000., 6500., 9000.}) {
    for (const double nH : {1.e2, 1.e6}) {
      constexpr double ye = 1.e-3;
      auto low = [&](int row) { return ratio<Model>(tbl, row, nH, T, ye, lw); };
      auto lte = [&](int row) {
        return ratio<Model>(tbl, row, nH, T, 0., planck(T));
      };
      auto cycles = [&](auto R, const char* state) {
        const std::array<double, 4> c{
            R(82) * R(52) / R(15), R(64) * R(52) / R(65), R(65) * R(66) / R(15),
            R(62) * R(72) / R(17)};
        for (const double v : c)
          report(std::abs(v - 1.) < 1.e-2, state, T, nH, v);
      };
      cycles(lte, "[a] cycle, LTE");
      cycles(low, "[a] cycle, low density");

      const double rho = nH * kMassPerH * arche::phys::m_p;
      const double jeans =
          std::sqrt(arche::phys::pi * arche::phys::k_B * T /
                    (arche::phys::G * kMu * arche::phys::m_p * rho));
      const auto atom = hx::solve(
          T, nH, nH * ye, .5 * jeans,
          std::sqrt(3. * arche::phys::pi / (32. * arche::phys::G * rho)), lw);
      auto b = [&](int n) {
        return atom.partition * atom.x[n - 1] / (n * n) *
               std::exp(hx::energy(n) / (arche::phys::k_B_eV * T));
      };
      const double mn = b(1) * (1.1e-5 * b(1) + .025 * b(2) + .974989 * b(3));
      const double dr = b(1) * b(2);
      for (const int row : {15, 64, 65, 82}) {
        const double v = low(row) / lte(row) / mn;
        report(std::abs(v - 1.) < 1.e-5, "[b] neutralization / weight", T, nH,
               v);
      }
      for (const int row : {17, 62}) {
        const double v = low(row) / lte(row) / dr;
        report(std::abs(v - 1.) < 1.e-5, "[b] recombination / weight", T, nH,
               v);
      }
      report(std::abs(mn - 1.) > .5 && std::abs(dr - 1.) > .5,
             "[b] weight not 1", T, nH, mn);
    }
  }
  return bad;
}

}  // namespace

int main() {
  const auto prim = arche::make_zero_metal_table("data/primordial.h5");
  const auto metal = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table("data/metal_grain.h5"));
  const int bad = check<arche::Nakauchi2019>("Nakauchi2019", prim) +
                  check<arche::Nakauchi2021>("Nakauchi2021", *metal);
  std::printf("%d failures\n", bad);
  return bad != 0;
}
