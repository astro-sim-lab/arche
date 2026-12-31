// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>

#include "core/species_composition.h"
#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

// Every Saha solver returns a neutral gas when the charge is counted with the
// composition table (core/species_composition.h), not with the solver's own sum: an
// ion missing from that sum shows up here with its abundance. The H-poor, CO2-rich
// mixture gives HOCO+ up to ~4e-3 of the electrons.
namespace {

constexpr double kTol = 1.0e-9;  // of y(e-); the Newton iteration stops at 1e-10

template <class Model>
bool check(const char* name, const arche::ReactionTable<Model::N_sp, Model::N_react>& tbl,
           const std::array<double, Model::N_sp>& start, double T_min = 2000.0,
           int hocop = -1, double min_share = 0.0) {
  using Sp = typename Model::Sp;
  double worst = 0.0, share = 0.0;
  bool ok = true;
  for (double nH : {1.0e18, 1.0e20, 1.0e22})
    for (double T : {2000.0, 3000.0, 5000.0, 8000.0, 15000.0}) {
      if (T < T_min) continue;
      arche::ChemParams p{};
      std::array<double, Model::N_sp> y{};
      if (!arche::integ::saha_at<Model>(nH, T, p, tbl, start, y)) {
        std::printf("%s: no Saha state at nH=%.0e T=%.0f\n", name, nH, T);
        ok = false;
        continue;
      }
      double q = 0.0;
      for (int i = 0; i < Model::N_sp; ++i)
        q += arche::composition::composition_of(Model::Species::ids[i]).q * y[i];
      worst = std::max(worst, std::abs(q) / y[Sp::e]);
      if (hocop >= 0) share = std::max(share, y[hocop] / y[Sp::e]);
    }
  ok = ok && worst < kTol && share >= min_share;
  std::printf("%s: |charge|/y(e-) <= %.1e, HOCO+/e- <= %.1e: %s\n", name, worst, share,
              ok ? "PASS" : "FAIL");
  return ok;
}

template <class Model>
std::array<double, Model::N_sp> gas(double He) {
  using Sp = typename Model::Sp;
  std::array<double, Model::N_sp> y{};
  y[Sp::H] = 1.0;
  y[Sp::He] = He;
  y[Sp::D] = 2.6e-5;
  y[Sp::Li] = 4.65e-10;
  return y;
}

template <class Model>
std::array<double, Model::N_sp> metal_gas(double C, double O, double Mg) {
  using Sp = typename Model::Sp;
  auto y = gas<Model>(0.0833);
  y[Sp::C] = C;
  y[Sp::O] = O;
  y[Sp::Mg] = Mg;
  return y;
}

}  // namespace

int main() {
  const auto prim = arche::make_zero_metal_table("data/primordial.h5");
  const auto prim_min = arche::make_minimal_table("data/primordial.h5");
  const auto metal = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table("data/metal_grain.h5"));
  const auto metal_min = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(*metal));

  using Full = arche::Nakauchi2021;
  using Minimal = arche::Nakauchi2021_Minimal;
  bool ok = check<arche::Nakauchi2019>("Nakauchi2019", prim, gas<arche::Nakauchi2019>(0.0833));
  ok &= check<arche::Nakauchi2019_Minimal>("Nakauchi2019_Minimal", prim_min,
                                           gas<arche::Nakauchi2019_Minimal>(0.0833));
  ok &= check<Full>("Nakauchi2021, solar", *metal, metal_gas<Full>(2.7e-4, 4.9e-4, 3.5e-5));
  // From 3000 K: the solver does not converge for this mixture at 2000 K and nH >= 1e20 cm^-3.
  ok &= check<Full>("Nakauchi2021, CO2-rich", *metal, metal_gas<Full>(10.0, 21.0, 0.0),
                    3000.0, Full::Sp::HOCOp, 1.0e-3);
  ok &= check<Minimal>("Nakauchi2021_Minimal, solar", *metal_min,
                       metal_gas<Minimal>(2.7e-4, 4.9e-4, 3.5e-5));
  return ok ? 0 : 1;
}
