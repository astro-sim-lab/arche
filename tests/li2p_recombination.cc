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

// Li2+ + e- -> Li+ + photon in the assembled primordial (row 121) and metal (row 821)
// networks:
//  - against Lepp et al. (2002) Table 1, No. 11 + No. 12, evaluated at 40 digits;
//  - against the independent fits of Badnell (2006) for radiative (ApJS 167, 334) and
//    dielectronic (A&A 447, 389) recombination, which fixes the form of the exponent:
//    exp(-T/a3) in No. 12 is off by 1e2-1e4 below 1e5 K.
namespace {

struct Point {
  double T, k;  // K, cm^3 s^-1
};
constexpr Point kLepp[] = {{10., 1.654527017080822e-10},  {300., 1.869681277164650e-11},
                           {2e3, 5.536337881231375e-12},  {2e4, 1.252509241729329e-12},
                           {1e5, 4.307091836565771e-13},  {3e5, 6.910456830371384e-13},
                           {1e6, 1.043718322005152e-12},  {1e7, 1.332223526046297e-13}};

double badnell(double T) {
  const double b = 0.6916 + 0.0351 * std::exp(-6.293e5 / T);
  const double s0 = std::sqrt(T / 34.70), s1 = std::sqrt(T / 7.329e6);
  const double rr = 9.349e-11 / (s0 * std::pow(1. + s0, 1. - b) * std::pow(1. + s1, 1. + b));
  const double dr = std::pow(T, -1.5) *
                    (1.451e-4 * std::exp(-8.529e5 / T) + 5.789e-3 * std::exp(-1.056e6 / T) +
                     1.889e-5 * std::exp(-1.170e7 / T));
  return rr + dr;
}

template <class Model>
bool check(const char* name, const arche::ReactionTable<Model::N_sp, Model::N_react>& tbl,
           int row) {
  bool ok = true;
  auto rates = std::make_unique<std::array<double, 2 * Model::N_react>>();
  for (const auto& p : kLepp) {
    arche::ChemParams c;
    c.T_rad = 2.725;
    c.H = 1.0;
    c.He = 0.0833;
    c.mass_factor_per_h_nucleus = 1.0 + 4.0 * c.He;
    arche::compute_base_rates<Model>(
        100.0, p.T, 1.23, c, tbl, *rates,
        half_jeans_column(100.0, p.T, 1.23, c.mass_factor_per_h_nucleus));
    const double k = (*rates)[row - 1], reverse = (*rates)[row - 1 + Model::N_react];
    const double ratio = k / badnell(p.T);
    const bool pass = std::abs(k / p.k - 1.0) < 1e-12 && ratio > 0.4 && ratio < 1.2 &&
                      std::isfinite(reverse) && reverse >= 0.0;
    std::printf("%s T=%.0e k=%.6e k/Badnell=%.2f %s\n", name, p.T, k, ratio,
                pass ? "PASS" : "FAIL");
    ok = ok && pass;
  }
  return ok;
}

}  // namespace

int main() {
  const auto prim = arche::make_zero_metal_table("data/primordial.h5");
  const auto metal = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table("data/metal_grain.h5"));
  const bool p = check<arche::Nakauchi2019>("Nakauchi2019", prim, 121);
  const bool m = check<arche::Nakauchi2021>("Nakauchi2021", *metal, 821);
  return p && m ? 0 : 1;
}
