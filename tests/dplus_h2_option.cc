// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// dplus_h2_option — CTest gate for ChemParams::dplus_h2_rate, the rate coefficient of
// D+ + H2 -> H+ + HD (ratelaw::prim::r56_Dp_H2_to_Hp_HD, network row 57), in the four
// networks that have the row: Nakauchi2019, Nakauchi2019_Minimal, Nakauchi2021 and
// Nakauchi2021_Minimal.  For each, at T = 10-1e4 K and n_H = 1e2, 1e8 cm^-3:
//   [a] ga08 (the default): the forward coefficient of the row is the Glover & Abel
//       (2008) No. 39 fit, (0.417 + 0.846 lg T - 0.137 lg^2 T) 1e-9 cm^3 s^-1, written
//       out below (relative 1e-14: the bit-for-bit check against the code before the
//       option is the collapse runs of the pull request, since a compiler may contract
//       the expression differently here);
//   [b] constant, langevin and faure2024: the forward coefficient is 1.6e-9, 2.1e-9 and
//       1.5e-9 cm^3 s^-1 exactly;
//   [c] the reverse, HD + H+ -> D+ + H2, follows from detailed balance with the forward
//       row: k_fwd / k_rev is the same for all four choices (relative 1e-12), so the
//       reverse changes by the ratio of the forwards;
//   [d] the row HD + H+ -> H2 + D+ of the full networks (the separate GA08 No. 41 fit)
//       carries no forward rate in any choice;
//   [e] ChemParams{}.dplus_h2_rate == ga08 and the enumeration value of ga08 is 0 (a
//       zeroed C struct gives the default); chem_full_step rejects a cast value with
//       std::invalid_argument naming dplus_h2_rate (T_rad is set, so that no earlier
//       check of the parameters throws); the reader of the collapse applications:
//       unset, "ga08" -> ga08, the three names -> their choice.
// Reads data/primordial.h5 and data/metal_grain.h5.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>

#include "half_jeans_column.h"
#include "collapse_driver.h"
#include "model_traits.h"
#include "solve/chemistry.h"

using arche::DplusH2Rate;
using arche::SpId;

namespace {

int g_fail = 0;

void check(bool ok, const char* what, double v) {
  std::printf("%s %s (%.6e)\n", ok ? "ok  " : "FAIL", what, v);
  if (!ok) ++g_fail;
}

double ga08_39(double T) {  // [cm^3 s^-1]
  const double lg = std::log10(T);
  return (0.417 + 0.846 * lg - 0.137 * lg * lg) * 1.0e-9;
}

// Slot of the reaction with the given reactants and products (any order), or -1.  A row
// stores its species right-aligned in three slots, the vacant ones (index N_sp) first.
template <class Model, class Tbl>
int find_row(const Tbl& tbl, SpId r1, SpId r2, SpId p1, SpId p2) {
  using S = typename Model::Species;
  auto pair_is = [](const std::array<int, 3>& v, int a, int b) {
    int n = 0, x[2] = {-1, -1};
    for (int s : v)
      if (s < Model::N_sp) {
        if (n < 2) x[n] = s;
        ++n;
      }
    return n == 2 && ((x[0] == a && x[1] == b) || (x[0] == b && x[1] == a));
  };
  for (int j = 0; j < Model::N_react; ++j) {
    const auto& r = tbl.reactions[j];
    if (pair_is(r.reactants, S::local(r1), S::local(r2)) &&
        pair_is(r.products, S::local(p1), S::local(p2)))
      return j;
  }
  return -1;
}

template <class Model, class Tbl>
void run(const char* name, const Tbl& tbl, bool has_row59) {
  constexpr int NR = Model::N_react;
  std::printf("[%s]\n", name);
  const int j57 = find_row<Model>(tbl, SpId::H2, SpId::Dp, SpId::Hp, SpId::HD);
  const int j59 = find_row<Model>(tbl, SpId::Hp, SpId::HD, SpId::H2, SpId::Dp);
  check(j57 >= 0, "row D+ + H2 -> H+ + HD present", j57);
  check(has_row59 == (j59 >= 0), "row HD + H+ -> H2 + D+ present only in the full networks", j59);
  if (j57 < 0) return;
  arche::ChemParams p;
  p.T_rad = 2.725;
  p.H = 0.99;
  p.H2 = 2.0 * 1.0e-3;
  p.He = 0.0819;
  p.mass_factor_per_h_nucleus = 1.0 + 4.0 * 0.0819;
  const double mu = 1.23;
  std::array<double, 2 * NR> kg{}, kc{};
  struct Choice { DplusH2Rate r; double k; const char* name; };
  const Choice fixed[3] = {{DplusH2Rate::constant, 1.6e-9, "constant"},
                           {DplusH2Rate::langevin, 2.1e-9, "langevin"},
                           {DplusH2Rate::faure2024, 1.5e-9, "faure2024"}};
  double wa = 0.0, wb = 0.0, wc = 0.0, w59 = 0.0;
  for (double T : {10.0, 20.0, 30.0, 50.0, 100.0, 300.0, 1000.0, 1.0e4}) {
    for (double nH : {1.0e2, 1.0e8}) {
      p.dplus_h2_rate = DplusH2Rate::ga08;
      arche::compute_base_rates<Model>(nH, T, mu, p, tbl, kg, half_jeans_column(nH, T, mu));
      wa = std::fmax(wa, std::fabs(kg[j57] / ga08_39(T) - 1.0));
      if (j59 >= 0) w59 = std::fmax(w59, std::fabs(kg[j59]));
      const double qg = kg[j57] / kg[j57 + NR];
      for (const Choice& c : fixed) {
        p.dplus_h2_rate = c.r;
        arche::compute_base_rates<Model>(nH, T, mu, p, tbl, kc, half_jeans_column(nH, T, mu));
        wb = std::fmax(wb, kc[j57] == c.k ? 0.0 : 1.0);
        wc = std::fmax(wc, std::fabs(kc[j57] / kc[j57 + NR] / qg - 1.0));
        if (j59 >= 0) w59 = std::fmax(w59, std::fabs(kc[j59]));
      }
    }
  }
  check(wa <= 1.0e-14, "[a] ga08: forward = GA08 No. 39 fit", wa);
  check(wb == 0.0, "[b] constant, langevin, faure2024: forward = 1.6e-9, 2.1e-9, 1.5e-9", wb);
  check(wc <= 1.0e-12, "[c] k_fwd / k_rev independent of the choice (detailed balance)", wc);
  if (j59 >= 0) check(w59 == 0.0, "[d] row HD + H+ -> H2 + D+ has no forward rate", w59);
  // The values at 20, 50 and 100 K, for the record.
  p.dplus_h2_rate = DplusH2Rate::ga08;
  for (double T : {20.0, 50.0, 100.0}) {
    arche::compute_base_rates<Model>(1.0e4, T, mu, p, tbl, kc, half_jeans_column(1.0e4, T, mu));
    std::printf("      T = %g K: k_fwd = %.4e, k_rev = %.4e cm^3 s^-1\n", T, kc[j57],
                kc[j57 + NR]);
  }
}

}  // namespace

int main() {
  const auto prim = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  run<arche::Nakauchi2019>("Nakauchi2019", prim, true);
  const auto pmin = arche::make_minimal_table(PRIM_CHEM_TABLE);
  run<arche::Nakauchi2019_Minimal>("Nakauchi2019_Minimal", pmin, false);
  const auto metal = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table(METAL_CHEM_TABLE));
  run<arche::Nakauchi2021>("Nakauchi2021", *metal, true);
  const auto mmin = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(*metal));
  run<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *mmin, false);

  std::printf("[e] default, rejection, reader\n");
  check(arche::ChemParams{}.dplus_h2_rate == DplusH2Rate::ga08 &&
            static_cast<int>(DplusH2Rate::ga08) == 0,
        "ChemParams{}.dplus_h2_rate == ga08 == 0", 0.0);
  {
    using M = arche::Nakauchi2019;
    arche::ChemParams p;
    p.T_rad = 57.2;  // set, so that the step reaches the dplus_h2_rate check
    p.dplus_h2_rate = static_cast<DplusH2Rate>(7);
    arche::ChemShielding sh;
    arche::ChemCell<M> cell{};
    cell.state.nH = 1.0e2;
    cell.state.T_K = 40.0;
    bool threw = false;
    try {
      (void)arche::chem_full_step<M>(cell, 1.0e2, p, sh, prim);
    } catch (const std::invalid_argument& e) {
      threw = std::strstr(e.what(), "dplus_h2_rate") != nullptr;
    }
    check(threw, "cast value 7 throws std::invalid_argument naming dplus_h2_rate", 0.0);
  }
  const char* names[5] = {nullptr, "ga08", "constant", "langevin", "faure2024"};
  const DplusH2Rate want[5] = {DplusH2Rate::ga08, DplusH2Rate::ga08, DplusH2Rate::constant,
                               DplusH2Rate::langevin, DplusH2Rate::faure2024};
  for (int i = 0; i < 5; ++i) {
    if (names[i]) setenv("TEST_DPLUS_H2_RATE", names[i], 1);
    else unsetenv("TEST_DPLUS_H2_RATE");
    check(collapse_driver::dplus_h2_rate_from_env("TEST_DPLUS_H2_RATE", false) == want[i],
          names[i] ? names[i] : "reader: unset", i);
  }
  std::printf(g_fail ? "FAILED (%d failures)\n" : "PASSED (%d failures)\n", g_fail);
  return g_fail ? 1 : 0;
}
