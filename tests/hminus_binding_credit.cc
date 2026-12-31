// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// hminus_binding_credit — CTest gate for the H- binding credit of the chemistry heat
// (solve/chemreact.h compute_chemistry_cooling, ChemCoolingTerms::hminus_binding; used
// with ContEmission::abundances and abundances_tau).  On the 23-species primordial network, at a fixed state
// with H- present and the rate coefficients of the base-rate kernel, the chemistry heat
// with the credit minus the heat without it equals -0.754 eV x k(H- + H -> H2 + e) y(H-)
// y(H) n_H / (mH m_p) [erg g^-1 s^-1] to 1e-12 (relative) below n_H = 1e13 cm^-3, for the
// Omukai2000 and Cascade choices of h2heat_ncr, and is exactly zero at and above
// 1e13 cm^-3 and without the flag.  Abundances are per H nucleus.  Reads data/primordial.h5.
#include <array>
#include <cmath>
#include <cstdio>

#include "half_jeans_column.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

using M = arche::Nakauchi2019;
using Sp = M::Sp;

int main() {
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  int failures = 0;
  auto check = [&](bool ok, const char* what, double v) {
    std::printf("%s %s (%.3e)\n", ok ? "ok  " : "FAIL", what, v);
    if (!ok) ++failures;
  };
  std::array<double, M::N_sp> y{};
  y[Sp::H] = 0.9;
  y[Sp::H2] = 0.05;
  y[Sp::e] = 1.0e-6;
  y[Sp::Hp] = 1.0e-6;
  y[Sp::Hm] = 1.0e-10;
  y[Sp::He] = 0.0819;
  const std::array<double, M::N_sp> dy{};  // no net change: only the rate terms act
  const double T = 3500.0, mH = arche::kMassPerHConstant;
  arche::ChemParams p{};
  p.T_rad = 54.5;
  const arche::H2HeatNcr ncrs[2] = {arche::H2HeatNcr::Omukai2000,
                                    arche::H2HeatNcr::Cascade};
  for (double nH : {1.0e10, 1.0e12, 1.0e13, 1.0e15}) {
    std::array<double, 2 * M::N_react> k{};
    arche::ChemParams pk = p;
    pk.H = y[Sp::H];
    pk.H2 = 2.0 * y[Sp::H2];
    pk.He = y[Sp::He];
    arche::compute_base_rates<M>(nH, T, 1.22, pk, tbl, k, half_jeans_column(nH, T, 1.22));  // mu: any fixed value
    const double rtHm =
        k[M::cooling::rate_idx::Hm_H_to_H2_e] * y[Sp::Hm] * y[Sp::H];
    const double expect = nH < 1.0e13 ? -0.754 * 1.60219e-12 * rtHm * nH /
                                            (mH * arche::phys::m_p)
                                      : 0.0;
    for (auto ncr : ncrs) {
      double L0 = 0.0, L1 = 0.0;
      arche::compute_chemistry_cooling<M>(y, dy, k, nH, T, 1.0, ncr,
                                          &p.h2heat_cascade, mH, L0, false);
      arche::compute_chemistry_cooling<M>(y, dy, k, nH, T, 1.0, ncr,
                                          &p.h2heat_cascade, mH, L1, true);
      const double d = L1 - L0;
      const bool ok = expect == 0.0 ? d == 0.0
                                    : std::abs(d / expect - 1.0) <= 1.0e-12;
      char what[160];
      std::snprintf(what, sizeof what,
                    "n_H = %.0e cm^-3, %s: credit = -0.754 eV x R(H- -> H2) "
                    "below 1e13, 0 above",
                    nH, ncr == arche::H2HeatNcr::Cascade ? "cascade" : "omukai2000");
      check(ok, what, d);
    }
  }
  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
