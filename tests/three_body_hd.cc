// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// three_body_hd — CTest gate for row 50 (HD + H -> 2H + D) and its reverse, the three-body
// HD formation 2H + D -> HD + H (models/rate_kernel.h, both the primordial and the
// metal_grain kernels):
//   [a] the reverse equals the forward coefficient of row 19 (3H -> H2 + H) at every T and
//       n_H (bit for bit);
//   [b] above n_cr,HD the ratio k_fwd(50) / k_rev(50) does not depend on n_H (detailed
//       balance, a function of T only): n_H = 1e20 and 1e22 cm^-3 agree to 1e-10;
//   The value at 106 K and 1e8 cm^-3 is printed (the former construction
//   k19 K_eq(19) K_eq(50) gave 94 times k19 there).
// Reads data/primordial.h5 and data/metal_grain.h5.
#include <cmath>
#include <cstdio>

#include "half_jeans_column.h"
#include "model_traits.h"
#include "solve/chemistry.h"

namespace {
int failures = 0;
void check(bool ok, const char* what, double v) {
  std::printf("%s %s (%.6e)\n", ok ? "ok  " : "FAIL", what, v);
  if (!ok) ++failures;
}

template <class Model, class Tbl>
void run(const char* name, const Tbl& tbl) {
  constexpr int NR = Model::N_react;
  int s19 = -1, s50 = -1;
  for (int j = 0; j < NR; ++j) {
    if (tbl.reactions[j].num == 19) s19 = j;
    if (tbl.reactions[j].num == 50) s50 = j;
  }
  std::printf("[%s] slots: row 19 = %d, row 50 = %d\n", name, s19, s50);
  check(s19 >= 0 && s50 >= 0, "rows 19 and 50 present", 0.0);
  if (s19 < 0 || s50 < 0) return;
  arche::ChemParams p;
  p.T_rad = 2.725;
  p.H = 0.99;
  p.H2 = 2.0 * 1.0e-3;
  p.He = 0.0819;
  p.mass_factor_per_h_nucleus = 1.0 + 4.0 * 0.0819;
  const double mu = 1.23;
  std::array<double, 2 * NR> k{};
  double worst_a = 0.0, worst_b = 0.0;
  for (double T : {30.0, 60.0, 106.0, 300.0, 1000.0, 3000.0, 1.0e4}) {
    double ratio_hi = 0.0;
    for (double nH : {1.0e2, 1.0e8, 1.0e20, 1.0e22}) {
      arche::compute_base_rates<Model>(nH, T, mu, p, tbl, k,
                                       half_jeans_column(nH, T, mu, p.mass_factor_per_h_nucleus));
      const double kf19 = k[s19], kr50 = k[s50 + NR], kf50 = k[s50];
      worst_a = std::fmax(worst_a, kr50 == kf19 ? 0.0 : std::fabs(kr50 / kf19 - 1.0) + 1.0);
      if (nH >= 1.0e20 && kr50 > 0.0 && kf50 > 0.0) {
        const double r = kf50 / kr50;
        if (ratio_hi == 0.0) ratio_hi = r;
        else worst_b = std::fmax(worst_b, std::fabs(r / ratio_hi - 1.0));
      }
      if (T == 106.0 && nH == 1.0e8)
        std::printf("      T = 106 K, n_H = 1e8: k_rev(50) = %.4e, k_fwd(19) = %.4e cm^6 s^-1\n", kr50,
                    kf19);
    }
  }
  check(worst_a == 0.0, "[a] k_rev(50) == k_fwd(19)", worst_a);
  check(worst_b <= 1.0e-10, "[b] k_fwd(50)/k_rev(50) independent of n_H above n_cr,HD", worst_b);
}
}  // namespace

int main() {
  const auto prim = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  run<arche::Nakauchi2019>("Nakauchi2019", prim);
  const auto metal = arche::make_metal_grain_table(METAL_CHEM_TABLE);
  run<arche::Nakauchi2021>("Nakauchi2021", metal);
  std::printf(failures ? "FAILED (%d failures)\n" : "PASSED (%d failures)\n", failures);
  return failures ? 1 : 0;
}
