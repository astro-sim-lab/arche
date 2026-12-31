// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iterator>
#include <memory>

#include "half_jeans_column.h"
#include "api/arche_capi.h"
#include "model_traits.h"
#include "solve/chemistry.h"

namespace {

constexpr char kPrimTable[] = "data/primordial.h5";
constexpr char kMetalTable[] = "data/metal_grain.h5";
constexpr double kDensity = 100.0;

struct Rate {
  int slot;
  double held_rate;
};

template <class Model, std::size_t N>
bool check_rates(const char* name,
                 const arche::ReactionTable<Model::N_sp, Model::N_react>& table,
                 const std::array<Rate, N>& rows) {
  arche::ChemParams params;
  params.T_rad = 2.725;
  params.H = 0.99;
  params.H2 = 2.0e-3;
  params.He = 0.0833;
  params.mass_factor_per_h_nucleus = 1.0 + 4.0 * params.He;
  std::array<double, 2 * Model::N_react> rates{};
  bool ok = true;
  for (double T : {1.0e5, 1.0e6, 1.0e7, 1.0e8}) {
    arche::compute_base_rates<Model>(
        kDensity, T, 1.23, params, table, rates,
        half_jeans_column(kDensity, T, 1.23, params.mass_factor_per_h_nucleus));
    for (const auto& row : rows) {
      const double forward = rates[row.slot];
      const double reverse = rates[row.slot + Model::N_react];
      std::printf("%s T=%.0e slot=%d k=%.17g reverse=%.17g\n", name, T,
                  row.slot, forward, reverse);
      if (!std::isfinite(forward) || forward < 0.0 ||
          std::abs(forward / row.held_rate - 1.0) > 1.0e-9 ||
          !std::isfinite(reverse) || reverse < 0.0) {
        ok = false;
      }
    }
  }
  return ok;
}

bool check_step(const char* name, const char* table, double T) {
  using Model = std::unique_ptr<ArcheModelRuntime, decltype(&arche_model_destroy)>;
  using Cell = std::unique_ptr<ArcheModelCell, decltype(&arche_model_cell_free)>;
  Model model(arche_model_create(name, table), arche_model_destroy);
  if (!model) {
    std::fprintf(stderr, "%s: %s\n", name, arche_last_error());
    return false;
  }
  Cell cell(arche_model_cell_create(model.get()), arche_model_cell_free);
  if (!cell) {
    std::fprintf(stderr, "%s: %s\n", name, arche_last_error());
    return false;
  }

  const auto names = arche_model_species(model.get());
  const int count = arche_model_n_species(model.get());
  double* y = arche_model_cell_y(cell.get());
  const double h2 = 1.0e-3;
  const double hp = 2.0e-4;
  const double dp = 2.6e-5;
  for (int i = 0; i < count; ++i) {
    y[i] = 0.0;
    if (std::strcmp(names[i], "H") == 0) y[i] = 1.0 - 2.0 * h2 - hp;
    if (std::strcmp(names[i], "H2") == 0) y[i] = h2;
    if (std::strcmp(names[i], "H+") == 0) y[i] = hp;
    if (std::strcmp(names[i], "D+") == 0) y[i] = dp;
    if (std::strcmp(names[i], "e") == 0) y[i] = hp + dp;
    if (std::strcmp(names[i], "He") == 0) y[i] = 0.0833;
  }
  arche_model_cell_set_scalars(cell.get(), kDensity, T, 1.23, 5.0 / 3.0);

  ArcheChemParams params;
  arche_chem_params_init(&params);
  params.T_gr_K = 2.725;
  params.T_rad = 2.725;
  ArcheChemShielding shielding;
  arche_chem_shielding_init(&shielding);

  constexpr double dt = 1.0;
  ArcheChemFullRates r{};
  const int rc = arche_model_step(model.get(), cell.get(), dt, &params,
                                  &shielding, &r);
  if (rc != ARCHE_OK) std::printf("API error: %s\n", arche_last_error());
  double nH, T_out, mu, gamma;
  arche_model_cell_get_scalars(cell.get(), &nH, &T_out, &mu, &gamma);
  const double outputs[] = {
      nH, T_out, mu, gamma,
      r.Lambda_net, r.Lambda_line, r.Lambda_cnt, r.Lambda_chem,
      r.Gamma_CR, r.Gamma_X, r.Lambda_H2, r.Lambda_HD, r.Lambda_Lya,
      r.Lambda_CO, r.Lambda_OH, r.Lambda_H2O, r.Lambda_CII, r.Lambda_CI,
      r.Lambda_OI, r.Lambda_gr, r.Lambda_gas, r.k_gas, r.k_gr,
      r.tau_cnt, r.esc_cnt, r.T_gr_K, r.completed_time,
  };
  const auto finite = [](double x) { return std::isfinite(x); };
  const bool finite_outputs =
      std::all_of(std::begin(outputs), std::end(outputs), finite) &&
      std::all_of(y, y + count, finite);
  std::printf("%s T=%.2e rc=%d solver_failed=%d failure_reason=%d last_failure=%d "
              "completed_time=%.17g T_out=%.17g finite=%d\n",
              name, T, rc, r.solver_failed, r.failure_reason, r.last_failure,
              r.completed_time, T_out, finite_outputs);
  return rc == ARCHE_OK && r.solver_failed == 0 && r.completed_time == dt &&
         finite_outputs;
}

}  // namespace

int main() {
  const auto prim = arche::make_zero_metal_table(kPrimTable);
  const auto prim_min = arche::make_minimal_table(kPrimTable);
  const auto metal = std::make_unique<arche::MetalGrainTable>(
      arche::make_metal_grain_table(kMetalTable));
  const auto metal_min = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(*metal));

  // Each fit A (T/300 K)^b exp(T/T0) at its minimum T = -b T0, and the GA08
  // No. 39 polynomial at 10^4 K [cm^3 s^-1], to 12 significant digits.
  const std::array prim_rows{
      Rate{28, 5.82067645789e-8},  Rate{32, 6.54863334411e-11},
      Rate{56, 1.60900000000e-9},  Rate{88, 7.60200416698e-8},
      Rate{122, 6.83394477349e-8}, Rate{123, 4.19983668020e-8},
  };
  auto metal_rows = prim_rows;
  metal_rows[4].slot = 822;
  metal_rows[5].slot = 823;
  // The primordial minimal network has no full-to-compact table: its rate
  // kernel writes row 57 to compact slot 12 (models/rate_kernel.h).
  constexpr int prim_min_hd = 12;
  const std::array prim_min_rows{Rate{prim_min_hd, prim_rows[2].held_rate}};
  constexpr int metal_min_hd = arche::metal_grain_minimal::kFullToCompact[56];
  static_assert(metal_min_hd >= 0);
  const std::array metal_min_rows{Rate{metal_min_hd, prim_rows[2].held_rate}};

  int failures = 0;
  failures += !check_rates<arche::Nakauchi2019>("prim", prim, prim_rows);
  failures += !check_rates<arche::Nakauchi2019_Minimal>("prim_min", prim_min, prim_min_rows);
  failures += !check_rates<arche::Nakauchi2021>("metal", *metal, metal_rows);
  failures += !check_rates<arche::Nakauchi2021_Minimal>("metal_min", *metal_min, metal_min_rows);
  failures += !check_step("Nakauchi2019", kPrimTable, 1.0e7);
  failures += !check_step("Nakauchi2019_Minimal", kPrimTable, 1.0e7);
  failures += !check_step("Nakauchi2021", kMetalTable, 1.0e7);
  failures += !check_step("Nakauchi2021_Minimal", kMetalTable, 1.0e7);
  failures += !check_step("Nakauchi2021", kMetalTable, 4.4e6);
  return failures != 0;
}
