// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <memory>

#include "half_jeans_column.h"
#include "solve/chemistry.h"

namespace {

using arche::MetalGrainTable;
using arche::Nakauchi2021;
namespace phys = arche::phys;

constexpr int kN = Nakauchi2021::N_react;
constexpr std::array<int, 2> kSlots = {229, 539};
using Rates = std::array<double, 2 * kN>;

int failures = 0;

void check(bool ok, const char* what, int slot, double T) {
  if (ok) return;
  std::printf("FAIL row %d at %.12g K: %s\n", slot + 1, T, what);
  ++failures;
}

Rates rates_at(const MetalGrainTable& table, double T) {
  arche::ChemParams p{};
  p.T_rad = 2.725;
  p.T_gr_K = 20.0;
  p.Z_metal = 1.0e-2;
  // Gas abundances only enter the LTE blends of other rows.
  p.H = 0.5;
  p.H2 = 0.9;
  p.He = 8.33e-2;
  Rates rates{};
  arche::compute_base_rates<Nakauchi2021>(1.0e14, T, 1.22, p, table, rates,
                                          half_jeans_column(1.0e14, T, 1.22));
  return rates;
}

double barrier(const MetalGrainTable& table, int slot) {
  return -table.reactions[slot].delE / phys::k_B;
}

double ln_backward(const MetalGrainTable& table, int slot, double T) {
  std::array<double, Nakauchi2021::N_sp + 3> pf{};
  arche::eval_metal_partition_functions(T, table, pf);
  const auto& reaction = table.reactions[slot];
  double partition_ratio = 1.0;
  for (int i : reaction.reactants) partition_ratio *= pf[i];
  for (int i : reaction.products) partition_ratio /= pf[i];
  const double translational =
      std::pow(std::sqrt(2.0 * phys::pi * phys::k_B * T) / phys::h_P,
               3 * (reaction.n_reactants - reaction.n_products));
  return std::log(reaction.Cmass * partition_ratio * translational) +
         barrier(table, slot) / T;
}

double cap(double T) {
  const double mean_inverse_speed = std::sqrt(2.0 * phys::m_e / (phys::pi * phys::k_B * T));
  return 0.25 * phys::pi * std::pow(phys::hbar / phys::m_e, 2) * mean_inverse_speed;
}

double relative_error(double actual, double expected) {
  return std::abs(actual / expected - 1.0);
}

constexpr double kForward230 = 2.0e-11;  // Martinez et al. (2010), Table 1

double log_cap_ratio(const MetalGrainTable& table, double T) {
  return std::log(kForward230 / cap(T)) + ln_backward(table, kSlots[0], T);
}

void check_grid(const MetalGrainTable& table) {
  for (double T : {10.0, 30.0, 100.0, 299.99, 300.0, 300.01, 1000.0, 3000.0, 10000.0}) {
    const auto rates = rates_at(table, T);
    for (int slot : kSlots) {
      const double f = rates[slot], r = rates[slot + kN];
      check(std::isfinite(f) && f > 0.0, "finite positive forward", slot, T);
      check(std::isfinite(r) && r > 0.0, "finite positive reverse", slot, T);
      if (std::isnormal(f) && std::isnormal(r))
        check(std::abs(std::log(r) - std::log(f) - ln_backward(table, slot, T)) < 1.0e-10,
              "detailed balance", slot, T);
    }
    const int slot230 = kSlots[0], slot540 = kSlots[1];
    const double limit = cap(T);
    check(rates[slot230 + kN] <= limit * (1.0 + 1.0e-12), "s-wave cap", slot230, T);
    if (log_cap_ratio(table, T) > 0.0)
      check(relative_error(rates[slot230 + kN], limit) < 1.0e-12, "cap active", slot230, T);
    else
      check(relative_error(rates[slot230], kForward230) < 1.0e-12, "database law active", slot230, T);

    // Sen et al. (1992), Table 1, CO+ branch with the thermal threshold.
    const double expected540 = 1.06e-9 / std::sqrt(T / 300.0) *
                               std::exp(-barrier(table, slot540) / T);
    check(relative_error(rates[slot540], expected540) < 1.0e-12, "Boltzmann threshold", slot540, T);
  }

  const auto below = rates_at(table, 299.99);
  const auto above = rates_at(table, 300.01);
  double worst_change = 0.0;
  for (int slot : kSlots) {
    const double forward_change = relative_error(above[slot], below[slot]);
    const double reverse_change = relative_error(above[slot + kN], below[slot + kN]);
    check(forward_change < 1.0e-3, "forward change across 300 K", slot, 300.0);
    check(reverse_change < 1.0e-3, "reverse change across 300 K", slot, 300.0);
    worst_change = std::max({worst_change, forward_change, reverse_change});
  }
  std::printf("Largest relative coefficient change across 300 K: %.8g\n", worst_change);

  // Fixed values at 300 K: the cap k_s/4 = 1.2455e-7 cm^3/s, the row-230 forward
  // it implies with the table partition functions, and 1.06e-9 exp(-3801.69/300).
  const auto at300 = rates_at(table, 300.0);
  check(relative_error(at300[kSlots[0] + kN], 1.2455e-7) < 1.0e-3, "300 K reverse", kSlots[0], 300.0);
  check(relative_error(at300[kSlots[0]], 3.1913e-13) < 1.0e-3, "300 K forward", kSlots[0], 300.0);
  check(relative_error(at300[kSlots[1]], 3.3250e-15) < 1.0e-3, "300 K forward", kSlots[1], 300.0);
}

void check_crossover(const MetalGrainTable& table) {
  const int slot = kSlots[0];
  double lo = 1000.0, hi = 3000.0;
  check(log_cap_ratio(table, lo) > 0.0 && log_cap_ratio(table, hi) < 0.0,
        "cap crossover bracket", slot, lo);
  while (hi - lo > 1.0e-6) {
    const double mid = 0.5 * (lo + hi);
    if (log_cap_ratio(table, mid) > 0.0) lo = mid;
    else hi = mid;
  }
  const auto below = rates_at(table, lo);
  const auto above = rates_at(table, hi);
  check(relative_error(below[slot + kN], cap(lo)) < 1.0e-12, "crossover cap branch", slot, lo);
  check(relative_error(above[slot], kForward230) < 1.0e-12, "crossover database branch", slot, hi);
  check(relative_error(above[slot], below[slot]) < 1.0e-8, "forward continuity", slot, hi);
  check(relative_error(above[slot + kN], below[slot + kN]) < 1.0e-8, "reverse continuity", slot, hi);
  std::printf("Row 230 cap crossover: %.8f K\n", 0.5 * (lo + hi));
}

void check_extrapolation(const MetalGrainTable& table) {
  const auto cold = rates_at(table, 1.0);
  const auto hot = rates_at(table, 5.0e4);
  for (int slot : kSlots) {
    check(cold[slot] == 0.0 && std::isfinite(cold[slot + kN]) && cold[slot + kN] > 0.0,
          "forward underflow with a finite positive reverse", slot, 1.0);
    check(std::isfinite(hot[slot]) && hot[slot] > 0.0 &&
              std::isfinite(hot[slot + kN]) && hot[slot + kN] > 0.0,
          "finite positive extrapolation", slot, 5.0e4);
  }
}

}  // namespace

int main() {
  try {
    const auto table = std::make_unique<MetalGrainTable>(
        arche::make_metal_grain_table("data/metal_grain.h5"));
    for (int slot : kSlots)
      check(table->reactions[slot].num == slot + 1, "table row order", slot, 0.0);
    check_grid(*table);
    check_crossover(*table);
    check_extrapolation(*table);
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  return failures == 0 ? 0 : 1;
}
