// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// One-sided column mass rho lambda_J / 2 [g cm^-2], the ChemShielding::cnt_column of the
// collapse applications, for the tests that call the rate kernel at a given state.
#include <cmath>

#include "core/state.h"

inline double half_jeans_column(double nH, double T_K, double mu,
                                double mass_factor = arche::kMassPerHConstant) {
  using namespace arche::phys;
  const double rho = nH * (mass_factor * m_p);
  return rho * (0.5 * std::sqrt(pi * k_B * T_K / (G * mu * m_p * rho)));
}
