// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_opacity_low_t — CTest gate for the grain Planck mean opacity kp_gr
// (cooling/grain.h) below 5 K, the lower end of the temperatures of Semenov et al.
// (2003), at n_H = 1e2, 1e10, 1e16 cm^-3:
//   [a] kp_gr(T) = kp_gr(5 K) (T / 5 K)^2 within 4.5e-16 relative at T = 1e-3 K to
//       4.999 K, and kp_gr > 0 there;
//   [b] kp_gr is continuous at 5 K: just below 5 K it equals kp_gr(5 K) within
//       2e-15 relative, and from above, d ln kp / d ln T at 5 K is 2.34 (the slope
//       of the lowest polynomial; the T^2 form has 2).
// Needs no data files.
#include <cmath>
#include <cstdio>
#include <string>

#include "cooling/grain.h"

namespace {

int g_fail = 0;

void check(bool ok, const std::string& what, double v) {
  std::printf("%s %s (%.6e)\n", ok ? "ok  " : "FAIL", what.c_str(), v);
  if (!ok) ++g_fail;
}

double rho_of(double nH) { return nH * arche::kMassPerHConstant * arche::phys::m_p; }

}  // namespace

int main() {
  double worst = 0.0, worst_join = 0.0, slope_min = 1e30, slope_max = -1e30;
  bool positive = true;
  for (double nH : {1.0e2, 1.0e10, 1.0e16}) {
    const double rho = rho_of(nH);
    const double k5 = arche::detail::kp_gr(rho, 5.0);
    for (double T : {1.0e-3, 0.5, 1.0, 1.2, 2.0, 2.725, 4.0, 4.999}) {
      const double k = arche::detail::kp_gr(rho, T);
      const double r = T / 5.0;
      worst = std::fmax(worst, std::fabs(k / (k5 * (r * r)) - 1.0));
      positive = positive && k > 0.0;
    }
    // (nextafter(5, 0) / 5)^2 - 1 = -3.6e-16
    const double below = std::nextafter(5.0, 0.0);
    worst_join =
        std::fmax(worst_join, std::fabs(arche::detail::kp_gr(rho, below) / k5 - 1.0));
    const double h = 1.0e-4;
    const double slope = std::log(arche::detail::kp_gr(rho, 5.0 + h) / k5) /
                         std::log((5.0 + h) / 5.0);
    slope_min = std::fmin(slope_min, slope);
    slope_max = std::fmax(slope_max, slope);
  }
  check(worst <= 4.5e-16, "[a] kp(T) = kp(5 K) (T / 5 K)^2 below 5 K", worst);
  check(positive, "[a] kp > 0 below 5 K", 0.0);
  check(worst_join <= 2.0e-15, "[b] kp just below 5 K = kp(5 K)", worst_join);
  check(std::fabs(slope_min - 2.34) <= 0.01 && std::fabs(slope_max - 2.34) <= 0.01,
        "[b] d ln kp / d ln T just above 5 K is 2.34", slope_max);
  const double rho = rho_of(1.0e4);
  std::printf("      kp(5 K) = %.6e, kp(2.725 K) = %.6e cm^2/g\n",
              arche::detail::kp_gr(rho, 5.0), arche::detail::kp_gr(rho, 2.725));
  std::printf(g_fail ? "FAILED (%d failures)\n" : "PASSED (%d failures)\n", g_fail);
  return g_fail ? 1 : 0;
}
