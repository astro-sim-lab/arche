// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// xray_energy_budget.cc — CTest gate for the X-ray ionization rates
// (arche::xray::ionization_rates, cooling/xray_secondary.h).
//
//   [a] energy budget: per unit volume, the energy spent on ionization
//       (13.6 eV y_H zeta_eff_H + 24.6 eV y_He zeta_eff_He) plus the heat
//       (y_H zeta_X E_h(E_X - 13.6) + y_He zeta_X,He E_h(E_X - 24.6)) is at most the
//       absorbed photon energy E_X (y_H zeta_X + y_He zeta_X,He), relative 1e-12,
//       for E_X = 30 eV - 10 keV, x_e = 1e-8 - 1, y_H = 1e-8 - 1, y_He = 1e-5 - 0.0833.
//       Equality holds at x_e = 1 (no secondary ionization, all of the primary
//       electron's energy is heat).  Without the abundance ratios in the cross terms
//       the ratio reaches 12.96 (E_X = 10 keV, x_e = 1e-8, y_H = 1, y_He = 1e-5).
//   [b] the cross terms: y_H zeta_eff_H = y_H zeta_X (1 + Phi_H(E_X - 13.6))
//       + y_He zeta_X,He Phi_H(E_X - 24.6), and the same for He, relative 1e-14
//       (E_X = 300 eV, x_e = 1e-4, y_H = 1, y_He = 0.0833).
//   [c] a target abundance of 0 gives a cross term of 0 (no division by 0), and
//       y_H or y_He = 1e-300 or the smallest subnormal gives finite rates.
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "cooling/xray_secondary.h"

namespace {
int g_fail = 0;
void check(bool ok, const char* what) {
  if (!ok) {
    std::printf("FAIL: %s\n", what);
    ++g_fail;
  }
}
double phi_H(double E, double xe) {
  return E >= 28.0 ? arche::xray::secion_HI2nd(E, xe) : 0.0;
}
double phi_He(double E, double xe) {
  return E >= 28.0 ? arche::xray::secion_HeI2nd(E, xe) : 0.0;
}
double heat(double E, double xe) {
  return E > 0.0 ? arche::xray::secion_heat(E, xe) : 0.0;
}
}  // namespace

int main() {
  using arche::xray::IonizationRates;
  using arche::xray::ionization_rates;
  const double zeta_X = 1.0e-20;  // [s^-1]

  // [a]
  double worst = 0.0;
  for (double E : {30.0, 50.0, 80.0, 120.0, 200.0, 300.0, 500.0, 1000.0, 2000.0,
                   5000.0, 1.0e4}) {
    for (double lx = -8.0; lx <= 0.0 + 1e-9; lx += 0.5) {
      const double xe = std::pow(10.0, lx);
      for (double yH : {1.0, 0.5, 0.1, 1e-2, 1e-4, 1e-8}) {
        for (double yHe : {0.0833, 0.01, 1e-5}) {
          const IonizationRates r = ionization_rates(zeta_X, E, yH, yHe, xe);
          const double ion =
              13.6 * yH * r.zeta_eff_H + 24.6 * yHe * r.zeta_eff_He;
          const double h = yH * zeta_X * heat(E - 13.6, xe) +
                           yHe * r.zeta_X_He * heat(E - 24.6, xe);
          const double absorbed = E * (yH * zeta_X + yHe * r.zeta_X_He);
          worst = std::fmax(worst, (ion + h) / absorbed);
        }
      }
    }
  }
  std::printf("[a] max (ionization + heat) / absorbed = %.15f\n", worst);
  check(worst <= 1.0 + 1e-12, "[a] energy budget");

  // [b]
  {
    const double E = 300.0, xe = 1e-4, yH = 1.0, yHe = 0.0833;
    const IonizationRates r = ionization_rates(zeta_X, E, yH, yHe, xe);
    const double zHe = zeta_X * arche::xray::sigma_HeI_Verner96(E) /
                       arche::xray::sigma_HI_Verner96(E);
    const double RH = yH * zeta_X * (1.0 + phi_H(E - 13.6, xe)) +
                      yHe * zHe * phi_H(E - 24.6, xe);
    const double RHe = yHe * zHe * (1.0 + phi_He(E - 24.6, xe)) +
                       yH * zeta_X * phi_He(E - 13.6, xe);
    std::printf("[b] zeta_eff,H = %.6e, zeta_eff,He = %.6e s^-1\n", r.zeta_eff_H,
                r.zeta_eff_He);
    check(std::fabs(yH * r.zeta_eff_H / RH - 1.0) < 1e-14, "[b] H rate");
    check(std::fabs(yHe * r.zeta_eff_He / RHe - 1.0) < 1e-14, "[b] He rate");
    check(std::fabs(r.zeta_X_He / zHe - 1.0) < 1e-14, "[b] primary He rate");
  }

  // [c]
  {
    const double E = 300.0, xe = 1e-4;
    const IonizationRates a = ionization_rates(zeta_X, E, 0.0, 0.0833, xe);
    check(a.zeta_eff_H == zeta_X * (1.0 + phi_H(E - 13.6, xe)), "[c] y_H = 0");
    const IonizationRates b = ionization_rates(zeta_X, E, 1.0, 0.0, xe);
    check(b.zeta_eff_He == b.zeta_X_He * (1.0 + phi_He(E - 24.6, xe)),
          "[c] y_He = 0");
    for (double tiny : {1e-300, 4.9e-324}) {
      const IonizationRates c = ionization_rates(zeta_X, E, tiny, 0.0833, xe);
      const IonizationRates d = ionization_rates(zeta_X, E, 1.0, tiny, xe);
      check(std::isfinite(c.zeta_eff_H) && std::isfinite(c.zeta_eff_He) &&
                std::isfinite(d.zeta_eff_H) && std::isfinite(d.zeta_eff_He),
            "[c] tiny target abundance gives finite rates");
    }
  }

  if (g_fail == 0) std::printf("xray_energy_budget: all checks passed\n");
  return g_fail == 0 ? 0 : 1;
}
