// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_chemisorption_charging.cc — the barrier crossings of the grain-surface
// network and the thermionic and grain-grain rates of the grain charging
// (models/metal_grain/reaction_metal_grain_surface.h, reaction_metal_grain_charge.h,
// detail::grain_bulk_density in cooling/grain.h).
//
//   [a] an atom chemisorbing from the gas crosses the 1000 K barrier at the gas
//       temperature: kgr[1] / kgr[0] = exp(-2 (1 A) sqrt(2 m_H k_B 1000 K) / hbar)
//       + exp(-1000 K / T) at f_chem = 0, the same at two grain temperatures, and
//       n_s kgr[117] / kgr[0] is the same probability.
//   [b] O(p) + CO(p) -> CO2(p) (kgr[56]) crosses its 650 K barrier with
//       max(tunnelling, exp(-650 K / T_gr)) on a bare surface.
//   [c] thermionic emission from a grain of charge Z (before the emission) has the
//       exponent W + (Z + 1/2) e^2 / a; entry 144 (Gr -> Gr+) is the size average at
//       Z = 0.
//   [d] the dust bulk density is 1.76 g/cm^3 with every component (a dust mass of
//       9.39e-3 per gram of gas) and 3.81 g/cm^3 with only the silicates and iron.
//   [e] the grain-grain rates scale as rho_dust^(-1/2).
//
// Exit 0 when every check passes, 1 otherwise.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>

#include "cooling/grain.h"
#include "models/metal_grain/reaction_metal_grain_charge.h"
#include "models/metal_grain/reaction_metal_grain_surface.h"

namespace {

int g_fail = 0;
int g_total = 0;

void check(bool ok, const std::string& what) {
  ++g_total;
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what.c_str());
  }
}

bool near(double a, double b, double rel) {
  return std::fabs(a - b) <= rel * std::fabs(b);
}

constexpr double kMH = 1.3332;  // m_H / m_p
constexpr double kNH = 1.0e6;   // [cm^-3]

std::array<double, 151> surface(double T, double T_gr) {
  std::array<double, 151> k{};
  arche::grain_coef_rates(kNH, T, T_gr, 1.0, 0.0, 0.0, 0.0, 0.0, 70.0, kMH, k);
  return k;
}

}  // namespace

int main() {
  using namespace arche;
  char buf[256];
  const double mH =
      make_mass_array<SpeciesSet<SpId::H_p>>()[0] * phys::m_u;  // [g]

  // [a]
  {
    const double tunnel = std::exp(-(2.0e-8 / phys::hbar) *
                                   std::sqrt(2.0 * mH * phys::k_B * 1.0e3));
    for (const double T : {30.0, 300.0, 1000.0}) {
      const double P = tunnel + std::exp(-1.0e3 / T);
      const auto cold = surface(T, 20.0), warm = surface(T, 60.0);
      const double rho = kNH * kMH * phys::m_p;
      const double ns =
          surface_site_density(kNH, 1.0e-21 * detail::vol_gr(rho, 20.0) /
                                        detail::vol_gr(rho, 2.725));
      std::snprintf(
          buf, sizeof buf,
          "[a] T = %g K: kgr[1]/kgr[0] = %.6e (T_gr 20 K), %.6e (60 K), "
          "n_s kgr[117]/kgr[0] = %.6e, expected %.6e",
          T, cold[1] / cold[0], warm[1] / warm[0], ns * cold[117] / cold[0], P);
      check(near(cold[1] / cold[0], P, 1e-13) &&
                near(warm[1] / warm[0], P, 1e-13) &&
                near(ns * cold[117] / cold[0], P, 1e-13),
            buf);
    }
  }

  // [b] bare surface (no ice): kgr[56] = (nu_0 / n_s) P_react P_bare (1 - 0.1403)
  {
    for (const double T_gr : {20.0, 150.0}) {
      const auto k = surface(100.0, T_gr);
      const double rho = kNH * kMH * phys::m_p;
      const double ns =
          surface_site_density(kNH, 1.0e-21 * detail::vol_gr(rho, T_gr) /
                                        detail::vol_gr(rho, 2.725));
      const double Pb = std::exp(-2.0 * 1500.0 / (3.0 * T_gr)) +
                        std::exp(-2.0 * 1200.0 / (3.0 * T_gr));
      const auto m = make_mass_array<SpeciesSet<SpId::O_p, SpId::CO_p>>();
      const double mu = m[0] * m[1] / (m[0] + m[1]) * phys::m_u;
      const double Pm =
          std::max(std::exp(-(2.0e-8 / phys::hbar) *
                            std::sqrt(2.0 * mu * phys::k_B * 650.0)),
                   std::exp(-650.0 / T_gr));
      const double expect =
          (1.0e12 / ns) * (Pm / (Pm + Pb)) * Pb * (1.0 - 1.403e-1);
      std::snprintf(buf, sizeof buf,
                    "[b] T_gr = %g K: kgr[56] = %.6e, expected %.6e", T_gr,
                    k[56], expect);
      check(near(k[56], expect, 1e-12), buf);
    }
  }

  // [c]
  {
    const double a = 1.0e-5, T_gr = 1000.0, kT = phys::k_B * T_gr;
    // Richardson's law with lambda_R = 1/2 and W = 5 eV, written out.
    const double pre =
        4.0 * phys::pi * a * a * 0.5 *
        (4.0 * phys::pi * phys::m_e / (phys::h_P * phys::h_P * phys::h_P)) *
        kT * kT;
    for (const double Z : {-2.0, -1.0, 0.0, 1.0}) {
      const double expect =
          pre * std::exp(-(5.0 * phys::eV_to_erg +
                           (Z + 0.5) * phys::qe * phys::qe / a) /
                         kT);
      const double k = detail::rate_TE(T_gr, a, Z);
      std::snprintf(buf, sizeof buf,
                    "[c] Z = %+g: k_TE = %.6e s^-1, expected %.6e", Z, k,
                    expect);
      check(near(k, expect, 1e-12), buf);
    }
    std::array<double, 150> k{};
    react_grain_rates(100.0, T_gr, 3.0, k);
    const detail::MrnQuadrature& q = detail::mrn_quadrature();
    double avg = 0.0;
    for (int s = 0; s < 2; ++s)
      for (int i = 0; i < (s == 0 ? q.N1 : q.N2); ++i)
        avg += detail::rate_TE(T_gr, q.a[s][i], 0.0) * q.pa[s][i] * q.dl[s] *
               q.pm[s];
    avg /= q.sum_ana;
    std::snprintf(buf, sizeof buf,
                  "[c] entry 144 (Gr -> Gr+) = %.6e, average at Z = 0 %.6e",
                  k[144], avg);
    check(near(k[144], avg, 1e-14), buf);
  }

  // [d]
  {
    const detail::EvapSteps all{1, 1, 1, 1, 1, 1, 1};
    const detail::EvapSteps refractory{0, 0, 0, 0,
                                       1, 1, 1};  // ice, vo, ro, tr gone
    const double rho_all = detail::grain_bulk_density(all);
    const double mass_all = rho_all * detail::vol_gr_steps(all);
    const double rho_ref = detail::grain_bulk_density(refractory);
    std::snprintf(buf, sizeof buf,
                  "[d] rho_dust = %.4f (all), %.4f (silicates and iron) "
                  "g/cm^3; dust mass "
                  "%.4e per gram of gas",
                  rho_all, rho_ref, mass_all);
    check(near(rho_all, 1.760, 1e-3) && near(rho_ref, 3.808, 1e-3) &&
              near(mass_all, 9.387e-3, 1e-3),
          buf);
  }

  // [e]
  {
    std::array<double, 150> k3{}, k176{};
    react_grain_rates(100.0, 100.0, 3.0, k3);
    react_grain_rates(100.0, 100.0, 1.76, k176);
    for (int i = 146; i < 150; ++i) {
      std::snprintf(buf, sizeof buf,
                    "[e] entry %d: ratio %.15f, expected %.15f", i,
                    k176[i] / k3[i], std::sqrt(3.0 / 1.76));
      check(near(k176[i] / k3[i], std::sqrt(3.0 / 1.76), 1e-14), buf);
    }
  }

  std::printf("grain_chemisorption_charging: %d/%d checks passed\n",
              g_total - g_fail, g_total);
  return g_fail == 0 ? 0 : 1;
}
