// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// eos_adiabatic.cc — CTest gate for the specific internal energy of the EOS
// (thermo::specific_internal_energy) and the temperature update of the collapse
// applications (collapse_driver::update_thermodynamics).
//
// WHAT THIS LOCKS
//   With no cooling, no chemistry heat and a fixed composition, the energy
//   equation de = -P d(1/rho) of an ideal gas is the adiabat
//   d ln T / d ln rho = gamma_ad - 1, gamma_ad = c_P / c_V
//   (thermo::adiabatic_index).  It holds only if de/dT is the heat capacity c_V
//   of gamma_ad, i.e. if e is the integral of c_V from T = 0.  e = c_V(T) T,
//   which equals k_B T / ((gamma_ad - 1) mu m_p), has de/dT = c_V + T dc_V/dT:
//   where H2 is rotationally (T ~ 50-300 K) or vibrationally (T >~ 1000 K)
//   excited, it gives a smaller d ln T / d ln rho than gamma_ad - 1.
//
// SUB-CHECKS (compositions y_H2 = 0.5 (fully molecular), 0.25, 1e-3 and 0, the
// rest atomic H, He/H = 8.33e-2, m_H = (1 + 4 He/H) m_p)
//   (1) de/dT (central difference, relative step 1e-4) = c_V =
//       k_B (1.5 N' + c_H2(T) y_H2) / (m_H m_p) to 1e-6, T = 10 K .. 1e5 K
//       (c_H2 is a central difference of the rotational energy, relative step
//       1e-3; it is within 1e-7 of d e_H2 / dT);
//   (2) one update with drho/rho = 1e-6 and Lambda_net = 0:
//       ln(T1/T0) / ln(rho1/rho0) = gamma_ad(T0) - 1 to relative 1e-5,
//       T0 = 10 K .. 1e4 K (the update takes P at the start of the step, an
//       error of order drho/rho);
//   (3) compression by rho x 1e3 with drho/rho = 1e-3 and 1e-4 per update: T
//       within 2e-3 and 2e-4 of the adiabat d ln T / d ln rho = gamma_ad(T) - 1
//       integrated by RK4 (step 1e-4 in ln rho), and the error falls by
//       9 to 11 times with the step (first order), T0 = 20 K .. 2000 K.  The
//       update's error is (gamma - 1)(2 - gamma)/2 drho/rho per unit ln rho:
//       7.7e-4 for atomic gas over ln 1e3 at drho/rho = 1e-3 (measured at most
//       8.5e-4 and 8.5e-5);
//   (4) e -> 0 as T -> 0: at 1 K no rotational or vibrational level is
//       populated, so e = 1.5 k_B T (N' + y_H2) / (m_H m_p) to 1e-14 (each H2
//       spin species measured from its lowest level: para K = 0, ortho K = 1);
//   (5) e_H2 has no step at 1000 K (number of rotational states) or 1e6 K
//       (rigid-rotor expansion) larger than 1e-14 relative, and increases
//       strictly across both.
//
// DETECTION POWER (negative control)
//   Measured 2026-12-07 (g++ 11.4, x86-64-v3) with e = c_V(T) T in
//   specific_internal_energy, the rest unchanged: 237 checks fail in (1)-(3);
//   de/dT / c_V up to 1.40 (126 K), slope / (gamma_ad - 1) down to 0.71
//   (126 K) and T / T_adiabat down to 0.69 (T0 = 50 K), all for y_H2 = 0.5.
//   With the ortho energies measured from K = 0 (e larger by
//   0.75 * 2 * 85.4 K k_B per H2), only (4) fails, for the three compositions
//   with H2.
//
// Data-free (links arche::arche; the driver header lives under src/apps/common).
// Run directly: ./eos_adiabatic

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

#include "collapse_driver.h"
#include "thermo/eos.h"
#include "thermo/h2_thermodynamics.h"

namespace {

namespace th = arche::thermo;
using collapse_defaults::kKB;
using collapse_defaults::kMp;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  if (!ok) {
    ++g_failures;
    std::printf("FAIL: %s\n", what.c_str());
  }
}

template <class... Args>
std::string fmt(const char* f, Args... args) {
  char buf[256];
  std::snprintf(buf, sizeof buf, f, args...);
  return buf;
}

constexpr double kYHe = 8.33e-2;
constexpr double kMassPerH = 1.0 + 4.0 * kYHe;

th::EosComposition composition(double y_H2) {
  const double y_H = 1.0 - 2.0 * y_H2;
  return {kMassPerH, y_H + y_H2 + kYHe, y_H + kYHe, y_H2};
}

double heat_capacity(const th::EosComposition& c, double T) {
  return kKB * (1.5 * c.non_h2_particle_sum + th::c_H2(T) * c.y_H2) /
         (c.mass_factor_per_h_nucleus * kMp);
}

// The adiabat d ln T / d ln rho = gamma_ad(T) - 1 from T0 over ln rho += dlnrho.
double adiabat(const th::EosComposition& c, double T0, double dlnrho) {
  const int n = static_cast<int>(std::ceil(dlnrho / 1.0e-4));
  const double h = dlnrho / n;
  const auto f = [&](double L) { return th::adiabatic_index(c, std::exp(L)) - 1.0; };
  double L = std::log(T0);
  for (int i = 0; i < n; ++i) {
    const double k1 = f(L), k2 = f(L + 0.5 * h * k1), k3 = f(L + 0.5 * h * k2),
                 k4 = f(L + h * k3);
    L += h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
  }
  return std::exp(L);
}

// Collapse updates with Lambda_net = 0 and drho/rho = delta (t_eff = 1 s,
// dt = delta s) until rho has grown by exp(dlnrho); the last update is shortened
// to land on it.  Returns the end temperature.
double compress(const th::EosComposition& c, double T0, double dlnrho,
                double delta) {
  const double mu = th::mean_molecular_weight(c);
  double rho = 1.0e-20;
  const double rho_end = rho * std::exp(dlnrho);
  double T = T0, e = th::specific_internal_energy(c, T0);
  double p = rho * kKB * T / (mu * kMp), nH = 0.0, t = 0.0;
  while (rho < rho_end) {
    const double dt = std::min(delta, rho_end / rho - 1.0);
    if (!collapse_driver::update_thermodynamics(dt, 1.0, 0.0, mu, c, rho, e, T,
                                                p, nH, t))
      return std::numeric_limits<double>::quiet_NaN();
  }
  return T;
}

}  // namespace

int main() {
  const double y_H2s[] = {0.5, 0.25, 1.0e-3, 0.0};

  // (1) de/dT = c_V.
  double worst1 = 0.0;
  for (double y : y_H2s) {
    const auto c = composition(y);
    for (int k = 0; k <= 40; ++k) {
      const double T = std::pow(10.0, 1.0 + 0.1 * k);  // 10 K .. 1e5 K
      const double h = 1.0e-4 * T;
      const double dedT = (th::specific_internal_energy(c, T + h) -
                           th::specific_internal_energy(c, T - h)) /
                          (2.0 * h);
      const double r = std::abs(dedT / heat_capacity(c, T) - 1.0);
      worst1 = std::max(worst1, r);
      check(r <= 1.0e-6, fmt("(1) de/dT / c_V - 1 = %.3e at T = %g K, y_H2 = %g", r, T, y));
    }
  }

  // (2) one update: d ln T / d ln rho = gamma_ad - 1.
  double worst2 = 0.0;
  for (double y : y_H2s) {
    const auto c = composition(y);
    const double mu = th::mean_molecular_weight(c);
    for (int k = 0; k <= 30; ++k) {
      const double T0 = std::pow(10.0, 1.0 + 0.1 * k);  // 10 K .. 1e4 K
      double rho = 1.0e-18, T = T0, e = th::specific_internal_energy(c, T0);
      double p = rho * kKB * T / (mu * kMp), nH = 0.0, t = 0.0;
      const double rho0 = rho;
      const bool ok = collapse_driver::update_thermodynamics(1.0e-6, 1.0, 0.0, mu, c,
                                                             rho, e, T, p, nH, t);
      const double slope = std::log(T / T0) / std::log(rho / rho0);
      const double r = std::abs(slope / (th::adiabatic_index(c, T0) - 1.0) - 1.0);
      worst2 = std::max(worst2, r);
      check(ok && r <= 1.0e-5,
            fmt("(2) slope / (gamma_ad - 1) - 1 = %.3e at T0 = %g K, y_H2 = %g", r, T0, y));
    }
  }

  // (3) compression by rho x 1e3: first-order convergence to the adiabat.
  double worst3a = 0.0, worst3b = 0.0;
  const double dlnrho = std::log(1.0e3);
  for (double y : y_H2s) {
    const auto c = composition(y);
    for (double T0 : {20.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0}) {
      const double Tr = adiabat(c, T0, dlnrho);
      const double ea = std::abs(compress(c, T0, dlnrho, 1.0e-3) / Tr - 1.0);
      const double eb = std::abs(compress(c, T0, dlnrho, 1.0e-4) / Tr - 1.0);
      worst3a = std::max(worst3a, ea);
      worst3b = std::max(worst3b, eb);
      check(ea <= 2.0e-3,
            fmt("(3) |T/T_adiabat - 1| = %.3e (step 1e-3) at T0 = %g K, y_H2 = %g", ea, T0, y));
      check(eb <= 2.0e-4,
            fmt("(3) |T/T_adiabat - 1| = %.3e (step 1e-4) at T0 = %g K, y_H2 = %g", eb, T0, y));
      check(ea >= 9.0 * eb && ea <= 11.0 * eb,
            fmt("(3) error ratio step 1e-3 / 1e-4 = %.3f at T0 = %g K, y_H2 = %g", ea / eb, T0,
                y));
    }
  }

  // (4) e -> 0 as T -> 0 (para from K = 0, ortho from K = 1).
  for (double y : y_H2s) {
    const auto c = composition(y);
    const double T = 1.0;
    const double e_trans = 1.5 * kKB * T * (c.non_h2_particle_sum + c.y_H2) /
                           (c.mass_factor_per_h_nucleus * kMp);
    const double r = std::abs(th::specific_internal_energy(c, T) / e_trans - 1.0);
    check(r <= 1.0e-14, fmt("(4) e(1 K) / (1.5 k_B T N / m_H) - 1 = %.3e, y_H2 = %g", r, y));
  }

  // (5) e_H2 across 1000 K and 1e6 K.
  for (double Ts : {1.0e3, 1.0e6}) {
    const double a = Ts, b = std::nextafter(Ts, 2.0 * Ts);
    const double ea = th::e_H2(a), eb = th::e_H2(b);
    const double step = std::abs(eb - ea - th::c_H2(Ts) * (b - a)) / ea;
    check(step <= 1.0e-14, fmt("(5) e_H2 step at %g K = %.3e", Ts, step));
    double prev = th::e_H2(Ts * (1.0 - 1.0e-9));
    bool increasing = true;
    for (int k = -999; k <= 1000; ++k) {
      const double e = th::e_H2(Ts * (1.0 + 1.0e-12 * k));
      increasing = increasing && e > prev;
      prev = e;
    }
    check(increasing, fmt("(5) e_H2 not strictly increasing near %g K", Ts));
  }

  std::printf(
      "eos_adiabatic: max |de/dT / c_V - 1| = %.2e, max |slope / (gamma_ad - 1) - 1| = %.2e,"
      " max |T / T_adiabat - 1| = %.2e (step 1e-3), %.2e (step 1e-4)\n",
      worst1, worst2, worst3a, worst3b);
  if (g_failures) {
    std::printf("eos_adiabatic: %d FAILED\n", g_failures);
    return 1;
  }
  std::printf("eos_adiabatic: PASS\n");
  return 0;
}
