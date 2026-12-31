// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// cont_emission_kirchhoff.cc — thin emission (cooling/cooling.h cnt_thin_abund) against
// absorption (cooling/gas_opacity.h) of the processes whose coefficients are net of
// stimulated emission: H- free-free (John 1988, A&A 193, 189, eq. 6), H2-H2 and H2-He
// collision-induced (HITRAN CIA).
//
//   [a] Kirchhoff's law at 10-5e5 K for each of the three: emission = 4 sigma T^4 kappa_P
//       of the same pair (1e-12), and of the Planck mean evaluated without the table (2e-3,
//       at the middle of the table's cells).
//   [b] the H- free-free emission with a second factor 1 - e^-x reproduces the fit of Matsukoba et al.
//       (2019, MNRAS 484, 2605, Table A2) within 5 % at 1400-20000 K: the fit counts the
//       stimulated emission twice.
//   [c] below the 1400 K limit of John's fit: at 10-1400 K, within 15 % of the low-energy
//       limit of electron-atom bremsstrahlung with the constant cross section
//       sigma_0 = pi (a_s^2 + 3 a_t^2), a_s = 5.965 and a_t = 1.7686 Bohr radii (Schwartz
//       1961, Phys. Rev. 124, 1468, Fig. 4). Derived here, for dipole radiation of S-wave
//       scattering with an amplitude independent of energy:
//         int h nu dsigma = 4 e^2 / (3 pi hbar c^3) v^2 sigma_0 E
//                           int_0^1 (1 - u)^(1/2) (1 - u/2) du,     u = h nu / E,
//       the integral being 8/15, and <v^5> = (2 k T / m_e)^(5/2) 12 / pi^(1/2).
//   [d] the coefficient is continuous at both ends of John's fit, 1400 and 10080 K.
#include <array>
#include <cmath>
#include <cstdio>

#include "cooling/cooling.h"
#include "models/primordial/traits.h"

namespace {
using M = arche::Nakauchi2019;
using Sp = M::Sp;
namespace d = arche::gas_opacity_detail;
namespace phys = arche::phys;

int failures = 0;
void check(bool ok, const char* what, double value) {
  std::printf("%s %s (%.6e)\n", ok ? "PASS" : "FAIL", what, value);
  if (!ok) ++failures;
}

// The larger of m and |ratio - 1|, HUGE_VAL if the ratio is NaN (std::fmax would drop it).
double worst(double m, double ratio) {
  const double e = std::fabs(ratio - 1.0);
  return e <= m ? m : (e > m ? e : HUGE_VAL);
}

constexpr double nH = 1.0e16, y_e = 1.0e-6, mass = 1.0 + 4.0 * 0.0833;

// H- free-free emission [erg g^-1 s^-1] of cnt_thin_abund.
double emission(double T) {
  std::array<double, M::N_sp> y{};
  y[Sp::H] = 1.0;
  y[Sp::e] = y_e;
  return arche::cnt_thin_abund<Sp, M::N_sp>(y, nH, T, mass).Hm_ff;
}
// Collision-induced emission of gas with y(H2) = 0.5 and y(He) = y_He.
constexpr double y_He = 0.0833;
arche::CntThinAbund emission_h2(double T) {
  std::array<double, M::N_sp> y{};
  y[Sp::H2] = 0.5;
  y[Sp::He] = y_He;
  return arche::cnt_thin_abund<Sp, M::N_sp>(y, nH, T, mass);
}
constexpr double rho() { return nH * (mass * phys::m_p); }
double flux(double T) { return 4.0 * phys::sigma_B * T * T * T * T; }

// Lambda / (n_H n_e) [erg cm^3 s^-1] with the constant cross section of [c].
double low_energy_limit(double T) {
  constexpr double e2 = phys::qe * phys::qe;                              // [erg cm]
  constexpr double a0 = phys::hbar * phys::hbar / (phys::m_e * e2);  // Bohr radius [cm]
  constexpr double sigma_0 =
      phys::pi * (5.965 * 5.965 + 3.0 * 1.7686 * 1.7686) * a0 * a0;  // [cm^2]
  const double v5 = std::pow(2.0 * phys::k_B * T / phys::m_e, 2.5) * 12.0 / std::sqrt(phys::pi);
  const double c3 = phys::c_light * phys::c_light * phys::c_light;
  return 4.0 * e2 / (3.0 * phys::pi * phys::hbar * c3) * (8.0 / 15.0) * sigma_0 *
         (0.5 * phys::m_e * v5);
}

// Planck mean of John's coefficient with 1 - e^-x applied once more, over the mean itself.
double twice_over_once_stimulated(double T) {
  const auto& N = d::nodes_n<d::kNodesFine>();
  const auto th_pow = d::hm_ff_theta_powers(T);
  double twice = 0.0, once = 0.0;
  for (int k = 0; k < d::kNodesFine; ++k) {
    const double lam = 1.0e4 * phys::c_light * phys::h_P / (N.x[k] * phys::k_B * T);  // [um]
    const double cut = std::fmax(lam, 0.1823);
    const double a = N.wP[k] * d::hm_ff_tab(cut, th_pow) * std::pow(lam / cut, 3.0);
    once += a;
    twice += N.stim[k] * a;
  }
  return twice / once;
}
}  // namespace

int main() {
  const double pairs = nH * nH * y_e;  // n(H) n(e) [cm^-6]

  double table = 0.0, direct = 0.0;
  for (int i = 0; i < 470; ++i) {
    const double T = std::pow(10.0, 1.001 + 0.01 * i);  // the middle of a table cell
    const double e = emission(T);
    const double kP =
        arche::gas_planck_means(T, rho(), nH, 0.0, y_e * nH, 0.0, 0.0, 0.0, false).kP;
    const double kd = d::node_functions<d::kNodesFine>(T)[d::kPHmff] * pairs / rho();
    table = worst(table, e / (flux(T) * kP));
    direct = worst(direct, e / (flux(T) * kd));
  }
  check(table < 1.0e-12, "[a] H- ff: emission = 4 sigma T^4 kappa_P, 10-5e5 K", table);
  check(direct < 2.0e-3, "[a] H- ff: the same with the mean evaluated directly", direct);

  double hh_table = 0.0, he_table = 0.0, hh_direct = 0.0, he_direct = 0.0;
  for (int i = 0; i < 470; ++i) {
    const double T = std::pow(10.0, 1.001 + 0.01 * i);
    const auto e = emission_h2(T);
    const double n_H2 = 0.5 * nH, n_He = y_He * nH;
    const double k_hh =
        arche::gas_planck_means(T, rho(), 0.0, 0.0, 0.0, 0.0, n_H2, 0.0, false).kP;
    const double k_sum =
        arche::gas_planck_means(T, rho(), 0.0, 0.0, 0.0, 0.0, n_H2, n_He, false).kP;
    const auto f = d::node_functions<d::kNodesFine>(T);
    hh_table = worst(hh_table, e.H2H2 / (flux(T) * k_hh));
    he_table = worst(he_table, (e.H2H2 + e.H2He) / (flux(T) * k_sum));
    hh_direct = worst(hh_direct, e.H2H2 / (flux(T) * f[d::kPHH] * n_H2 * n_H2 / rho()));
    he_direct = worst(he_direct, e.H2He / (flux(T) * f[d::kPHHe] * n_H2 * n_He / rho()));
  }
  check(hh_table < 1.0e-12, "[a] H2-H2: emission = 4 sigma T^4 kappa_P, 10-5e5 K", hh_table);
  check(he_table < 1.0e-12, "[a] H2-H2 + H2-He: emission = 4 sigma T^4 kappa_P", he_table);
  check(hh_direct < 2.0e-3, "[a] H2-H2: the same with the mean evaluated directly", hh_direct);
  check(he_direct < 2.0e-3, "[a] H2-He: the same with the mean evaluated directly", he_direct);

  double m19 = 0.0;
  for (double T : {1400., 2000., 3000., 5000., 7000., 10000., 15000., 20000.}) {
    const double lg = std::log10(T);
    const double fit = std::pow(10.0, -38.564 + lg * (3.4681 - 0.17880 * lg));
    const double twice =
        emission(T) * rho() / pairs / (4.0 * phys::pi) * twice_over_once_stimulated(T);
    m19 = worst(m19, twice / fit);
  }
  check(m19 < 0.05, "[b] M19 fit = emission with 1 - e^-x applied twice, 1400-20000 K", m19);

  double low = 0.0;
  for (double T : {10., 20., 50., 100., 200., 400., 700., 1000., 1400.})
    low = worst(low, emission(T) * rho() / pairs / low_energy_limit(T));
  check(low < 0.15, "[c] low-energy limit, 10-1400 K", low);

  double jump = 0.0;
  for (double T : {1400.0, 10080.0}) {
    const auto a = d::hm_ff_theta_powers(T * (1.0 - 1.0e-9));
    const auto b = d::hm_ff_theta_powers(T * (1.0 + 1.0e-9));
    for (double lam : {0.25, 0.5, 1.0, 3.0, 10.0, 100.0})
      jump = worst(jump, d::hm_ff_tab(lam, a) / d::hm_ff_tab(lam, b));
  }
  check(jump < 1.0e-6, "[d] continuous at 1400 and 10080 K", jump);
  return failures ? 1 : 0;
}
