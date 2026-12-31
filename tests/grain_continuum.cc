// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>

#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

namespace {

using namespace arche;
using Metal = Nakauchi2021;
using Prim = Nakauchi2019;

int failures = 0;

void check(bool pass, const char* name) {
  std::printf("%s %s\n", pass ? "PASS" : "FAIL", name);
  failures += !pass;
}

bool near(double a, double b, double tolerance) {
  return std::abs(a - b) <= tolerance * std::max(std::abs(a), std::abs(b));
}

std::array<double, Metal::N_sp> mixture() {
  using Sp = Metal::Sp;
  std::array<double, Metal::N_sp> y{};
  y[Sp::H] = 0.68;
  y[Sp::H2] = 0.15;
  y[Sp::He] = 0.0833;
  y[Sp::e] = y[Sp::Hp] = 0.02;
  y[Sp::Hm] = 1.0e-7;
  return y;
}

constexpr double nH = 1.0e15;
constexpr double mH = kMassPerHConstant;
constexpr double rho = nH * (mH * phys::m_p);
constexpr double T = 3500.0;
constexpr double sigma4 = 4.0 * phys::sigma_B;

double fourth(double t) { return t * t * t * t; }

double smooth_escape(double tau) {
  return 1.0 / ((1.0 + tau) * (1.0 + tau / 10.0));
}

}  // namespace

int main() {
  using Sp = Metal::Sp;
  auto y = mixture();
  const double H = nH * y[Sp::H], Hp = nH * y[Sp::Hp], e = nH * y[Sp::e],
               Hm = nH * y[Sp::Hm], H2 = nH * y[Sp::H2], He = nH * y[Sp::He];
  const std::array<double, 6> densities{H, Hp, e, Hm, H2, He};
  const double thin = cnt_thin_abund<Sp, Metal::N_sp>(y, nH, T, mH).total();
  constexpr double thin_nH = 1e10, thin_T = 300.0, thin_column = 1e-6;
  constexpr double thin_rho = thin_nH * (mH * phys::m_p);
  const std::array<double, 6> thin_densities{
      y[Sp::H] * thin_nH, y[Sp::Hp] * thin_nH, y[Sp::e] * thin_nH,
      y[Sp::Hm] * thin_nH, y[Sp::H2] * thin_nH, y[Sp::He] * thin_nH};
  const auto& [h, hp, ne, hm, h2, he] = thin_densities;
  const auto thin_pm = gas_planck_means(thin_T, thin_rho, h, hp, ne, hm, h2, he);
  const double cold_thin = cnt_thin_abund<Sp, Metal::N_sp>(y, thin_nH, thin_T, mH).total();
  const auto r = grain_continuum(thin_nH, thin_T, 0.0, thin_column, 1e-3, mH, 100.0,
                                 thin_densities, cold_thin, ContEscape::step);
  const double dust_t4 = fourth(r.T_gr);
  const double intensity = -std::expm1(-r.photons.tau) *
                           (r.photons.gas * fourth(thin_T) + r.photons.dust * dust_t4) /
                           (r.photons.gas + r.photons.dust);
  const double roundoff = 16.0 * std::numeric_limits<double>::epsilon();
  const double thin_planck_depth = (thin_pm.kP + r.k_gr) * thin_column;
  check(r.k_gr > 0.0 && r.tau == 0.0 && thin_planck_depth < 1e-4 &&
            near(intensity, -std::expm1(-thin_planck_depth) / (thin_pm.kP + r.k_gr) *
                                (thin_pm.kP_em * fourth(thin_T) + r.k_gr * dust_t4), roundoff),
        "thin integrated field equals the exact grey emission and transmission");
  check(near(r.gas + r.gr, cold_thin + sigma4 * r.k_gr * dust_t4, roundoff),
        "thin escaping energy equals the species emissivity fits plus dust");

  const std::array<double, 6> vacuum{};
  constexpr double dust_column = 100.0, dust_Z = 1e-2, bg = 57.0;
  const auto dust_only = grain_continuum(thin_nH, thin_T, bg, dust_column, dust_Z, mH,
                                         100.0, vacuum, 0.0, ContEscape::step);
  double legacy_Td = 100.0, legacy_tau, legacy_beta, legacy_field;
  grtemp_consistent(thin_nH, thin_T, dust_column, 0.0, dust_Z, bg, mH,
                    GrainBalance::EmitterField, legacy_Td, legacy_tau, legacy_beta,
                    legacy_field);
  check(dust_only.k_gr > 0.0 && dust_only.gas == 0.0 &&
            near(dust_only.T_gr, legacy_Td, 1e-11) &&
            near(dust_only.tau, legacy_tau, 1e-11),
        "dust-only balance agrees with the step-law emitter-field root");

  // A warm non-LTE gas tests the absorption mean at the dust temperature.
  constexpr double warm_nH = 1e9, warm_T = 3000.0, warm_Z = 1e-6;
  constexpr double warm_rho = warm_nH * (mH * phys::m_p);
  const std::array<double, 6> atomic{warm_nH * 0.999, warm_nH * 1e-3,
                                     warm_nH * 1e-3, warm_nH * 1e-9, 0, 0};
  const auto& [ah, ap, ae, am, a2, ahe] = atomic;
  auto ya = y;
  ya[Sp::H] = ah / warm_nH;
  ya[Sp::Hp] = ya[Sp::e] = ae / warm_nH;
  ya[Sp::Hm] = am / warm_nH;
  ya[Sp::H2] = ya[Sp::He] = 0.0;
  const double warm_thin = cnt_thin_abund<Sp, Metal::N_sp>(ya, warm_nH, warm_T, mH).total();
  const auto warm_pm = gas_planck_means(warm_T, warm_rho, ah, ap, ae, am, a2, ahe);
  const auto warm_budget = gas_planck_means(warm_T, warm_rho, ah, ap, ae, am, a2, ahe, false);
  const double gas_k = gas_mean_opacity(warm_T, warm_rho, ah, ap, ae, am, a2, ahe).k_eff();
  for (const double column : {1.0 / gas_k, 3.5e5 / warm_pm.kP}) {
    const bool thick = column > 1.0 / gas_k;
    const auto warm = grain_continuum(warm_nH, warm_T, bg, column, warm_Z, mH, bg,
                                      atomic, warm_thin, ContEscape::smooth);
    const double td4 = fourth(warm.T_gr);
    const double kp_mix = warm_budget.kP + warm.k_gr;
    const double dust_abs =
        gas_planck_means(warm.T_gr, warm_rho, ah, ap, ae, am, a2, ahe, false).kP;
    const double dust_mix = dust_abs + warm.k_gr;
    const double beta_dust = smooth_escape(warm.tau * std::sqrt(dust_mix / kp_mix));
    const double gas_escape = warm_thin * warm.escape * (1.0 - fourth(bg / warm_T));
    const double dust_escape = sigma4 * warm.k_gr * (td4 - fourth(bg)) * beta_dust;
    const double gas_to_dust = sigma4 * warm_budget.kP_em * (fourth(warm_T) - fourth(bg)) *
                                (warm.k_gr / kp_mix) * (1.0 - warm.escape);
    const double dust_to_gas = sigma4 * warm.k_gr * (td4 - fourth(bg)) *
                                (dust_abs / dust_mix) * (1.0 - beta_dust);
    const double exchange = gas_to_dust - dust_to_gas;
    std::printf("Warm Td %.9g, X %.9g, gas %.9g, gas escape %.9g, dust escape %.9g\n",
                warm.T_gr, exchange, warm.gas, gas_escape, dust_escape);
    check(warm.T_gr < 0.5 * warm_T && warm.k_gr > 0.0 && (thick ? exchange < 0.0 : exchange > 0.0) &&
              near(warm.gas, gas_escape + exchange, 1e-11) &&
              near(warm.gas + warm.gr, gas_escape + dust_escape, 1e-8) &&
              warm.gas + warm.gr <= (gas_escape + dust_escape) * (1.0 + 1e-8),
          "unequal-temperature exchange excludes ground-state H recombination and conserves energy");
    check(warm.k_gr < warm_budget.kP &&
              near(warm.dust_absorbed, dust_to_gas / (sigma4 * warm.k_gr * (td4 - fourth(bg))), 1e-11),
          "gas-dominated opacity uses the dust spectrum for gas absorption");
    if (thick) {
      const double thick_X = sigma4 * warm.k_gr *
          (warm_budget.kP_em * (fourth(warm_T) - fourth(bg)) / kp_mix -
           dust_abs * (td4 - fourth(bg)) / dust_mix);
      check(warm.escape < 1e-5 && beta_dust < 1e-5 &&
                near(exchange, thick_X, 1e-4), "thick exchange approaches each emitter's absorption share");
    }
  }

  // Electron scattering dominates the extinction of this dilute ionized cell.
  // The trapped term dominates even though the Planck depth is small.
  constexpr double ion_T = 1500.0, ion_nH = 1e6, ion_Z = 1e-6;
  constexpr double ion_rho = ion_nH * (mH * phys::m_p);
  const std::array<double, 6> ionized{0, ion_nH, ion_nH, 0, 0, 0};
  const auto ion_gas = gas_mean_opacity(ion_T, ion_rho, 0, ion_nH, ion_nH, 0, 0, 0);
  const double ion_column = 1.0 / ion_gas.k_eff();
  const auto ion = grain_continuum(ion_nH, ion_T, bg, ion_column, ion_Z, mH, bg,
                                    ionized, 0.0, ContEscape::smooth);
  const auto ion_emit = gas_planck_means(ion_T, ion_rho, 0, ion_nH, ion_nH, 0, 0, 0, false);
  const auto ion_abs = gas_planck_means(ion.T_gr, ion_rho, 0, ion_nH, ion_nH, 0, 0, 0, false);
  const double ion_dust_mix = ion_abs.kP + ion.k_gr;
  const double ion_gas_mix = ion_emit.kP + ion.k_gr;
  const double ion_beta_dust = smooth_escape(ion.tau * std::sqrt(ion_dust_mix / ion_gas_mix));
  const double ion_X = sigma4 * ion.k_gr *
      ((1.0 - ion.escape) / ion_gas_mix * ion_emit.kP_em * (fourth(ion_T) - fourth(bg)) -
       (1.0 - ion_beta_dust) / ion_dust_mix *
         ion_abs.kP * (fourth(ion.T_gr) - fourth(bg)));
  const double ion_planck_depth = ion_gas_mix * ion_column;
  std::printf("Ionized Td %.9g, X %.9g, gas %.9g, tau %.9g, Planck depth %.9g\n",
              ion.T_gr, ion_X, ion.gas, ion.tau, ion_planck_depth);
  check(ion.k_gr > 0.0 && ion.tau > 0.5 && ion.tau < 2.0 &&
            1.0 - ion.escape > -std::expm1(-ion_planck_depth) && near(ion.gas, ion_X, 1e-11),
        "the trapped term dominates the exchange near unit effective depth");

  // Collision-induced absorption and emission have identical Planck means
  // (Matsukoba et al. 2019 eqs. A2, A5). The mean includes scattering in k_R.
  const double cold = 700.0;
  const std::array<double, 6> molecular{0, 0, 0, 0, H2, He};
  const auto lte = grain_continuum(nH, cold, cold, 1e4, 1e-2, mH, 650.0,
                                   molecular, thin, ContEscape::model_default);
  check(lte.tau > 1.0 && near(lte.T_gr, cold, 1e-12) &&
            std::abs(lte.gas) <= 1e-12 * thin && std::abs(lte.gr) <= 1e-12 * thin,
        "common-temperature LTE balance at finite optical depth");

  // The cold ionized cells use the half-Jeans column and a redshift-20 bath.
  constexpr double scan_bg = 57.225;
  for (const auto law : {ContEscape::smooth, ContEscape::step}) {
    for (const double t : {scan_bg, scan_bg * (1.0 + 5e-13)}) {
      const std::array<double, 6> particles{8e3, 1.0, 1.0, 1e-6, 500.0, 833.0};
      const auto cell = grain_continuum(1e4, t, scan_bg, 0.01, 1e-8, mH,
                                        2.0 * scan_bg, particles, 1e-30, law);
      check(cell.k_gr > 0.0 && cell.T_gr >= scan_bg &&
                (t == scan_bg ? cell.T_gr == scan_bg && cell.gas == 0.0 && cell.gr == 0.0
                              : near(cell.T_gr, scan_bg, 1e-12)),
            "a hot seed converges at or within roundoff-scale distance of the bath");
    }
  }
  const auto evaporated = grain_continuum(1e7, 12000.0, scan_bg, 1.0, 1e-6, mH,
                                          12000.0, vacuum, 0.0, ContEscape::smooth);
  check(evaporated.k_gr == 0.0 && !evaporated.at_upper_bound,
        "evaporated dust does not flag a bound hit");

  constexpr double partition_T = 100.0, partition_nH = 1e4;
  const double partition_rho = partition_nH * (mH * phys::m_p);
  const std::array<double, 6> partition_ions{0, partition_nH, partition_nH, 0, 0, 0};
  const double absorption = gas_planck_means(partition_T, partition_rho,
                                              0, partition_nH, partition_nH, 0, 0, 0, false).kP;
  for (const auto law : {ContEscape::smooth, ContEscape::step}) {
    for (const auto z : {100.0, 1e-12}) {
      const double mixture_depth_per_column = absorption + z * detail::kp_gr(partition_rho, partition_T);
      double error = 0.0, ratio = 0.0;
      bool correct = true;
      for (int i = 0; i <= 40; ++i) {
        const double x = std::pow(10.0, -3.0 + i / 10.0);
        const auto cell = grain_continuum(partition_nH, partition_T, partition_T,
            x / mixture_depth_per_column, z, mH, partition_T, partition_ions, 0.0, law);
        const double retained = cell.dust_absorbed * mixture_depth_per_column / absorption;
        error = std::max(error, std::abs(cell.escape + retained - 1.0));
        ratio = cell.tau / x;
        correct &= cell.k_gr > 0.0 && std::isfinite(retained) &&
                   (law != ContEscape::step || cell.tau > 1.0 || retained == 0.0);
      }
      std::printf("Photon partition: law %d Z %.1e tau/(K Sigma) %.6g max error %.3g\n",
                  static_cast<int>(law), z, ratio, error);
      check(correct && error <= 1e-14 && (z > 1.0 ? near(ratio, 1.0, 1e-3) : ratio > 10.0),
            "escape plus retention is unity across Planck depths from 1e-3 to 10");
    }
  }

  bool bounded = true, above_background = true;
  int surviving = 0;
  double max_absorbed = 0.0, min_Td = 400.0;
  for (double density : {1e8, 1e9, 1e10, 1e11})
    for (double t : {100.0, 200.0, 300.0, 400.0})
      for (double ye : {1e-4, 3e-4, 1e-3})
        for (double z : {1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0}) {
          const double mass_density = density * (mH * phys::m_p);
          const double column = 0.5 * mass_density *
              std::sqrt(phys::pi * phys::k_B * t / (phys::G * 1.27 * phys::m_p * mass_density));
          const std::array<double, 6> particles{0.8 * density, ye * density, ye * density,
                                               1e-10 * density, 0.05 * density, 0.0833 * density};
          for (const auto law : {ContEscape::smooth, ContEscape::step})
            for (double seed : {1.0, scan_bg, 0.5 * t, t, 3000.0}) {
              const auto cell = grain_continuum(density, t, scan_bg, column, z, mH, seed,
                                                particles, 0.0, law);
              bounded &= cell.dust_absorbed >= 0.0 && cell.dust_absorbed <= 1.0;
              above_background &= cell.T_gr >= scan_bg;
              surviving += cell.k_gr > 0.0;
              max_absorbed = std::max(max_absorbed, cell.dust_absorbed);
              min_Td = std::min(min_Td, cell.T_gr);
            }
        }
  std::printf("Cold ionized scan: %d surviving roots, max absorption %.9g, min Td %.9g K\n",
              surviving, max_absorbed, min_Td);
  check(bounded && above_background && surviving > 0 && max_absorbed > 0.0,
        "ionized cells absorb a bounded dust fraction and stay above the bath for every seed");

  struct IonizedState {
    double nH, T, metallicity, electron, root;
  };
  for (const auto& state : {IonizedState{1e9, 300.0, 1e-2, 1e-2, 128.2},
                            IonizedState{1e9, 400.0, 1e-2, 1e-2, 141.7},
                            IonizedState{1e11, 1200.0, 1e-4, 1e-2, 1275.3},
                            IonizedState{1e9, 400.0, 1e-2, 1e-3, 83.36}}) {
    // Not a structured binding: C++17 does not let the lambda below capture one.
    const double density = state.nH, t = state.T, z = state.metallicity,
                 ye = state.electron, expected = state.root;
    const double mass_density = density * (mH * phys::m_p);
    const double column = 0.5 * mass_density *
        std::sqrt(phys::pi * phys::k_B * t / (phys::G * 1.27 * phys::m_p * mass_density));
    std::array<double, Metal::N_sp> ionized{};
    ionized[Sp::H] = 0.8;
    ionized[Sp::Hp] = ionized[Sp::e] = ye;
    ionized[Sp::Hm] = 1e-10;
    ionized[Sp::H2] = 0.05;
    ionized[Sp::He] = 0.0833;
    const std::array<double, 6> particles{
        ionized[Sp::H] * density, ionized[Sp::Hp] * density, ionized[Sp::e] * density,
        ionized[Sp::Hm] * density, ionized[Sp::H2] * density, ionized[Sp::He] * density};
    const double emission = cnt_thin_abund<Sp, Metal::N_sp>(ionized, density, t, mH).total();
    auto solve = [&](double seed) {
      return grain_continuum(density, t, scan_bg, column, z, mH, seed,
                              particles, emission, ContEscape::smooth);
    };
    const auto cold_root = solve(scan_bg);
    bool same_root = near(cold_root.T_gr, expected, 5e-4);
    for (double seed = 60.0; seed <= 1.2 * t; seed *= 1.05) {
      const auto result = solve(seed);
      same_root &= result.k_gr > 0.0 && near(result.T_gr, cold_root.T_gr, 1e-10);
    }
    std::printf("Smooth root at nH %.0e T %.0f K y(e) %.0e: %.6f K\n",
                density, t, ye, cold_root.T_gr);
    check(same_root, "smooth escape selects one surviving root across the cold ionized seed sweep");
  }

  auto at_switch = [&](double n) {
    const std::array<double, 6> d{0.8 * n, 1e-8 * n, 1e-8 * n,
                                   1e-12 * n, 0.05 * n, 0.0833 * n};
    return grain_continuum(n, 400.0, bg, 100.0, 1e-3, mH, bg, d, 0.0, ContEscape::smooth);
  };
  const auto below = at_switch(9.99e12), above = at_switch(1.001e13);
  const auto closer_below = at_switch(9.999e12), closer_above = at_switch(1.0001e13);
  const double jump = std::abs(above.T_gr - below.T_gr);
  const double closer_jump = std::abs(closer_above.T_gr - closer_below.T_gr);
  std::printf("Threshold at %.9g / %.9g K: gaps %.6g / %.6g K\n",
              below.T_gr, above.T_gr, jump, closer_jump);
  check(below.k_gr > 0.0 && above.k_gr > 0.0 && closer_below.k_gr > 0.0 &&
            closer_above.k_gr > 0.0 && jump < 0.1 && closer_jump <= 0.15 * jump + 1e-9,
        "surviving dust converges continuously through the chemistry threshold");

  // Test an attachment source with H- depleted, allowing radiative heating
  // above the kinetic temperature and reverse collisional heat flow.
  constexpr double hot_n = 1e13, hot_T = 1000.0;
  const auto hot_dust = grain_continuum(hot_n, hot_T, bg, 50.0, 1.0, mH, hot_T,
                                      {hot_n, 1e10, 1e10, 0.0, 0.0, 0.0}, 0.0, ContEscape::smooth);
  std::printf("Non-LTE dust: Td/T %.9g, upper-bound hit %d\n",
              hot_dust.T_gr / hot_T, hot_dust.at_upper_bound);
  check(hot_dust.k_gr > 0.0 && hot_dust.T_gr > hot_T && hot_dust.T_gr <= 1e4 &&
            !hot_dust.at_upper_bound && hot_dust.gas > 0.0 && hot_dust.gr < 0.0,
        "radiative heating yields a surviving superthermal root with heat flow to gas");

  auto solar_y = ya;
  solar_y[Sp::Hm] = 1e-9;
  solar_y[Sp::He] = 0.0833;
  constexpr double solar_T = 6000.0, solar_column = 100.0;
  const std::array<double, 6> solar_d{ah, ap, ae, am, 0.0, solar_y[Sp::He] * warm_nH};
  const double fit = cnt_thin_abund<Sp, Metal::N_sp>(solar_y, warm_nH, solar_T, mH).total();
  const auto solar = grain_continuum(warm_nH, solar_T, bg, solar_column, 1.0, mH, bg,
                                     solar_d, fit, ContEscape::smooth);
  const double exchange = solar.gas - fit * solar.escape * (1.0 - fourth(bg / solar_T));
  const double spectral = sigma4 * fourth(solar_T) *
      gas_planck_means(solar_T, warm_rho, ah, ap, ae, am, 0.0, solar_d[5], false).kP_em;
  std::printf("Solar exchange: X/fit %.9g, X/spectral %.9g, spectral/fit %.9g\n",
              exchange / fit, exchange / spectral, spectral / fit);
  check(solar.k_gr > 0.0 && exchange > 0.0 && exchange <= spectral && spectral / fit > 0.97 &&
            spectral / fit < 0.99,
        "solar dust respects the spectral budget and quantifies the fitted budget mismatch");

  ChemParams p;
  p.T_rad = 52.0;
  p.T_gr_K = 800.0;
  p.cont_emission = ContEmission::abundances_tau;
  ChemShielding sh;
  sh.cnt_column = 2.0e2;
  integ::Radiative grain, prim;
  std::array<double, Prim::N_sp> yp{};
  using P = Prim::Sp;
  yp[P::H] = y[Sp::H];
  yp[P::Hp] = y[Sp::Hp];
  yp[P::e] = y[Sp::e];
  yp[P::Hm] = y[Sp::Hm];
  yp[P::H2] = y[Sp::H2];
  yp[P::He] = y[Sp::He];
  integ::continuum_at<Metal>(y, nH, T, p, sh, grain);
  integ::NoEscape es;
  prim = integ::radiative_at<Prim>(yp, nH, T, p, sh, es);
  p.H = yp[P::H];
  p.Hp = yp[P::Hp];
  p.Hm = yp[P::Hm];
  p.H2 = 2.0 * yp[P::H2];
  p.He = yp[P::He];
  p.electron_fraction = yp[P::e];
  const double photon_tau = prim_photon_tau(nH, T, rho, sh.cnt_column, p);
  check(near(grain.tau, prim.tau, roundoff) &&
            near(grain.gas, prim.gas, roundoff) && grain.gr == 0.0 &&
            near(field_dilution(grain.photons.tau), field_dilution(photon_tau), roundoff),
        "zero-metallicity depth, cooling and photon field agree with primordial");
  p.Z_metal = 1.0e-20;
  integ::continuum_at<Metal>(y, nH, T, p, sh, grain);
  check(near(grain.tau, prim.tau, roundoff) && near(grain.cnt, prim.cnt, roundoff) &&
            near(field_dilution(grain.photons.tau), field_dilution(photon_tau), roundoff),
        "vanishing dust asymptote");

  const double edge_T = 3500.0;
  const double T6 = edge_T / 1e6;
  const double edge_rho = 1e-5 * T6 * T6 * T6;
  p.Z_metal = 1e-5;
  sh.cnt_column = 1e4;
  auto at = [&](double t, double density) {
    integ::Radiative result;
    integ::continuum_at<Metal>(y, density / (mH * phys::m_p), t, p, sh, result);
    return result;
  };
  const double eps = 1e-7;
  auto continuous = [](const integ::Radiative& left, const integ::Radiative& right) {
    return left.tau > 0.0 && left.k_gr > 0.0 &&
           near(left.tau, right.tau, 1e-5) && near(left.cnt, right.cnt, 1e-5) &&
           near(left.T_gr, right.T_gr, 1e-5) &&
           near(left.photons.tau, right.photons.tau, 1e-5);
  };
  check(continuous(at(edge_T, edge_rho * (1.0 - eps)),
                   at(edge_T, edge_rho * (1.0 + eps))) &&
            continuous(at(edge_T * (1.0 - eps), edge_rho),
                       at(edge_T * (1.0 + eps), edge_rho)),
        "cooling, dust temperature and both optical depths across the LTE table edge");
  auto double_column = sh;
  double_column.cnt_column *= 2.0;
  integ::Radiative wider;
  integ::continuum_at<Metal>(y, edge_rho / (mH * phys::m_p), edge_T, p, double_column, wider);
  check(wider.tau > at(edge_T, edge_rho).tau &&
            wider.esc < at(edge_T, edge_rho).esc,
        "a supplied host column changes the mixture depth and escape");

  const double cap_tau = continuum_photon_tau(1.01);
  check(std::isfinite(cap_tau) && cap_tau == continuum_photon_tau(1.0) &&
            cap_tau == continuum_photon_tau(std::nextafter(1.0, 0.0)) &&
            near(field_dilution(cap_tau), 1.0, roundoff),
        "saturated dilution is continuous and reaches detailed balance");
  const double invalid_column = std::numeric_limits<double>::quiet_NaN();
  bool invalid_field_rejected = false;
  try {
    grain_continuum(warm_nH, warm_T, bg, invalid_column, 0.0, mH, bg,
                    atomic, warm_thin, ContEscape::smooth);
  } catch (const std::runtime_error&) {
    invalid_field_rejected = true;
  }
  check(std::isnan(continuum_photon_tau(invalid_column)) && invalid_field_rejected,
        "NaN dilution is rejected before rates can use the invalid field");

  for (const double seed_nH : {1e10, 1e12}) {
    constexpr double seed_T = 2529.0, seed_Z = 1e-4;
    const double seed_rho = seed_nH * (mH * phys::m_p);
    const double column = seed_rho * 0.5 * std::sqrt(phys::pi * phys::k_B * seed_T /
                                              (phys::G * 1.27 * phys::m_p * seed_rho));
    const std::array<double, 6> seed_species{0.8 * seed_nH, 8e-9 * seed_nH,
                                            8e-9 * seed_nH, 0, 0.05 * seed_nH, 0};
    const auto cold_seed = grain_continuum(seed_nH, seed_T, bg, column, seed_Z, mH,
                                           20.0, seed_species, 0.0, ContEscape::step);
    const auto warm_seed = grain_continuum(seed_nH, seed_T, bg, column, seed_Z, mH,
                                           1000.0, seed_species, 0.0, ContEscape::step);
    const auto hot_seed = grain_continuum(seed_nH, seed_T, bg, column, seed_Z, mH,
                                          seed_T, seed_species, 0.0, ContEscape::step);
    auto legacy = [&](double initial) {
      double kd, kg, gr, gas, cnt, tau, escape;
      cnt_cool_metal_consistent(seed_nH, seed_T, bg, column, seed_Z, mH,
                                 GrainBalance::EmitterField, initial, kd, kg, gr, gas,
                                 cnt, tau, escape);
      return std::array<double, 3>{initial, kd, tau};
    };
    const auto old_cold = legacy(20.0), old_hot = legacy(seed_T);
    std::printf("nH %.0e: mixture seeds %.2f/%.2f K (tau %.3g/%.3g), "
                "legacy seeds %.2f/%.2f K (tau %.3g/%.3g)\n",
                seed_nH, cold_seed.T_gr, hot_seed.T_gr, cold_seed.tau, hot_seed.tau,
                old_cold[0], old_hot[0], old_cold[2], old_hot[2]);
    check(near(cold_seed.T_gr, warm_seed.T_gr, 1e-11) &&
              cold_seed.k_gr > 0.0 && hot_seed.k_gr == 0.0 &&
              old_cold[1] > 0.0 && old_hot[1] == 0.0,
          "surviving dust root agrees for cool seeds; legacy and mixture have evaporated branches");
  }

  const double kp = gas_planck_means(cold, rho, 0, 0, 0, 0, H2, He).kP;
  const auto ext = gas_mean_opacity<true>(cold, rho, 0, 0, 0, 0, H2, He);
  const double expected = std::sqrt((kp + lte.k_gr) * ext.rosseland(rho, lte.k_gr));
  check(lte.k_gr > 0.0 && near(lte.tau / 1e4, expected, roundoff),
        "grey dust enters the gas spectrum before the harmonic average");
  const auto table = std::make_unique<MetalGrainTable>(make_metal_grain_table(METAL_CHEM_TABLE));
  integ::Context<Metal> context;
  context.nH = warm_nH;
  context.p = &p;
  context.shield = &sh;
  context.tbl = table.get();
  sh.cnt_column = 1.0 / gas_k;
  p.T_gr_K = bg;
  p.Z_metal = warm_Z;
  auto state = ya;
  state[Sp::H] = 0.8;
  state[Sp::H2] = 0.09;
  state[Sp::He] = 0.0833;
  state[Sp::Hm] = 1e-5;
  context.h = 10.0;
  context.T_in = warm_T;
  context.y0 = state;
  context.e0 = integ::eos_energy<Metal>(state, warm_T, mH);
  context.rad_implicit = true;
  constexpr int N = Metal::N_sp, M = N + 1;
  auto base = std::make_unique<integ::Eval<Metal>>();
  std::array<double, M * M> matrix;
  integ::evaluate(context, state, warm_T, base.get());
  integ::assemble_newton_matrix(context, state, warm_T, warm_T, context.h, *base, matrix);
  bool columns_ok = true;
  for (int j : {Sp::H, Sp::Hp, Sp::e, Sp::Hm, Sp::H2, Sp::He}) {
    const double dy = 1e-4 * state[j];
    auto plus = state, minus = state;
    plus[j] += dy;
    minus[j] -= dy;
    auto ep = std::make_unique<integ::Eval<Metal>>();
    auto em = std::make_unique<integ::Eval<Metal>>();
    integ::evaluate(context, plus, warm_T, ep.get());
    integ::evaluate(context, minus, warm_T, em.get());
    std::array<double, M> ref;
    double norm = 0.0;
    for (int i = 0; i < N; ++i) {
      ref[i] = (ep->r[i] - em->r[i]) / (plus[j] - minus[j]);
      norm = std::max(norm, std::abs(ref[i]));
    }
    double species_error = 0.0;
    for (int i = 0; i < N; ++i)
      species_error = std::max(species_error, std::abs(base->J[i * N + j] - ref[i]) /
                                                  std::max(std::abs(ref[i]), 1e-3 * norm));
    const double energy = (ep->F[N] - em->F[N]) / (plus[j] - minus[j]);
    const double error = std::abs(matrix[N * M + j] - energy);
    const double energy_noise = roundoff * std::abs(base->F[N]) /
                                (integ::kFdYRel * state[j]);
    std::printf("Jacobian column %d: species error %.3g, energy %.9g vs %.9g\n",
                j, species_error, matrix[N * M + j], energy);
    columns_ok &= norm > 0.0 && species_error <= 5e-3 &&
                  error <= 5e-3 * std::abs(energy) + energy_noise;
  }
  check(columns_ok, "six continuum columns match centered differences of the full RHS and energy residual");

  // Compare the saturated photo coefficients with an explicitly black field
  // on a cold dense state. Keep a nonzero dust contribution at T_gr != T.
  const auto saturated = grain_continuum(1e13, 300.0, bg, 1e4, 1e-3, mH, bg,
                                          {8e12, 1e9, 1e9, 1e3, 9e11, 8e11},
                                          0.0, ContEscape::smooth);
  auto black = saturated.photons;
  black.tau = 700.0;
  p.T_gr_K = saturated.T_gr;
  p.H = 0.8;
  p.H2 = 0.18;
  p.He = 0.08;
  p.Hp = p.electron_fraction = 1e-4;
  std::array<double, 2 * Metal::N_react> rates, black_rates;
  compute_base_rates<Metal>(1e13, 300.0, 1.27, p, *table, rates, 0.0, &saturated.photons);
  compute_base_rates<Metal>(1e13, 300.0, 1.27, p, *table, black_rates, 0.0, &black);
  check(saturated.photons.tau == cap_tau && saturated.k_gr > 0.0 &&
            std::equal(rates.begin(), rates.end(), black_rates.begin(),
                       [](double a, double b) { return std::isfinite(a) && near(a, b, 1e-14); }),
        "cold dense reverse coefficients are finite and equal the saturated field limit");

  // Use the fine-step regime to measure the order of the thermal update.
  auto track = [&](int steps) {
    auto cell = std::make_unique<ChemCell<Metal>>();
    cell->state.nH = 1e10;
    cell->state.T_K = 500.0;
    cell->state.mu = 1.27;
    cell->state.gamma = 5.0 / 3.0;
    auto& start = cell->state.y;
    start[Sp::H] = 0.799998;
    start[Sp::H2] = 0.1;
    start[Sp::e] = start[Sp::Hp] = 2e-6;
    start[Sp::He] = 0.0833;
    start[Sp::Gr_v] = 1.0;
    ChemParams controls = p;
    controls.Z_metal = 1e-3;
    controls.T_gr_K = bg;
    sh.cnt_column = 1.0;
    const double dt = 2e5 / steps;
    double energy = thermo::specific_internal_energy(
        thermo::make_eos_composition<Metal>(start, mH), cell->state.T_K);
    bool solved = true;
    for (int i = 0; i < steps && solved; ++i) {
      const auto result = chem_full_step<Metal>(*cell, dt, controls, sh, *table);
      solved = !result.solver_failed;
      controls.T_gr_K = result.T_gr_K;
      energy -= dt * result.Lambda_net;
      cell->state.T_K =
          thermo::temperature_from_specific_internal_energy<Metal>(cell->state.y, mH, energy);
    }
    return solved ? cell->state.T_K : std::numeric_limits<double>::quiet_NaN();
  };
  const double coarse = track(16), medium = track(32), fine = track(64);
  std::printf("T after 16/32/64 calls: %.9g %.9g %.9g K\n", coarse, medium, fine);
  // Euler gives a leading O(dt) global error, so halving gives a ratio of
  // 1/2. Allow 0.1 for higher-order terms (observed order 0.74 to 1.32).
  const double ratio = (fine - medium) / (medium - coarse);
  std::printf("Timestep error ratio %.9g, order %.6g\n", ratio, -std::log2(ratio));
  check(std::abs(ratio - 0.5) < 0.1, "short mixture track converges at first order");
  return failures != 0;
}
