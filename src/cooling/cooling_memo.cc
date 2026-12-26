// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

// The line-cooling and continuum entry points that keep their last results per thread
// (core/exact_memo.h).  They are compiled here once: every caller in a program reaches
// the same compiled evaluation, so a kept result is exactly what that evaluation
// returns for the same input bits, whatever the callers' own compiler flags.

#include <algorithm>
#include <array>
#include <optional>
#include <stdexcept>

#include "cooling/cooling.h"
#include "cooling/cooling_grain.h"
#include "cooling/cooling_molecular.h"
#include "core/exact_memo.h"

namespace arche {

namespace {

// A molecular line's cooling (co_cool_eval, ...) is a pure function of its five
// arguments.
template <class Eval>
double memo_line(ExactMemo<5, 1, 8>& memo, double nH, double T_K, double y_H2,
                 double Nc, double tau_cnt, Eval eval) {
  const std::array<double, 5> in{nH, T_K, y_H2, Nc, tau_cnt};
  std::array<double, 1> out{};
  if (memo.find(in, out)) return out[0];
  out[0] = eval(nH, T_K, y_H2, Nc, tau_cnt);
  memo.insert(in, out);
  return out[0];
}

}  // namespace

H2CoolingCoeffs h2_cooling_coeffs(double T_K) {
  thread_local ExactMemo<1, 6, 4> memo;
  const std::array<double, 1> in{T_K};
  std::array<double, 6> v{};
  if (!memo.find(in, v)) {
    const H2CoolingCoeffs c = detail::h2_cooling_coeffs_eval(T_K);
    v = {c.L0_H2_H, c.L0_H2_H2, c.L0_H2_He, c.L0_H2_Hp, c.L0_H2_e, c.L_LTE};
    memo.insert(in, v);
  }
  return {v[0], v[1], v[2], v[3], v[4], v[5]};
}

double hd_ncr_coeff(double nH, double T_K) {
  thread_local ExactMemo<2, 1, 4> memo;
  const std::array<double, 2> in{nH, T_K};
  std::array<double, 1> v{};
  if (!memo.find(in, v)) {
    v[0] = detail::hd_ncr_coeff_eval(nH, T_K);
    memo.insert(in, v);
  }
  return v[0];
}

CntThinFactors cnt_thin_factors(double T_K, bool rec) {
  thread_local ExactMemo<2, 6, 4> memo;
  const std::array<double, 2> in{T_K, rec ? 1.0 : 0.0};
  std::array<double, 6> v{};
  if (!memo.find(in, v)) {
    const CntThinFactors f = detail::cnt_thin_factors_eval(T_K, rec);
    v = {f.H_fb, f.Hm_fb, f.Hm_ff, f.H_ff, f.H2H2, f.H2He};
    memo.insert(in, v);
  }
  return {v[0], v[1], v[2], v[3], v[4], v[5]};
}

double co_cool(double nH, double T_K, double y_H2, double Nc_CO,
               double tau_cnt) {
  thread_local ExactMemo<5, 1, 8> memo;
  return memo_line(memo, nH, T_K, y_H2, Nc_CO, tau_cnt, co_cool_eval);
}

double oh_cool(double nH, double T_K, double y_H2, double Nc_OH,
               double tau_cnt) {
  thread_local ExactMemo<5, 1, 8> memo;
  return memo_line(memo, nH, T_K, y_H2, Nc_OH, tau_cnt, oh_cool_eval);
}

double h2o_cool(double nH, double T_K, double y_H2, double Nc_H2O,
                double tau_cnt) {
  thread_local ExactMemo<5, 1, 8> memo;
  return memo_line(memo, nH, T_K, y_H2, Nc_H2O, tau_cnt, h2o_cool_eval);
}

double cii_cool_fs(double nH, double T_K, double y_e, double y_a, double y_m,
                   double tau_cnt, double Nc, double T_rad, double esc[1]) {
  return mol_detail::memo_esc_solve<1>(
      std::array<double, 8>{nH, T_K, y_e, y_a, y_m, tau_cnt, Nc, T_rad}, esc,
      [&] {
        return cii_cool_fs_solve(nH, T_K, y_e, y_a, y_m, tau_cnt, Nc, T_rad,
                                 esc);
      });
}

double cii_cool_meta(double nH, double T_K, double y_e, double tau_cnt,
                     double Nc, double T_rad, double esc[1]) {
  return mol_detail::memo_esc_solve<1>(
      std::array<double, 6>{nH, T_K, y_e, tau_cnt, Nc, T_rad}, esc, [&] {
        return cii_cool_meta_solve(nH, T_K, y_e, tau_cnt, Nc, T_rad, esc);
      });
}

// y_He enters the key only where it is read, so that its changes do not defeat the memo
// of the runs without He collisions.
double ci_cool_fs(double nH, double T_K, double y_e, double y_a, double y_m,
                  double tau_cnt, double Nc, double T_rad, double esc[3],
                  double y_He, const FsCollisionCoef& fc) {
  return mol_detail::memo_esc_solve<3>(
      std::array<double, 13>{nH, T_K, y_e, y_a, y_m, tau_cnt, Nc, T_rad,
                             fc.he == FsHe::On ? y_He : 0.0,
                             static_cast<double>(fc.ci_h),
                             static_cast<double>(fc.h2),
                             static_cast<double>(fc.electron),
                             static_cast<double>(fc.he)},
      esc, [&] {
        return ci_cool_fs_solve(nH, T_K, y_e, y_a, y_m, tau_cnt, Nc, T_rad, esc,
                                y_He, fc);
      });
}

double oi_cool_fs(double nH, double T_K, double y_e, double y_a, double y_m,
                  double tau_cnt, double Nc, double T_rad, double esc[3],
                  double y_He, const FsCollisionCoef& fc) {
  return mol_detail::memo_esc_solve<3>(
      std::array<double, 13>{nH, T_K, y_e, y_a, y_m, tau_cnt, Nc, T_rad,
                             fc.he == FsHe::On ? y_He : 0.0,
                             static_cast<double>(fc.oi_h),
                             static_cast<double>(fc.h2),
                             static_cast<double>(fc.electron),
                             static_cast<double>(fc.he)},
      esc, [&] {
        return oi_cool_fs_solve(nH, T_K, y_e, y_a, y_m, tau_cnt, Nc, T_rad, esc,
                                y_He, fc);
      });
}

void cnt_cool_metal_consistent(double nH, double T_K, double T_rad,
                               double column, double Z_metal, double mH,
                               GrainBalance balance, double& T_gr_K,
                               double& k_gr, double& k_gas, double& Lambda_gr,
                               double& Lambda_gas, double& Lambda_cnt,
                               double& tau_cnt, double& esc_cnt) {
  thread_local ExactMemo<8, 8, 8> memo;
  const std::array<double, 8> in{nH,      T_K, T_rad,  column,
                                 Z_metal, mH,  T_gr_K, static_cast<double>(balance)};
  std::array<double, 8> out{};
  if (!memo.find(in, out)) {
    cnt_cool_metal_consistent_solve(nH, T_K, T_rad, column, Z_metal, mH,
                                    balance, T_gr_K, k_gr, k_gas, Lambda_gr,
                                    Lambda_gas, Lambda_cnt, tau_cnt, esc_cnt);
    memo.insert(in, {T_gr_K, k_gr, k_gas, Lambda_gr, Lambda_gas, Lambda_cnt,
                     tau_cnt, esc_cnt});
    return;
  }
  T_gr_K = out[0];
  k_gr = out[1];
  k_gas = out[2];
  Lambda_gr = out[3];
  Lambda_gas = out[4];
  Lambda_cnt = out[5];
  tau_cnt = out[6];
  esc_cnt = out[7];
}

namespace {

GrainContinuum solve_grain_continuum(
    double nH, double T, double T_rad, double column, double metallicity,
    double mH, double T_seed, const std::array<double, 6>& densities,
    double thin, ContEscape escape) {
  const double rho = nH * (mH * phys::m_p);
  const auto& [H, Hp, e, Hm, H2, He] = densities;
  const auto pm = gas_planck_means(T, rho, H, Hp, e, Hm, H2, He);
  // Ground-state recombination photons are recycled locally by H (case B).
  // The full spectrum still sets diffusion and the reverse-rate field.
  const auto thermal = metallicity == 0.0
                           ? pm
                           : gas_planck_means(T, rho, H, Hp, e, Hm, H2, He, false);
  const double bound = gas_rosseland_bound(T, rho, H, Hp, e, Hm, H2, He);
  const double dust_scale = metallicity * dust_per_gram_factor(mH);
  std::optional<GasExtinctionSpectrum> spectrum;
  auto depth_opacity = [&](double dust) {
    // The Rosseland arithmetic bound acquires the same grey dust opacity
    // as the harmonic mean. The photon field below uses the uncut Planck depth.
    const double planck = pm.kP + dust;
    const double w = cont_thin_weight(std::sqrt(planck * (bound + dust)) * column);
    if (w == 0.0) return 0.0;
    if (!spectrum) {
      const auto& [h, hp, ne, hm, h2, he] = densities;
      spectrum.emplace(gas_mean_opacity<true>(T, rho, h, hp, ne, hm, h2, he));
    }
    return w * std::sqrt(planck * spectrum->rosseland(rho, dust));
  };
  auto excess = [T_rad](double t) {
    return (t - T_rad) * (t + T_rad) * (t * t + T_rad * T_rad);
  };
  const double T4 = T * T * T * T, gas_excess = excess(T);
  auto escape_at = [escape](double tau) {
    return escape == ContEscape::step
               ? (tau > 1.0 ? 1.0 / (tau * tau) : 1.0)
               : 1.0 / ((1.0 + tau) * (1.0 + 0.1 * tau));
  };
  struct Transfer {
    double tau, gas_escape, dust_escape, exchange_per_dust, emission_column, dust_absorbed;
  };
  auto transfer = [&](double Td, double dust) {
    const double tau = depth_opacity(dust) * column;
    const double gas_escape = escape_at(tau);
    const double emission_column = continuum_emission_column(pm.kP + dust, column);
    if (dust == 0.0) return Transfer{tau, gas_escape, 1.0, 0.0, emission_column, 0.0};
    const auto& [h, hp, ne, hm, h2, he] = densities;
    const double gas_abs = Td == T
                               ? thermal.kP
                               : gas_planck_means(Td, rho, h, hp, ne, hm, h2, he, false).kP;
    const double gas_planck = thermal.kP + dust;
    const double dust_planck = gas_abs + dust;
    // Use the common diffusion factor with the grain spectrum's thermal
    // Planck depth. The escape complement is shared by the true absorbers
    // (Rybicki & Lightman 1979, Sect. 1.2).
    const double dust_escape = escape_at(tau * std::sqrt(dust_planck / gas_planck));
    const double gas_column = (1.0 - gas_escape) / gas_planck;
    const double dust_absorbed = (1.0 - dust_escape) * (gas_abs / dust_planck);
    // Exchange the temperature excesses over the common background.
    const double exchange = gas_column * thermal.kP_em * gas_excess
                            - dust_absorbed * excess(Td);
    return Transfer{tau, gas_escape, dust_escape, exchange, emission_column, dust_absorbed};
  };

  double Td = T;
  // Upper temperature of the Semenov et al. (2003, p. 611) opacity models.
  constexpr double opacity_temperature_max = 1.0e4;
  if (dust_scale > 0.0) {
    Td = T_seed > 0.0 ? T_seed : std::max(T, T_rad);
    double unused_tau, unused_escape, unused_field;
    // Search through the full temperature range of the Semenov et al. (2003)
    // opacity models. A non-LTE gas source can heat grains above T.
    const double lower = T >= T_rad ? T_rad : 0.0;
    Td = std::max(Td, lower);
    detail::grtemp_consistent_search(
        nH, T, T_rad, column, 0.0, metallicity, mH, Td, unused_tau,
        unused_escape, unused_field,
        [&](double trial, double kp, const GrainDepth&, double nH_L) {
          const auto field = transfer(trial, kp * dust_scale);
          return kp * (field.dust_escape * excess(trial) - field.exchange_per_dust)
                 - nH_L;
        }, opacity_temperature_max, lower);
  }
  const double kg = detail::kp_gr(rho, Td) * dust_scale;
  const bool at_upper_bound = kg > 0.0 && Td >= std::max({T, T_rad, opacity_temperature_max});
  const auto field = transfer(Td, kg);
  const double thin_k = thin / (4.0 * phys::sigma_B * T4);
  const double exchange = 4.0 * phys::sigma_B * kg * field.exchange_per_dust;
  const double gas = 4.0 * phys::sigma_B * gas_excess * thin_k * field.gas_escape
                     + exchange;
  const double gr = 4.0 * phys::sigma_B * kg * excess(Td) * field.dust_escape
                    - exchange;
  const double dilution = (pm.kP_em + kg) * field.emission_column;
  if (std::isnan(dilution))
    throw std::runtime_error("grain continuum photon dilution is NaN");
  return {Td, kg, depth_opacity(0.0), gas, gr, field.tau, field.gas_escape,
          {continuum_photon_tau(dilution), pm.kP_em, kg}, field.dust_absorbed, at_upper_bound};
}

}  // namespace

GrainContinuum grain_continuum(double nH, double T, double T_rad, double column,
                               double metallicity, double mH, double T_seed,
                               const std::array<double, 6>& densities,
                               double thin, ContEscape escape) {
  const auto& [H, Hp, e, Hm, H2, He] = densities;
  const std::array<double, 15> key{
      nH, T, T_rad, column, metallicity, mH, T_seed, H, Hp, e, Hm, H2, He, thin,
      static_cast<double>(escape)};
  thread_local ExactMemo<15, 12, 8> memo;
  std::array<double, 12> v{};
  if (memo.find(key, v))
    return {v[0], v[1], v[2], v[3], v[4], v[5], v[6], {v[7], v[8], v[9]}, v[10], v[11] != 0.0};
  const auto r = solve_grain_continuum(nH, T, T_rad, column, metallicity, mH,
                                       T_seed, densities, thin, escape);
  memo.insert(key, {r.T_gr, r.k_gr, r.k_gas, r.gas, r.gr, r.tau, r.escape,
                    r.photons.tau, r.photons.gas, r.photons.dust, r.dust_absorbed,
                    static_cast<double>(r.at_upper_bound)});
  return r;
}

}  // namespace arche
