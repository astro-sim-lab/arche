// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// reaction_metal_grain_surface.h
//
// Grain surface reaction rate coefficients for the metal_grain network.
//
// Computes the grain-surface reaction rate coefficients via grain_coef.
//
// Output: grain_coef_rates() fills kgr[0..150]  (151 entries, 0-based).
// These map to tbl.react[820..970] in the main reaction table
// (1-based kgr(1..151) → global reaction ids 991..1141).
//
// NOTE: kgr[129]  (1-based index 130) is absent — never assigned, stays 0.
//
// References:
//   Hocuk et al. 2016, MNRAS 456, 2586       (adsorption / desorption)
//   Esplugues et al. 2016, A&A 591, A52      (surface reactions)
//   Esplugues et al. 2019, MNRAS 486, 1853   (surface reactions)
//   Cazaux & Tielens 2010, ApJ 715, 698      (chemisorption H/D)
//   Hasegawa & Herbst 1993, MNRAS 261, 83    (CR desorption)
//
// All units CGS.
// ---------------------------------------------------------------------------
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "core/species_index.h"  // metal_grain::Species, SpId, make_mass_array
#include "cooling/grain.h"       // vol_gr()

namespace arche {

// Adsorption sites per volume [cm^-3]: 4 alpha_MRN nH / d_pp^2, the grain surface
// (four times the geometric cross-section alpha_MRN [cm^2 per H nucleus]) over the
// area of one site, d_pp^2 with d_pp = 3e-8 cm. Nakauchi et al. (2021), p. 3414
// below Eq. (B5), with the cross-section of Eq. (B1), p. 3412. The sites follow
// the metallicity and the evaporation factor V / V_0 through the same
// cross-section as adsorption (grains evaporate keeping the MRN distribution,
// ibid. p. 3410). At alpha_MRN = 1e-21 cm^2 (Z = 1, V = V_0) this is
// 4e-5 nH / 9 (Esplugues et al. 2016, p. A52-3, Eq. 4; Hocuk et al. 2016,
// p. 2602, Eq. A3); scaling that expression keeps its rounding there.
// No cross-section gives no sites.
inline double surface_site_density(double nH, double alpha_MRN) {
  if (!(nH > 0.0) || !arche::is_finite(nH))
    throw std::invalid_argument("Hydrogen number density must be finite and positive");
  if (alpha_MRN < 0.0 || !arche::is_finite(alpha_MRN))
    throw std::invalid_argument("Grain cross-section must be finite and nonnegative");
  const double sites = 4.0e-5 * nH / 9.0 * (alpha_MRN / 1.0e-21);
  if (!arche::is_finite(sites))
    throw std::invalid_argument("Grain-surface site density must be finite");
  return sites;
}

// Grain cross-section per H nucleus [cm^2] at mass density rho and grain temperature
// T_gr_K: 1e-21 Z cm^2 with the MRN distribution's volume left after evaporation.
inline double grain_cross_section(double Z_metal, double rho, double T_gr_K) {
  return 1.0e-21 * Z_metal *
         (detail::vol_gr(rho, T_gr_K) / detail::vol_gr(rho, 2.725));
}

// ---------------------------------------------------------------------------
// grain_coef_rates
//
//   Computes 151 grain surface reaction rate coefficients.
//
//   1-based reaction index → 0-based array index:  kgr(n) → kgr[n-1]
//   Note: index 130 (0-based [129]) is absent/zero.
//
//   Group summary (1-based):
//     [  1.. 21]  adsorption  X(g) → X(p)  or  X(g) → X(c)
//     [ 22.. 42]  thermal desorption  X(p/c) → X(g)
//     [ 43.. 58]  surface reactions, single product stays on grain
//     [ 59.. 74]  surface reactions, single product desorbs
//     [ 75..116]  surface reactions, two products
//     [117..129]  chemisorption reactions (H/D Cazaux&Tielens)
//     [130]       absent (zero)
//     [131..151]  CR + CRUV desorption  (Hasegawa&Herbst 1993)
//
//   Parameters:
//     nH    : hydrogen number density [cm^{-3}]
//     T_K    : gas temperature [K]
//     T_gr_K : grain temperature [K]
//     Z_metal: metallicity relative to solar
//     JH2   : y[H2_p]  = H2 physisorbed abundance (per H)
//     JH2O  : y[H2O_p] = H2O physisorbed abundance (per H)
//     Jtot  : y[H_c] + y[D_c]  = total chemisorbed H+D abundance (per H)
//     zeta   : cosmic-ray ionization rate [s^{-1}]
//     mH    : m_H / m_p (ChemParams::mass_factor_per_h_nucleus); rho = nH mH m_p
//     kgr   : output array, length 151
// ---------------------------------------------------------------------------
template <class Want>
inline void grain_coef_rates(double nH, double T_K, double T_gr_K,
                             double Z_metal, double JH2, double JH2O,
                             double Jtot, double zeta, double T_cr_eff,
                             double mH, std::array<double, 151>& kgr,
                             Want want) {
  // Entries are evaluated only where `want` asks for them (the sink's kept slots),
  // together with the entries they are copied from.
  auto need = [&](int i) -> bool {
    return want(i) || (i == 117 && want(120)) || (i == 118 && want(122)) ||
           (i == 0 && (want(124) || want(125))) || (i == 3 && want(126));
  };

  // ── Physical constants ────────────────────────────────────────────────
  constexpr double k_B = phys::k_B;
  constexpr double pi = phys::pi;
  constexpr double m_p = phys::m_p;
  constexpr double m_u = phys::m_u;
  constexpr double h_b = phys::hbar;  // ℏ [erg·s]

  // ── Species masses [g] (21 surface species, 0-based), derived from the
  // canonical catalog.  Local order matches metal_grain Sp 68..88:
  //   0:H_p 1:H_c 2:H2_p 3:D_p 4:D_c 5:HD_p 6:O_p 7:O2_p 8:OH_p 9:CO_p
  //   10:CO2_p 11:H2O_p 12:HO2_p 13:H2O2_p 14:HCO_p 15:H2CO_p
  //   16:C_p 17:CH_p 18:CH2_p 19:CH3_p 20:CH4_p
  static constexpr auto mass = make_mass_array<SpeciesSet<
      SpId::H_p, SpId::H_c, SpId::H2_p, SpId::D_p, SpId::D_c, SpId::HD_p,
      SpId::O_p, SpId::O2_p, SpId::OH_p, SpId::CO_p, SpId::CO2_p, SpId::H2O_p,
      SpId::HO2_p, SpId::H2O2_p, SpId::HCO_p, SpId::H2CO_p, SpId::C_p,
      SpId::CH_p, SpId::CH2_p, SpId::CH3_p, SpId::CH4_p>>();

  // ── Derived quantities ────────────────────────────────────────────────
  double rho = nH * mH * m_p;
  double stick = 1.0 / (1.0 + 4.0e-2 * std::sqrt(T_K + T_gr_K) + 2.0e-3 * T_K +
                        8.0e-6 * T_K * T_K);
  double nu_0 = 1.0e12;
  // Grain cross section per H nucleus [cm^2]: 1e-21 Z cm^2 per H nucleus.  It is
  // per H nucleus, as Z_metal fixes the dust per H nucleus, so it does not depend
  // on mH (mH enters through rho only).
  if (Z_metal < 0.0 || !arche::is_finite(Z_metal))
    throw std::invalid_argument("Metallicity must be finite and nonnegative");
  double alpha_MRN = grain_cross_section(Z_metal, rho, T_gr_K);
  // Mean thermal speed of a particle of mass 1 u; species i moves at
  // vel_u / sqrt(mass[i]).
  double vel_u = std::sqrt(8.0 * k_B * T_K / (pi * m_u));
  const double nd_nsite = surface_site_density(nH, alpha_MRN);
  kgr.fill(0.0);
  if (nd_nsite == 0.0) return;

  double f_ice = std::min(1.0, JH2O * nH / nd_nsite);
  double f_bare = std::max(0.0, 1.0 - f_ice);
  double f_h2i = std::min(1.0, JH2 * nH / nd_nsite);
  double f_h2b = std::max(0.0, 1.0 - f_h2i);
  double f_chem = Jtot * nH / nd_nsite;
  // Fraction of empty chemisorption sites (the 1 - f_chem of Eqs. B4 and B6), at
  // least 0. A site holds one H or D atom, but the sites follow V / V_0 while the
  // chemisorbed atoms do not, so f_chem exceeds 1 when the grains shrink faster
  // than H(c) and D(c) leave, at trial states of the solver, or in a state given
  // by the caller. No atom is then chemisorbed; the excess is removed by
  // desorption (kgr[22], kgr[25]) and the reactions with H(c) and D(c)
  // (kgr[117], kgr[118], kgr[120]..kgr[123]).
  const double f_empty_chem = std::max(0.0, 1.0 - f_chem);

  // Helper: tunneling + activation barrier P_max for given Ea [K] and masses
  auto P_tunnel = [&](double m_red_amu, double Ea_K) -> double {
    double m_red = m_u * m_red_amu;
    return std::max(
        std::exp(-(2.0e-8 / h_b) * std::sqrt(2.0 * m_red * k_B * Ea_K)),
        std::exp(-Ea_K / T_gr_K));
  };

  // Probability that an atom of mass m_amu arriving from the gas crosses the
  // chemisorption barrier E_act = 1000 K (Nakauchi et al. 2021, Eq. B3; Hocuk et al.
  // 2016, Table C4): tunnelling through a rectangular barrier of width 1 A,
  // exp(-2 (1 A) sqrt(2 m k_B E_act) / hbar) (Hocuk et al. 2016, Eq. A7), plus
  // passing over it. The atom comes with the kinetic energy of the gas: the fraction
  // of a Maxwellian flux onto the surface whose energy normal to it exceeds E_act is
  // exp(-E_act / T_gas) (Esplugues et al. 2016, Eq. A.3). An atom that has come to
  // the grain temperature is physisorbed, and reaches a chemisorption site through
  // the physisorbed -> chemisorbed rates (kgr[116], kgr[119]) at T_gr.
  auto P_chem_from_gas = [&](double m_amu) -> double {
    const double m_red = m_u * m_amu;
    return std::exp(-(2.0e-8 / h_b) * std::sqrt(2.0 * m_red * k_B * 1.0e3)) +
           std::exp(-1.0e3 / T_K);
  };

  // ==========================================================================
  // (1) Adsorption  kgr(1..21)  →  C++ [0..20]
  //     X(g) → X(p):  k = α_MRN · stick · vel_u / √mass
  //     kgr(2): H(g) → H(c)  includes chemisorption probability
  //     kgr(5): D(g) → D(c)  same
  // ==========================================================================

  // kgr[0]: H(g) → H(p)
  if (need(0)) kgr[0] = alpha_MRN * stick * vel_u / std::sqrt(mass[0]);

  // kgr[1]: H(g) → H(c)  (Nakauchi et al. 2021, Eqs. B3-B4)
  if (need(1))
    kgr[1] = alpha_MRN * stick * (vel_u / std::sqrt(mass[0])) *
             P_chem_from_gas(mass[0]) * f_empty_chem;

  // kgr[2]: H2(g) → H2(p)
  if (need(2)) kgr[2] = alpha_MRN * stick * vel_u / std::sqrt(mass[2]);

  // D and HD are not depleted onto grain surfaces: their gas-phase abundance
  // (y ~ 1e-5) far exceeds the number of available surface binding sites per H
  // nucleus (4.4e-6 Z V / V_0), so bulk physisorption of deuterated species is
  // suppressed by site saturation.  The adsorption coefficients below carry no monolayer
  // limit, which would otherwise freeze several monolayers' worth of HD onto
  // cold (T_gr ~ T_CMB) grains and spuriously deplete gas-phase HD.  D/HD are
  // therefore kept in the gas, where HD remains an important coolant.
  // kgr[3]: D(g) → D(p)   (physisorption, disabled)
  if (need(3)) kgr[3] = 0.0;
  // kgr[4]: D(g) → D(c)   (chemisorption, disabled)
  if (need(4)) kgr[4] = 0.0;
  // kgr[5]: HD(g) → HD(p) (physisorption, disabled)
  if (need(5)) kgr[5] = 0.0;

  // 7..16: O, O2, OH, CO, CO2, H2O, HO2, H2O2, HCO, H2CO
  for (int i = 6; i <= 15; ++i)
    if (need(i)) kgr[i] = alpha_MRN * stick * vel_u / std::sqrt(mass[i]);

  // 17..21: C, CH, CH2, CH3, CH4
  for (int i = 16; i <= 20; ++i)
    if (need(i)) kgr[i] = alpha_MRN * stick * vel_u / std::sqrt(mass[i]);

  // ==========================================================================
  // (2) Thermal desorption  kgr(22..42)  →  C++ [21..41]
  // ==========================================================================

  // kgr[21]: H(p) → H(g)
  if (need(21))
    kgr[21] = nu_0 * (f_bare * std::exp(-500.0 / T_gr_K) +
                      f_ice * std::exp(-650.0 / T_gr_K));
  // kgr[22]: H(c) → H(g)
  if (need(22)) kgr[22] = nu_0 * std::exp(-1.0e4 / T_gr_K);
  // kgr[23]: H2(p) → H2(g)
  if (need(23))
    kgr[23] = nu_0 * (f_h2b * (f_bare * std::exp(-300.0 / T_gr_K) +
                               f_ice * std::exp(-500.0 / T_gr_K)) +
                      f_h2i * std::exp(-100.0 / T_gr_K));
  // kgr[24]: D(p) → D(g)   [H + 58K: Thi et al.]
  if (need(24))
    kgr[24] = nu_0 * (f_bare * std::exp(-558.0 / T_gr_K) +
                      f_ice * std::exp(-708.0 / T_gr_K));
  // kgr[25]: D(c) → D(g)
  if (need(25)) kgr[25] = nu_0 * std::exp(-1.0e4 / T_gr_K);
  // kgr[26]: HD(p) → HD(g)
  if (need(26))
    kgr[26] = nu_0 * (f_h2b * (f_bare * std::exp(-358.0 / T_gr_K) +
                               f_ice * std::exp(-558.0 / T_gr_K)) +
                      f_h2i * std::exp(-158.0 / T_gr_K));
  // kgr[27]: O(p) → O(g)
  if (need(27))
    kgr[27] = nu_0 * (f_bare * std::exp(-1500.0 / T_gr_K) +
                      f_ice * std::exp(-1420.0 / T_gr_K));
  // kgr[28]: O2(p) → O2(g)
  if (need(28))
    kgr[28] = nu_0 * (f_bare * std::exp(-1250.0 / T_gr_K) +
                      f_ice * std::exp(-1160.0 / T_gr_K));
  // kgr[29]: OH(p) → OH(g)
  if (need(29)) kgr[29] = nu_0 * std::exp(-4600.0 / T_gr_K);
  // kgr[30]: CO(p) → CO(g)
  if (need(30))
    kgr[30] = nu_0 * (f_bare * std::exp(-1200.0 / T_gr_K) +
                      f_ice * std::exp(-1300.0 / T_gr_K));
  // kgr[31]: CO2(p) → CO2(g)
  if (need(31))
    kgr[31] = nu_0 * (f_bare * std::exp(-3000.0 / T_gr_K) +
                      f_ice * std::exp(-2670.0 / T_gr_K));
  // kgr[32]: H2O(p) → H2O(g)
  if (need(32))
    kgr[32] = nu_0 * (f_bare * std::exp(-4800.0 / T_gr_K) +
                      f_ice * std::exp(-5700.0 / T_gr_K));
  // kgr[33]: HO2(p) → O(g) + OH(g)
  if (need(33)) kgr[33] = nu_0 * std::exp(-4000.0 / T_gr_K);
  // kgr[34]: H2O2(p) → H2O2(g)
  if (need(34)) kgr[34] = nu_0 * std::exp(-6000.0 / T_gr_K);
  // kgr[35]: HCO(p) → HCO(g)
  if (need(35)) kgr[35] = nu_0 * std::exp(-1600.0 / T_gr_K);
  // kgr[36]: H2CO(p) → H2CO(g)
  if (need(36))
    kgr[36] = nu_0 * (f_bare * std::exp(-3700.0 / T_gr_K) +
                      f_ice * std::exp(-3250.0 / T_gr_K));
  // kgr[37]: C(p) → C(g)
  if (need(37)) kgr[37] = nu_0 * std::exp(-800.0 / T_gr_K);
  // kgr[38]: CH(p) → CH(g)
  if (need(38)) kgr[38] = nu_0 * std::exp(-870.0 / T_gr_K);
  // kgr[39]: CH2(p) → CH2(g)
  if (need(39)) kgr[39] = nu_0 * std::exp(-945.0 / T_gr_K);
  // kgr[40]: CH3(p) → CH3(g)
  if (need(40)) kgr[40] = nu_0 * std::exp(-1017.0 / T_gr_K);
  // kgr[41]: CH4(p) → CH4(g)
  if (need(41)) kgr[41] = nu_0 * std::exp(-1090.0 / T_gr_K);

  // ==========================================================================
  // (3) Surface reactions, single product stays on grain  kgr(43..58) →
  // [42..57]
  //   P_bare = f_bare*(exp(-2E1/(3T)) + exp(-2E2/(3T)))
  //   P_ice  = f_ice *(exp(-2E1'/(3T))+ exp(-2E2'/(3T)))
  //   k = (nu_0/N_site)*(P_bare*(1-alpha_b)+P_ice*(1-alpha_i)) [/2 homonuclear]
  // ==========================================================================

  // exp(-2 E / (3 T_gr)) of a barrier E [K]: the reactions share a few barriers, so
  // each is taken once per call (the same expression, hence the same value).
  std::array<double, 32> bx_E, bx_v;
  int bx_n = 0;
  auto bexp = [&](double E) {
    for (int i = 0; i < bx_n; ++i)
      if (bx_E[i] == E) return bx_v[i];
    const double v = std::exp(-2.0 * E / (3.0 * T_gr_K));
    if (bx_n < 32) {
      bx_E[bx_n] = E;
      bx_v[bx_n] = v;
      ++bx_n;
    }
    return v;
  };
  auto Pbr = [&](double E1b, double E2b) -> double {
    return f_bare * (bexp(E1b) + bexp(E2b));
  };
  auto Pic = [&](double E1i, double E2i) -> double {
    return f_ice * (bexp(E1i) + bexp(E2i));
  };

  // kgr[42]: H(p)+H(p) → H2(p)
  if (need(42))
    kgr[42] = (nu_0 / nd_nsite) *
              (Pbr(500., 500.) * (1. - 9.630e-1) +
               Pic(650., 650.) * (1. - 9.640e-2)) /
              2.0;
  // kgr[43]: H(p)+D(p) → HD(p)
  if (need(43))
    kgr[43] = (nu_0 / nd_nsite) * (Pbr(500., 500.) * (1. - 9.630e-1) +
                                   Pic(650., 650.) * (1. - 9.640e-2));
  // kgr[44]: H(p)+O(p) → OH(p)
  if (need(44))
    kgr[44] = (nu_0 / nd_nsite) * (Pbr(500., 1500.) * (1. - 3.875e-1) +
                                   Pic(650., 1420.) * (1. - 3.880e-2));
  // kgr[45]: H(p)+OH(p) → H2O(p)
  if (need(45))
    kgr[45] = (nu_0 / nd_nsite) * (Pbr(500., 4600.) * (1. - 2.677e-1) +
                                   Pic(650., 4600.) * (1. - 2.680e-2));
  // kgr[46]: H(p)+O2(p) → HO2(p)
  if (need(46))
    kgr[46] = (nu_0 / nd_nsite) * (Pbr(500., 1250.) * (1. - 1.380e-2) +
                                   Pic(650., 1160.) * (1. - 1.400e-3));
  // kgr[47]: H(p)+CO(p) → HCO(p)   (with tunneling, Ea=2000K)
  if (need(47)) {
    double Pb = Pbr(500., 1200.);
    double Pi = Pic(650., 1300.);
    double mu = mass[0] * mass[9] / (mass[0] + mass[9]);
    double Pm = P_tunnel(mu, 2000.0);
    double Pr = Pm / (Pm + Pb + Pi);
    kgr[47] =
        (nu_0 / nd_nsite) * Pr * (Pb * (1. - 6.700e-3) + Pi * (1. - 7.000e-4));
  }
  // kgr[48]: H(p)+HO2(p) → H2O2(p)
  if (need(48))
    kgr[48] = (nu_0 / nd_nsite) * (Pbr(500., 4000.) * (1. - 4.600e-3) +
                                   Pic(650., 4000.) * (1. - 5.000e-4));
  // kgr[49]: H(p)+HCO(p) → H2CO(p)
  if (need(49))
    kgr[49] = (nu_0 / nd_nsite) * (Pbr(500., 1600.) * (1. - 6.610e-2) +
                                   Pic(650., 1600.) * (1. - 6.700e-3));
  // kgr[50]: H(p)+C(p) → CH(p)
  if (need(50))
    kgr[50] = (nu_0 / nd_nsite) * (Pbr(500., 800.) * (1. - 8.212e-1) +
                                   Pic(650., 800.) * (1. - 8.220e-2));
  // kgr[51]: H(p)+CH(p) → CH2(p)
  if (need(51))
    kgr[51] = (nu_0 / nd_nsite) * (Pbr(500., 870.) * (1. - 7.668e-1) +
                                   Pic(650., 870.) * (1. - 7.670e-2));
  // kgr[52]: H(p)+CH2(p) → CH3(p)
  if (need(52))
    kgr[52] = (nu_0 / nd_nsite) * (Pbr(500., 945.) * (1. - 6.937e-1) +
                                   Pic(650., 945.) * (1. - 6.940e-2));
  // kgr[53]: H(p)+CH3(p) → CH4(p)
  if (need(53))
    kgr[53] = (nu_0 / nd_nsite) * (Pbr(500., 1017.) * (1. - 5.886e-1) +
                                   Pic(650., 1017.) * (1. - 5.890e-2));
  // kgr[54]: O(p)+O(p) → O2(p)
  if (need(54))
    kgr[54] = (nu_0 / nd_nsite) *
              (Pbr(1500., 1500.) * (1. - 6.884e-1) +
               Pic(1420., 1420.) * (1. - 6.890e-2)) /
              2.0;
  // kgr[55]: O(p)+C(p) → CO(p)
  if (need(55))
    kgr[55] = (nu_0 / nd_nsite) * (Pbr(1500., 800.) * (1. - 8.659e-1) +
                                   Pic(1420., 800.) * (1. - 8.660e-2));
  // kgr[56]: O(p)+CO(p) → CO2(p)  (with tunneling, Ea=650K)
  if (need(56)) {
    double Pb = Pbr(1500., 1200.);
    double Pi = Pic(1420., 1300.);
    double mu = mass[6] * mass[9] / (mass[6] + mass[9]);
    // The larger of tunnelling and thermal crossing, exp(-650 K / T_gr) (Nakauchi et
    // al. 2021, Eqs. B14-B16; Esplugues et al. 2019, Table A4).
    double Pm = P_tunnel(mu, 650.0);
    double Pr = Pm / (Pm + Pb + Pi);
    kgr[56] =
        (nu_0 / nd_nsite) * Pr * (Pb * (1. - 1.403e-1) + Pi * (1. - 1.400e-2));
  }
  // kgr[57]: OH(p)+OH(p) → H2O2(p)
  if (need(57))
    kgr[57] = (nu_0 / nd_nsite) *
              (Pbr(4600., 4600.) * (1. - 2.000e-4) +
               Pic(4600., 4600.) * (1. - 1.000e-4)) /
              2.0;

  // ==========================================================================
  // (4) Surface reactions, single product desorbs  kgr(59..74) → [58..73]
  //   k = (nu_0/N_site)*(P_bare*alpha_b + P_ice*alpha_i) [/2 homonuclear]
  // ==========================================================================

  // kgr[58]: H(p)+H(p) → H2(g)
  if (need(58))
    kgr[58] = (nu_0 / nd_nsite) *
              (Pbr(500., 500.) * 9.630e-1 + Pic(650., 650.) * 9.640e-2) / 2.0;
  // kgr[59]: H(p)+D(p) → HD(g)
  if (need(59))
    kgr[59] = (nu_0 / nd_nsite) *
              (Pbr(500., 500.) * 9.630e-1 + Pic(650., 650.) * 9.640e-2);
  // kgr[60]: H(p)+O(p) → OH(g)
  if (need(60))
    kgr[60] = (nu_0 / nd_nsite) *
              (Pbr(500., 1500.) * 3.875e-1 + Pic(650., 1420.) * 3.880e-2);
  // kgr[61]: H(p)+OH(p) → H2O(g)
  if (need(61))
    kgr[61] = (nu_0 / nd_nsite) *
              (Pbr(500., 4600.) * 2.677e-1 + Pic(650., 4600.) * 2.680e-2);
  // kgr[62]: H(p)+O2(p) → HO2(g)
  if (need(62))
    kgr[62] = (nu_0 / nd_nsite) *
              (Pbr(500., 1250.) * 1.380e-2 + Pic(650., 1160.) * 1.400e-3);
  // kgr[63]: H(p)+CO(p) → HCO(g)  (with tunneling, Ea=2000K)
  if (need(63)) {
    double Pb = Pbr(500., 1200.);
    double Pi = Pic(650., 1300.);
    double mu = mass[0] * mass[9] / (mass[0] + mass[9]);
    double Pm = P_tunnel(mu, 2000.0);
    double Pr = Pm / (Pm + Pb + Pi);
    kgr[63] = (nu_0 / nd_nsite) * Pr * (Pb * 6.700e-3 + Pi * 7.000e-4);
  }
  // kgr[64]: H(p)+HO2(p) → H2O2(g)
  if (need(64))
    kgr[64] = (nu_0 / nd_nsite) *
              (Pbr(500., 4000.) * 4.600e-3 + Pic(650., 4000.) * 5.000e-4);
  // kgr[65]: H(p)+HCO(p) → H2CO(g)
  if (need(65))
    kgr[65] = (nu_0 / nd_nsite) *
              (Pbr(500., 1600.) * 6.610e-2 + Pic(650., 1600.) * 6.700e-3);
  // kgr[66]: H(p)+C(p) → CH(g)
  if (need(66))
    kgr[66] = (nu_0 / nd_nsite) *
              (Pbr(500., 800.) * 8.212e-1 + Pic(650., 800.) * 8.220e-2);
  // kgr[67]: H(p)+CH(p) → CH2(g)
  if (need(67))
    kgr[67] = (nu_0 / nd_nsite) *
              (Pbr(500., 870.) * 7.668e-1 + Pic(650., 870.) * 7.670e-2);
  // kgr[68]: H(p)+CH2(p) → CH3(g)
  if (need(68))
    kgr[68] = (nu_0 / nd_nsite) *
              (Pbr(500., 945.) * 6.937e-1 + Pic(650., 945.) * 6.940e-2);
  // kgr[69]: H(p)+CH3(p) → CH4(g)
  if (need(69))
    kgr[69] = (nu_0 / nd_nsite) *
              (Pbr(500., 1017.) * 5.886e-1 + Pic(650., 1017.) * 5.890e-2);
  // kgr[70]: O(p)+O(p) → O2(g)
  if (need(70))
    kgr[70] = (nu_0 / nd_nsite) *
              (Pbr(1500., 1500.) * 6.884e-1 + Pic(1420., 1420.) * 6.890e-2) /
              2.0;
  // kgr[71]: O(p)+C(p) → CO(g)
  if (need(71))
    kgr[71] = (nu_0 / nd_nsite) *
              (Pbr(1500., 800.) * 8.659e-1 + Pic(1420., 800.) * 8.660e-2);
  // kgr[72]: O(p)+CO(p) → CO2(g)  (with tunneling, Ea=650K)
  // Same crossing probability as kgr[56].
  if (need(72)) {
    double Pb = Pbr(1500., 1200.);
    double Pi = Pic(1420., 1300.);
    double mu = mass[6] * mass[9] / (mass[6] + mass[9]);
    double Pm = P_tunnel(mu, 650.0);
    double Pr = Pm / (Pm + Pb + Pi);
    kgr[72] = (nu_0 / nd_nsite) * Pr * (Pb * 1.403e-1 + Pi * 1.400e-2);
  }
  // kgr[73]: OH(p)+OH(p) → H2O2(g)
  if (need(73))
    kgr[73] = (nu_0 / nd_nsite) *
              (Pbr(4600., 4600.) * 2.000e-4 + Pic(4600., 4600.) * 1.000e-4) /
              2.0;

  // ==========================================================================
  // (5) Surface reactions, two products  kgr(75..116) → [74..115]
  // ==========================================================================

  // Helper: tunneling P_react given (mu_amu, Ea_K, Pb, Pi)
  auto Pr_tun = [&](double mu_amu, double Ea_K, double Pb,
                    double Pi) -> double {
    double Pm = P_tunnel(mu_amu, Ea_K);
    return Pm / (Pm + Pb + Pi);
  };

  // kgr[74]: H(p)+H2O(p) → H2(p)+OH(p)   Ea=9600K
  if (need(74)) {
    double Pb = Pbr(500., 4800.);
    double Pi = Pic(650., 5700.);
    double mu = mass[0] * mass[11] / (mass[0] + mass[11]);
    double Pr = Pr_tun(mu, 9600.0, Pb, Pi);
    kgr[74] = (nu_0 / nd_nsite) * Pr * (Pb + Pi);
  }
  // kgr[75]: H(p)+HO2(p) → OH(p)+OH(p)
  if (need(75))
    kgr[75] = (nu_0 / nd_nsite) * (Pbr(500., 4000.) * (1. - 3.400e-3) +
                                   Pic(650., 4000.) * (1. - 4.000e-4));
  // kgr[76]: H(p)+HO2(p) → OH(g)+OH(g)
  if (need(76))
    kgr[76] = (nu_0 / nd_nsite) *
              (Pbr(500., 4000.) * 3.400e-3 + Pic(650., 4000.) * 4.000e-4);
  // kgr[77]: H(p)+H2O2(p) → OH(p)+H2O(p)  Ea=1000K
  if (need(77)) {
    double Pb = Pbr(500., 6000.);
    double Pi = Pic(650., 6000.);
    double mu = mass[0] * mass[13] / (mass[0] + mass[13]);
    double Pr = Pr_tun(mu, 1000.0, Pb, Pi);
    kgr[77] = (nu_0 / nd_nsite) * Pr * (Pb * 9.716e-1 + Pi * 9.971e-1);
  }
  // kgr[78]: H(p)+H2O2(p) → OH(g)+H2O(p)  Ea=1000K
  if (need(78)) {
    double Pb = Pbr(500., 6000.);
    double Pi = Pic(650., 6000.);
    double mu = mass[0] * mass[13] / (mass[0] + mass[13]);
    double Pr = Pr_tun(mu, 1000.0, Pb, Pi);
    kgr[78] = (nu_0 / nd_nsite) * Pr * (Pb * 7.200e-3 + Pi * 8.000e-4);
  }
  // kgr[79]: H(p)+H2O2(p) → OH(g)+H2O(g)  Ea=1000K
  if (need(79)) {
    double Pb = Pbr(500., 6000.);
    double Pi = Pic(650., 6000.);
    double mu = mass[0] * mass[13] / (mass[0] + mass[13]);
    double Pr = Pr_tun(mu, 1000.0, Pb, Pi);
    kgr[79] = (nu_0 / nd_nsite) * Pr * (Pb * 2.120e-2 + Pi * 2.100e-3);
  }
  // kgr[80]: H(p)+HCO(p) → H2(p)+CO(p)
  if (need(80))
    kgr[80] = (nu_0 / nd_nsite) *
              (Pbr(500., 1600.) * 8.260e-2 + Pic(650., 1600.) * 9.082e-1);
  // kgr[81]: H(p)+HCO(p) → H2(g)+CO(p)
  if (need(81))
    kgr[81] = (nu_0 / nd_nsite) *
              (Pbr(500., 1600.) * 4.827e-1 + Pic(650., 1600.) * 4.820e-2);
  // kgr[82]: H(p)+HCO(p) → H2(g)+CO(g)
  if (need(82))
    kgr[82] = (nu_0 / nd_nsite) *
              (Pbr(500., 1600.) * 4.347e-1 + Pic(650., 1600.) * 4.360e-2);
  // kgr[83]: H(p)+H2CO(p) → H2(p)+HCO(p)  Ea=2200K
  if (need(83)) {
    double Pb = Pbr(500., 3700.);
    double Pi = Pic(650., 3250.);
    double mu = mass[0] * mass[15] / (mass[0] + mass[15]);
    double Pr = Pr_tun(mu, 2200.0, Pb, Pi);
    kgr[83] = (nu_0 / nd_nsite) * Pr * (Pb * 4.948e-1 + Pi * 9.494e-1);
  }
  // kgr[84]: H(p)+H2CO(p) → H2(g)+HCO(p)  Ea=2200K
  if (need(84)) {
    double Pb = Pbr(500., 3700.);
    double Pi = Pic(650., 3250.);
    double mu = mass[0] * mass[15] / (mass[0] + mass[15]);
    double Pr = Pr_tun(mu, 2200.0, Pb, Pi);
    kgr[84] = (nu_0 / nd_nsite) * Pr * (Pb * 5.050e-1 + Pi * 5.050e-2);
  }
  // kgr[85]: H(p)+H2CO(p) → H2(g)+HCO(g)  Ea=2200K
  if (need(85)) {
    double Pb = Pbr(500., 3700.);
    double Pi = Pic(650., 3250.);
    double mu = mass[0] * mass[15] / (mass[0] + mass[15]);
    double Pr = Pr_tun(mu, 2200.0, Pb, Pi);
    kgr[85] = (nu_0 / nd_nsite) * Pr * (Pb * 2.000e-4 + Pi * 1.000e-4);
  }
  // kgr[86]: H(p)+CO2(p) → OH(p)+CO(p)  Ea=10000K
  if (need(86)) {
    double Pb = Pbr(500., 3000.);
    double Pi = Pic(650., 2670.);
    double mu = mass[0] * mass[10] / (mass[0] + mass[10]);
    double Pr = Pr_tun(mu, 10000.0, Pb, Pi);
    kgr[86] = (nu_0 / nd_nsite) * Pr * (Pb + Pi);
  }
  // kgr[87]: H(p)+CH(p) → H2(p)+C(p)
  if (need(87))
    kgr[87] = (nu_0 / nd_nsite) *
              (Pbr(500., 870.) * 2.226e-1 + Pic(650., 870.) * 9.222e-1);
  // kgr[88]: H(p)+CH(p) → H2(g)+C(p)
  if (need(88))
    kgr[88] = (nu_0 / nd_nsite) *
              (Pbr(500., 870.) * 3.859e-1 + Pic(650., 870.) * 3.865e-2);
  // kgr[89]: H(p)+CH(p) → H2(g)+C(g)
  if (need(89))
    kgr[89] = (nu_0 / nd_nsite) *
              (Pbr(500., 870.) * 3.915e-1 + Pic(650., 870.) * 3.915e-2);
  // kgr[90]: H(p)+CH2(p) → H2(p)+CH(p)
  if (need(90))
    kgr[90] = (nu_0 / nd_nsite) *
              (Pbr(500., 945.) * 9.554e-1 + Pic(650., 945.) * 9.955e-1);
  // kgr[91]: H(p)+CH2(p) → H2(g)+CH(p)
  if (need(91))
    kgr[91] = (nu_0 / nd_nsite) *
              (Pbr(500., 945.) * 4.452e-2 + Pic(650., 945.) * 4.452e-3);
  // kgr[92]: H(p)+CH2(p) → H2(g)+CH(g)
  if (need(92))
    kgr[92] = (nu_0 / nd_nsite) *
              (Pbr(500., 945.) * 8.000e-5 + Pic(650., 945.) * 4.800e-5);
  // kgr[93]: H(p)+CH3(p) → H2(p)+CH2(p)
  if (need(93))
    kgr[93] = (nu_0 / nd_nsite) * (Pbr(500., 1017.) + Pic(650., 1017.));
  // kgr[94]: H(p)+CH4(p) → H2(p)+CH3(p)
  if (need(94))
    kgr[94] = (nu_0 / nd_nsite) * (Pbr(500., 1090.) + Pic(650., 1090.));
  // kgr[95]: O(p)+OH(p) → H(p)+O2(p)
  if (need(95))
    kgr[95] = (nu_0 / nd_nsite) *
              (Pbr(1500., 4600.) * 4.547e-1 + Pic(1420., 4600.) * 9.454e-1);
  // kgr[96]: O(p)+OH(p) → H(g)+O2(p)
  if (need(96))
    kgr[96] = (nu_0 / nd_nsite) *
              (Pbr(1500., 4600.) * 5.264e-1 + Pic(1420., 4600.) * 5.260e-2);
  // kgr[97]: O(p)+OH(p) → H(g)+O2(g)
  if (need(97))
    kgr[97] = (nu_0 / nd_nsite) *
              (Pbr(1500., 4600.) * 1.890e-2 + Pic(1420., 4600.) * 2.000e-3);
  // kgr[98]: O(p)+HO2(p) → O2(p)+OH(p)
  if (need(98))
    kgr[98] = (nu_0 / nd_nsite) *
              (Pbr(1500., 4000.) * 8.265e-1 + Pic(1420., 4000.) * 9.826e-1);
  // kgr[99]: O(p)+HO2(p) → O2(g)+OH(p)
  if (need(99))
    kgr[99] = (nu_0 / nd_nsite) *
              (Pbr(1500., 4000.) * 1.516e-1 + Pic(1420., 4000.) * 1.510e-2);
  // kgr[100]: O(p)+HO2(p) → O2(g)+OH(g)
  if (need(100))
    kgr[100] = (nu_0 / nd_nsite) *
               (Pbr(1500., 4000.) * 2.190e-2 + Pic(1420., 4000.) * 2.300e-3);
  // kgr[101]: O(p)+HCO(p) → H(p)+CO2(p)
  if (need(101))
    kgr[101] = (nu_0 / nd_nsite) *
               (Pbr(1500., 1600.) * 1.141e-1 + Pic(1420., 1600.) * 9.114e-1);
  // kgr[102]: O(p)+HCO(p) → H(g)+CO2(p)
  if (need(102))
    kgr[102] = (nu_0 / nd_nsite) *
               (Pbr(1500., 1600.) * 8.348e-1 + Pic(1420., 1600.) * 8.340e-2);
  // kgr[103]: O(p)+HCO(p) → H(g)+CO2(g)
  if (need(103))
    kgr[103] = (nu_0 / nd_nsite) *
               (Pbr(1500., 1600.) * 5.110e-2 + Pic(1420., 1600.) * 5.200e-3);
  // kgr[104]: O(p)+H2CO(p) → H2(p)+CO2(p)  Ea=335K
  if (need(104)) {
    double Pb = Pbr(1500., 3700.);
    double Pi = Pic(1420., 3250.);
    double mu = mass[6] * mass[15] / (mass[6] + mass[15]);
    double Pr = Pr_tun(mu, 335.0, Pb, Pi);
    kgr[104] = (nu_0 / nd_nsite) * Pr * (Pb * 7.310e-2 + Pi * 9.073e-1);
  }
  // kgr[105]: O(p)+H2CO(p) → H2(g)+CO2(p)  Ea=335K
  if (need(105)) {
    double Pb = Pbr(1500., 3700.);
    double Pi = Pic(1420., 3250.);
    double mu = mass[6] * mass[15] / (mass[6] + mass[15]);
    double Pr = Pr_tun(mu, 335.0, Pb, Pi);
    kgr[105] = (nu_0 / nd_nsite) * Pr * (Pb * 8.901e-1 + Pi * 8.900e-2);
  }
  // kgr[106]: O(p)+H2CO(p) → H2(g)+CO2(g)  Ea=335K
  if (need(106)) {
    double Pb = Pbr(1500., 3700.);
    double Pi = Pic(1420., 3250.);
    double mu = mass[6] * mass[15] / (mass[6] + mass[15]);
    double Pr = Pr_tun(mu, 335.0, Pb, Pi);
    kgr[106] = (nu_0 / nd_nsite) * Pr * (Pb * 3.680e-2 + Pi * 3.700e-3);
  }
  // kgr[107]: H2(p)+OH(p) → H(p)+H2O(p)  Ea=2100K
  if (need(107)) {
    double Pb = Pbr(300., 4600.);
    double Pi = Pic(500., 4600.);
    double mu = mass[2] * mass[8] / (mass[2] + mass[8]);
    double Pr = Pr_tun(mu, 2100.0, Pb, Pi);
    kgr[107] = (nu_0 / nd_nsite) * Pr * (Pb * 5.948e-1 + Pi * 9.594e-1);
  }
  // kgr[108]: H2(p)+OH(p) → H(g)+H2O(p)  Ea=2100K
  if (need(108)) {
    double Pb = Pbr(300., 4600.);
    double Pi = Pic(500., 4600.);
    double mu = mass[2] * mass[8] / (mass[2] + mass[8]);
    double Pr = Pr_tun(mu, 2100.0, Pb, Pi);
    kgr[108] = (nu_0 / nd_nsite) * Pr * (Pb * 4.052e-1 + Pi * 4.060e-2);
  }
  // kgr[109]: OH(p)+CO(p) → H(p)+CO2(p)  Ea=400K
  if (need(109)) {
    double Pb = Pbr(4600., 1200.);
    double Pi = Pic(4600., 1300.);
    double mu = mass[8] * mass[9] / (mass[8] + mass[9]);
    double Pr = Pr_tun(mu, 400.0, Pb, Pi);
    kgr[109] = (nu_0 / nd_nsite) * Pr * (Pb * 4.205e-1 + Pi * 9.420e-1);
  }
  // kgr[110]: OH(p)+CO(p) → H(g)+CO2(p)  Ea=400K
  if (need(110)) {
    double Pb = Pbr(4600., 1200.);
    double Pi = Pic(4600., 1300.);
    double mu = mass[8] * mass[9] / (mass[8] + mass[9]);
    double Pr = Pr_tun(mu, 400.0, Pb, Pi);
    kgr[110] = (nu_0 / nd_nsite) * Pr * (Pb * 5.794e-1 + Pi * 5.794e-2);
  }
  // kgr[111]: OH(p)+CO(p) → H(g)+CO2(g)  Ea=400K
  if (need(111)) {
    double Pb = Pbr(4600., 1200.);
    double Pi = Pic(4600., 1300.);
    double mu = mass[8] * mass[9] / (mass[8] + mass[9]);
    double Pr = Pr_tun(mu, 400.0, Pb, Pi);
    kgr[111] = (nu_0 / nd_nsite) * Pr * (Pb * 1.000e-4 + Pi * 6.000e-5);
  }
  // kgr[112]: OH(p)+HCO(p) → H2(p)+CO2(p)
  if (need(112))
    kgr[112] = (nu_0 / nd_nsite) *
               (Pbr(4600., 1600.) * 8.063e-2 + Pic(4600., 1600.) * 9.080e-1);
  // kgr[113]: OH(p)+HCO(p) → H2(g)+CO2(p)
  if (need(113))
    kgr[113] = (nu_0 / nd_nsite) *
               (Pbr(4600., 1600.) * 8.936e-1 + Pic(4600., 1600.) * 8.936e-2);
  // kgr[114]: OH(p)+HCO(p) → H2(g)+CO2(g)
  if (need(114))
    kgr[114] = (nu_0 / nd_nsite) *
               (Pbr(4600., 1600.) * 2.577e-2 + Pic(4600., 1600.) * 2.640e-3);
  // kgr[115]: H2(p)+HO2(p) → H(p)+H2O2(p)  Ea=5000K
  if (need(115)) {
    double Pb = Pbr(300., 4000.);
    double Pi = Pic(500., 4000.);
    double mu = mass[2] * mass[12] / (mass[2] + mass[12]);
    double Pr = Pr_tun(mu, 5000.0, Pb, Pi);
    kgr[115] = (nu_0 / nd_nsite) * Pr * (Pb + Pi);
  }

  // ==========================================================================
  // (6) Chemisorption reactions  kgr(117..129) → [116..128]
  // ==========================================================================

  // Cazaux & Tielens 2010 helper for physisorbed → chemisorbed transition
  // Parameters: E_Hc [K], E_Hp [K], E_s [K], mass [amu]
  // Returns: k_transition factor (not yet multiplied by alpha_MRN)
  auto CT_rate = [&](double E_Hc, double E_Hp, double E_s,
                     double m_amu) -> double {
    double m_red = m_u * m_amu;
    double P =
        std::exp(-(6.0e-8 / h_b) * std::sqrt(2.0 * m_red * k_B * (E_Hp - E_s)));
    return nu_0 * (8.0 * std::sqrt(pi * T_gr_K) * P * std::sqrt(E_Hc - E_Hp) /
                       (E_Hc - E_s) +
                   4.0 * std::sqrt((E_Hp - E_s) / (E_Hc - E_s)) *
                       std::exp(-(E_Hp - E_s) / T_gr_K));
  };

  // kgr[116]: H(p) → H(c)
  if (need(116))
    kgr[116] = CT_rate(1.0e4, 500.0, 200.0, mass[0]) * f_empty_chem;

  // kgr[117]: H(g) + H(c) → H2(g)  (Nakauchi et al. 2021, Eq. B18)
  if (need(117))
    kgr[117] = alpha_MRN * stick * (vel_u / std::sqrt(mass[0])) *
               P_chem_from_gas(mass[0]) / nd_nsite;

  // kgr[118]: H(p) + H(c) → H2(g)
  if (need(118)) kgr[118] = CT_rate(1.0e4, 500.0, 200.0, mass[0]) / nd_nsite;

  // kgr[119]: D(p) → D(c)
  if (need(119))
    kgr[119] = CT_rate(1.0e4, 558.0, 200.0, mass[3]) * f_empty_chem;

  // kgr[120]: H(g) + D(c) → HD(g)  [same rate as 118]
  if (need(120)) kgr[120] = kgr[117];

  // kgr[121]: D(g) + H(c) → HD(g)
  if (need(121))
    kgr[121] = alpha_MRN * stick * (vel_u / std::sqrt(mass[3])) *
               P_chem_from_gas(mass[3]) / nd_nsite;

  // kgr[122]: H(p) + D(c) → HD(g)  [same rate as 119]
  if (need(122)) kgr[122] = kgr[118];

  // kgr[123]: D(p) + H(c) → HD(g)
  if (need(123)) kgr[123] = CT_rate(1.0e4, 558.0, 200.0, mass[3]) / nd_nsite;

  // kgr[124]: H(g) + H(p) → H2(g)  = kgr[0] / nd_nsite
  if (need(124)) kgr[124] = kgr[0] / nd_nsite;

  // kgr[125]: H(g) + D(p) → HD(g)  = kgr[0] / nd_nsite
  if (need(125)) kgr[125] = kgr[0] / nd_nsite;

  // kgr[126]: D(g) + H(p) → HD(g)  = kgr[3] / nd_nsite
  if (need(126)) kgr[126] = kgr[3] / nd_nsite;

  // kgr[127]: H(g) + H(g) → H2(g)  (simple formula, Cazaux&Tielens)
  if (need(127)) {
    double m_red = m_u * mass[0];
    double Ptun =
        std::exp(-(6.0e-8 / h_b) * std::sqrt(2.0 * m_red * k_B * 300.0));
    // Reuse CT_rate-like expression for effective chemisorption probability
    double P_eff = 8.0 * std::sqrt(pi * T_gr_K) * Ptun *
                       std::sqrt(1.0e4 - 500.0) / (1.0e4 - 200.0) +
                   4.0 * std::sqrt((500.0 - 200.0) / (1.0e4 - 200.0)) *
                       std::exp(-(500.0 - 200.0) / T_gr_K);
    kgr[127] = alpha_MRN * stick * vel_u / std::sqrt(mass[0]) / 2.0 /
               (1.0 + std::exp(-500.0 / T_gr_K) / P_eff);
  }

  // kgr[128]: H(g) + D(g) → HD(g)
  if (need(128)) {
    double m_red = m_u * mass[3];
    double Ptun =
        std::exp(-(6.0e-8 / h_b) * std::sqrt(2.0 * m_red * k_B * 358.0));
    double P_eff = 8.0 * std::sqrt(pi * T_gr_K) * Ptun *
                       std::sqrt(1.0e4 - 558.0) / (1.0e4 - 200.0) +
                   4.0 * std::sqrt((558.0 - 200.0) / (1.0e4 - 200.0)) *
                       std::exp(-(558.0 - 200.0) / T_gr_K);
    kgr[128] = alpha_MRN * stick * vel_u / std::sqrt(mass[3]) /
               (1.0 + std::exp(-558.0 / T_gr_K) / P_eff);
  }

  // kgr[129] (1-based index 130) intentionally absent — stays 0.

  // ==========================================================================
  // (7) CR + CRUV desorption  kgr(131..151) → [130..150]
  //   Pattern:  k_base = nu_0 * f(T_eff=T_cr_eff)
  //   k_CR = (3.16e-19 * k_base + 2.07e-16) * (zeta / 1.36e-17)
  //   [Hasegawa & Herbst 1993 eq. 9 + CRUV term]
  // ==========================================================================

  auto CR = [&](double k_base) -> double {
    return (3.16e-19 * k_base + 2.07e-16) * (zeta / 1.36e-17);
  };

  // kgr[130]: H(p) → H(g)
  if (need(130))
    kgr[130] = CR(nu_0 * (f_bare * std::exp(-500.0 / T_cr_eff) +
                          f_ice * std::exp(-650.0 / T_cr_eff)));
  // kgr[131]: H(c) → H(g)
  if (need(131)) kgr[131] = CR(nu_0 * std::exp(-1.0e4 / T_cr_eff));
  // kgr[132]: H2(p) → H2(g)
  if (need(132))
    kgr[132] = CR(nu_0 * (f_h2b * (f_bare * std::exp(-300.0 / T_cr_eff) +
                                   f_ice * std::exp(-500.0 / T_cr_eff)) +
                          f_h2i * std::exp(-100.0 / T_cr_eff)));
  // kgr[133]: D(p) → D(g)
  if (need(133))
    kgr[133] = CR(nu_0 * (f_bare * std::exp(-558.0 / T_cr_eff) +
                          f_ice * std::exp(-708.0 / T_cr_eff)));
  // kgr[134]: D(c) → D(g)
  if (need(134)) kgr[134] = CR(nu_0 * std::exp(-1.0e4 / T_cr_eff));
  // kgr[135]: HD(p) → HD(g)
  if (need(135))
    kgr[135] = CR(nu_0 * (f_h2b * (f_bare * std::exp(-358.0 / T_cr_eff) +
                                   f_ice * std::exp(-558.0 / T_cr_eff)) +
                          f_h2i * std::exp(-158.0 / T_cr_eff)));
  // kgr[136]: O(p) → O(g)
  if (need(136))
    kgr[136] = CR(nu_0 * (f_bare * std::exp(-1500.0 / T_cr_eff) +
                          f_ice * std::exp(-1420.0 / T_cr_eff)));
  // kgr[137]: O2(p) → O2(g)
  if (need(137))
    kgr[137] = CR(nu_0 * (f_bare * std::exp(-1250.0 / T_cr_eff) +
                          f_ice * std::exp(-1160.0 / T_cr_eff)));
  // kgr[138]: OH(p) → OH(g)
  if (need(138)) kgr[138] = CR(nu_0 * std::exp(-4600.0 / T_cr_eff));
  // kgr[139]: CO(p) → CO(g)
  if (need(139))
    kgr[139] = CR(nu_0 * (f_bare * std::exp(-1200.0 / T_cr_eff) +
                          f_ice * std::exp(-1300.0 / T_cr_eff)));
  // kgr[140]: CO2(p) → CO2(g)
  if (need(140))
    kgr[140] = CR(nu_0 * (f_bare * std::exp(-3000.0 / T_cr_eff) +
                          f_ice * std::exp(-2670.0 / T_cr_eff)));
  // kgr[141]: H2O(p) → H2O(g)
  if (need(141))
    kgr[141] = CR(nu_0 * (f_bare * std::exp(-4800.0 / T_cr_eff) +
                          f_ice * std::exp(-5700.0 / T_cr_eff)));
  // kgr[142]: HO2(p) → O(g)+OH(g)
  if (need(142)) kgr[142] = CR(nu_0 * std::exp(-4000.0 / T_cr_eff));
  // kgr[143]: H2O2(p) → H2O2(g)
  if (need(143)) kgr[143] = CR(nu_0 * std::exp(-6000.0 / T_cr_eff));
  // kgr[144]: HCO(p) → HCO(g)
  if (need(144)) kgr[144] = CR(nu_0 * std::exp(-1600.0 / T_cr_eff));
  // kgr[145]: H2CO(p) → H2CO(g)
  if (need(145))
    kgr[145] = CR(nu_0 * (f_bare * std::exp(-3700.0 / T_cr_eff) +
                          f_ice * std::exp(-3250.0 / T_cr_eff)));
  // kgr[146]: C(p) → C(g)
  if (need(146)) kgr[146] = CR(nu_0 * std::exp(-800.0 / T_cr_eff));
  // kgr[147]: CH(p) → CH(g)
  if (need(147)) kgr[147] = CR(nu_0 * std::exp(-870.0 / T_cr_eff));
  // kgr[148]: CH2(p) → CH2(g)
  if (need(148)) kgr[148] = CR(nu_0 * std::exp(-945.0 / T_cr_eff));
  // kgr[149]: CH3(p) → CH3(g)
  if (need(149)) kgr[149] = CR(nu_0 * std::exp(-1017.0 / T_cr_eff));
  // kgr[150]: CH4(p) → CH4(g)
  if (need(150)) kgr[150] = CR(nu_0 * std::exp(-1090.0 / T_cr_eff));
}

inline void grain_coef_rates(double nH, double T_K, double T_gr_K,
                             double Z_metal, double JH2, double JH2O,
                             double Jtot, double zeta, double T_cr_eff,
                             double mH, std::array<double, 151>& kgr) {
  grain_coef_rates(nH, T_K, T_gr_K, Z_metal, JH2, JH2O, Jtot, zeta, T_cr_eff,
                   mH, kgr, [](int) { return true; });
}

}  // namespace arche
