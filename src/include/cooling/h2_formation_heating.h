// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// h2_formation_heating.h — critical density of the H2 formation heating
//
// H2 forms in excited rovibrational levels.  The fraction of the formation
// energy that heats the gas, rather than being radiated, is
//
//     f = 1 / (1 + n_cr / nH),
//
// where nH [cm^-3] is the hydrogen nucleus number density and n_cr [cm^-3] the
// critical density of the vibrationally excited molecule: its radiative decay
// rate A over its collisional de-excitation rate per hydrogen nucleus,
//
//     n_cr = A / [y(H) gamma^H(T) + y(H2) gamma^H2(T)],
//
// with y(i) the abundance per hydrogen nucleus and gamma the de-excitation
// rate coefficients [cm^3 s^-1].  solve/chemreact.h (compute_chemistry_cooling)
// multiplies the formation energies by f below nH = 1e13 cm^-3.
//
// H2HeatNcr (core/state.h) selects n_cr:
//
//   Omukai2000 (the default before Cascade) — Omukai 2000, ApJ 534, 809, eq. 23:
//       n_cr = 1e6 T^-1/2 / [1.6 y(H) exp(-(400/T)^2)
//                            + 1.4 y(H2) exp(-12000/(T + 1200))]  cm^-3.
//     This is Hollenbach & McKee 1979 (HM79), ApJS 41, 555, eq. 6.45: A =
//     1e-6 s^-1 (one radiative step with Delta v = 2, HM79 p. 586), gamma^H =
//     gamma_20^H and gamma^H2 = gamma_10^H2 of HM79 eq. 6.29.  HM79 (p. 584)
//     state that their fit of the H coefficient is good to 20 % above 500 K
//     and to 50 % above 300 K; they state no accuracy below 300 K.
//
//   Lique2015 / Lique2015Extrap / Lique2015L20 — the H term replaced by a
//     thermal average of the state-to-state rate coefficients for
//     de-excitation of H2 by H of Lique 2015, MNRAS 453, 810 (quantum
//     calculation including the reactive channel; supplementary data at T =
//     100, 200, ..., 5000 K).  For each initial level (v=2, j),
//       S2_j = sum_j' k(2, j -> 0, j'),  S1_j = sum_j' k(2, j -> 1, j'),
//     summed over every final j' in the data.  <X> is the rotational-LTE
//     average over the initial j = 0-11 of v = 2 (all j of v = 2 in the
//     data), weighted by (2j + 1) w_j exp(-[E(2,j) - E(2,0)] / T) with w_j = 1
//     for even j and 3 for odd j (the weighting of Lique 2015 eq. 5).  Level
//     energies E [K] are those of Borysow, Frommhold & Moraldi 1989, ApJ 336,
//     495, eq. A11.
//     Lique2015 uses L_eff = <S2> + <S1>/2.  Two sensitivity options vary
//     one ingredient each: Lique2015L20 uses L20 = <S2> (Delta v = 2 only,
//     the definition of HM79's gamma_20^H), and Lique2015Extrap uses L_eff
//     with a power law below 100 K.
//       n_cr = 1e-6 / [y(H) gamma^H(T)
//                      + y(H2) 1.4e-12 T^1/2 exp(-12000/(T + 1200))]  cm^-3.
//     The H2 term is HM79's gamma_10^H2 as in eq. 23, not re-weighted like
//     L_eff.  A = 1e-6 s^-1 is HM79's value (p. 586).  With their level
//     parameters (p. 583), A20 + A21/2 = 4.1e-7 + 5.5e-7 = 9.6e-7 s^-1 is the
//     energy-weighted radiative loss rate of v = 2 that pairs with L_eff;
//     this pairing is our reading, not stated by HM79.  The pair is
//     self-consistent if the energy left in v = 1 (after an A21 decay or a
//     Delta v = 1 collision) is split between heat and radiation in the same
//     proportion f as that of v = 2; then f = n L_eff / (n L_eff + A20 +
//     A21/2) follows exactly, with n the collider density.
//
//     Assumptions and limits (the numbers are written by
//     tools/python/gen_h2heat_lique_table.py --report):
//     * One-stage model.  HM79's single radiative step (A = 1e-6 s^-1,
//       Delta v = 2) is kept, and v = 2 stands for every vibrational level
//       of the newly formed H2.  The same data give a thermally averaged
//       vibrational-energy removal coefficient of v = 3 that is 20, 4.6 and
//       2.1 times that of v = 2 at 100, 300 and 1000 K.  A model that
//       follows each v (with the radiative rates of each v) is not
//       implemented; the sign of its effect on f is not established.
//     * Rotational LTE within v = 2 (HM79, p. 584, take the J levels of
//       v = 1 as thermal above 1e4 cm^-3).  The rotational distribution of
//       newly formed H2 need not be thermal; per initial j, L_eff at 100 K
//       ranges over a factor of 3.4 (1.6e-13 to 5.4e-13 cm^3 s^-1).
//     * j = 0-11 hold >= 99 % of the v = 2 rotational partition function up
//       to 2000 K and 84 % at 5000 K; the average is over these levels only.
//     * Weighting a Delta v = 1 collision by one half counts the rotational
//       energy of the product as heat.  Counting only the energy that leaves
//       the molecule (product rotation excluded) gives 0.77-0.88 times L_eff.
//     * Between 277 K and 1673 K L_eff is smaller than the default's H term
//       gamma_20^H (minimum ratio 0.63 at 480 K), so lique2015 gives less
//       heating than the default there.  Below 277 K and above 1673 K it is
//       larger (3.26 at 200 K, 1.55 at 5000 K).  L20 is smaller than
//       gamma_20^H above 226 K.
//     * Lique 2015 gives no data below 100 K.  Lique2015 and Lique2015L20
//       hold the 100 K value below 100 K.  Every v = 2 -> v' < 2 rate
//       coefficient increases from 100 to 200 K, so holding is the upper
//       side.  Lique2015Extrap extrapolates log L_eff linearly in log T with
//       the 100-200 K slope, 3.02 (L_eff at 50 K: 0.12 times the held value).
//       Both treatments are assumptions.
//     * Above 5000 K the 5000 K value is held.
//     Between the 50 temperatures, log10 gamma is interpolated linearly in
//     log10 T, with the interval found directly from T (i = floor(T/100) -
//     1).  The tables are written by
//     tools/python/gen_h2heat_lique_table.py from the supplementary file
//     (not shipped); its --check mode compares them with this header.
//
//   Cascade — not a single n_cr: f of each formation channel from a
//     15-level vibrational cascade solved at run time, with the sub-options
//     ChemParams::h2heat_cascade (cooling/h2_formation_cascade.h).
//     h2_formation_heating_ncr returns NaN for it; compute_chemistry_cooling
//     takes a separate branch.
//
// Unit conventions: T_K in K, gamma in cm^3 s^-1, A in s^-1, n_cr in cm^-3.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <string_view>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "core/state.h"  // H2HeatNcr, abundance::to_lower_ascii

namespace arche {
namespace h2heat {

// Tables at T = 100, 200, ..., 5000 K: log10 T [K] as binary64 literals, the
// log10 of the node temperature of the generator (Python math.log10, the C
// library's), within 1 ulp of log10 T; a library that rounds correctly gives
// the neighbouring value at 1600 K (the literal is 0.53 ulp from log10 1600);
// log10 L_eff and log10 L20 [cm^3 s^-1] rounded once to 10 decimals (the data
// give k to 4 significant digits).
// BEGIN generated by tools/python/gen_h2heat_lique_table.py
inline constexpr int kNNode = 50;
// log10 T [K], T = 100, 200, ..., 5000 K (math.log10, within 1 ulp).
inline constexpr std::array<double, kNNode> kLog10T = {
    2.0, 2.3010299956639813, 2.4771212547196626, 2.6020599913279625,
    2.6989700043360187, 2.7781512503836434, 2.845098040014257, 2.9030899869919438,
    2.9542425094393248, 3.0, 3.041392685158225, 3.0791812460476247,
    3.113943352306837, 3.146128035678238, 3.1760912590556813, 3.204119982655925,
    3.230448921378274, 3.255272505103306, 3.278753600952829, 3.3010299956639813,
    3.322219294733919, 3.342422680822206, 3.361727836017593, 3.380211241711606,
    3.3979400086720375, 3.4149733479708178, 3.4313637641589874, 3.4471580313422194,
    3.462397997898956, 3.4771212547196626, 3.4913616938342726, 3.505149978319906,
    3.5185139398778875, 3.531478917042255, 3.5440680443502757, 3.5563025007672873,
    3.568201724066995, 3.57978359661681, 3.591064607026499, 3.6020599913279625,
    3.6127838567197355, 3.6232492903979003, 3.6334684555795866, 3.6434526764861874,
    3.6532125137753435, 3.662757831681574, 3.6720978579357175, 3.681241237375587,
    3.690196080028514, 3.6989700043360187};
// log10 L_eff [cm^3 s^-1].
inline constexpr std::array<double, kNNode> kLog10Leff = {
    -12.7788436427, -11.8697718012, -11.3850384882, -11.1079962120,
    -10.9250465888, -10.7920830200, -10.6891050388, -10.6056758549,
    -10.5358673997, -10.4759864544, -10.4236052214, -10.3771200138,
    -10.3353296742, -10.2974212742, -10.2627351520, -10.2307596023,
    -10.2011659159, -10.1736135087, -10.1478813430, -10.1237576266,
    -10.1010798372, -10.0797204010, -10.0595364398, -10.0404365691,
    -10.0223471012, -10.0051641878, -9.9888455196, -9.9733020250,
    -9.9585138086, -9.9443844742, -9.9309209742, -9.9180536643,
    -9.9057400951, -9.8939592998, -9.8826498588, -9.8718413734,
    -9.8614646524, -9.8515305744, -9.8419648548, -9.8327910371,
    -9.8239528713, -9.8154761353, -9.8072927038, -9.7994226294,
    -9.7918652542, -9.7845781661, -9.7775511208, -9.7707634638,
    -9.7642438422, -9.7579456878};
// log10 L20 [cm^3 s^-1].
inline constexpr std::array<double, kNNode> kLog10L20 = {
    -13.1366340690, -12.1275568957, -11.6367548931, -11.3650356108,
    -11.1889237971, -11.0618946836, -10.9634308691, -10.8830802799,
    -10.8151255556, -10.7560749137, -10.7037286054, -10.6566491528,
    -10.6138053184, -10.5744814709, -10.5381311780, -10.5043275424,
    -10.4727884055, -10.4432136401, -10.4154236593, -10.3892230811,
    -10.3644796279, -10.3410910114, -10.3189360059, -10.2978984329,
    -10.2779216020, -10.2589335040, -10.2408419025, -10.2235924647,
    -10.2071518380, -10.1914384304, -10.1764478833, -10.1621199655,
    -10.1484016931, -10.1352767573, -10.1226679954, -10.1106110706,
    -10.0990387481, -10.0879710732, -10.0773051784, -10.0670909925,
    -10.0572377430, -10.0478102694, -10.0386922440, -10.0299424634,
    -10.0215332714, -10.0134374590, -10.0056385017, -9.9981010881,
    -9.9908714834, -9.9838958692};
// END generated by tools/python/gen_h2heat_lique_table.py

// Radiative decay rate of the single-step model [s^-1] (HM79).
inline constexpr double kA = 1.0e-6;

}  // namespace h2heat

// True for the five enumerators; false for a value made by a cast.
inline constexpr bool h2heat_ncr_valid(H2HeatNcr c) {
  switch (c) {
    case H2HeatNcr::Omukai2000:
    case H2HeatNcr::Lique2015:
    case H2HeatNcr::Lique2015Extrap:
    case H2HeatNcr::Lique2015L20:
    case H2HeatNcr::Cascade:
      return true;
  }
  return false;
}

// The run-time names, for error messages.
inline constexpr const char* kH2HeatNcrNames =
    "omukai2000, lique2015, lique2015_extrap, lique2015_l20, cascade";

// Run-time name: omukai2000, lique2015, lique2015_extrap, lique2015_l20,
// cascade.
inline constexpr const char* h2heat_ncr_name(H2HeatNcr c) {
  switch (c) {
    case H2HeatNcr::Omukai2000:
      return "omukai2000";
    case H2HeatNcr::Lique2015:
      return "lique2015";
    case H2HeatNcr::Lique2015Extrap:
      return "lique2015_extrap";
    case H2HeatNcr::Lique2015L20:
      return "lique2015_l20";
    case H2HeatNcr::Cascade:
      return "cascade";
  }
  return "invalid";
}

// One-line description with the sources (written to the HDF5 output).
inline constexpr const char* h2heat_ncr_description(H2HeatNcr c) {
  switch (c) {
    case H2HeatNcr::Omukai2000:
      return "Omukai 2000, ApJ 534, 809, eq. 23 (Hollenbach & McKee 1979, "
             "ApJS 41, 555, eq. 6.45)";
    case H2HeatNcr::Lique2015:
      return "n_cr = 1e-6 s^-1 / [y(H) L_eff + y(H2) 1.4e-12 T^1/2 "
             "exp(-12000/(T+1200))]; L_eff = S2 + S1/2 of the v = 2 "
             "de-excitation by H (all final j'), rotational-LTE average over "
             "j = 0-11, from the rate coefficients of Lique 2015, MNRAS 453, "
             "810 (supplementary data, 100-5000 K); held at 100 K below 100 K "
             "and at 5000 K above 5000 K";
    case H2HeatNcr::Lique2015Extrap:
      return "sensitivity option: as lique2015, but below 100 K L_eff is a "
             "power law with the 100-200 K slope (extrapolation); n_cr = "
             "1e-6 s^-1 / [y(H) L_eff + y(H2) 1.4e-12 T^1/2 "
             "exp(-12000/(T+1200))], L_eff from Lique 2015, MNRAS 453, 810";
    case H2HeatNcr::Lique2015L20:
      return "sensitivity option: as lique2015 with L20 = S2 (Delta v = 2 "
             "only) in place of L_eff; n_cr = 1e-6 s^-1 / [y(H) L20 + y(H2) "
             "1.4e-12 T^1/2 exp(-12000/(T+1200))], L20 from Lique 2015, "
             "MNRAS 453, 810; held at 100 K below 100 K and at 5000 K above "
             "5000 K";
    case H2HeatNcr::Cascade:
      return "f per formation channel from the steady state of a 15-level "
             "vibrational cascade (v = 0-14, rotational LTE in each v) solved "
             "at run time: radiative rates from ExoMol 1H2 RACPPK (Roueff et "
             "al. 2019, A&A 630, A58); H-H2 de-excitation of v <= 3 from Lique "
             "2015, MNRAS 453, 810 (supplementary data), v >= 4 extrapolated; "
             "H2-H2 gamma_10 of Hollenbach & McKee 1979, ApJS 41, 555, eq. "
             "6.29; nascent distributions of Takahashi & Uehara 2001, ApJ 561, "
             "843, Tables 3-5 (grain), Launay et al. 1991, A&A 252, 842, Table "
             "2 (H-), v = 3 (H2+) and v = 14 (three-body); sub-options in the "
             "attribute h2heat_cascade";
  }
  return "invalid";
}

// Parse a run-time name (case-insensitive).  Returns false, leaving `out`
// unchanged, for anything else (the caller stops the run).
inline bool parse_h2heat_ncr(std::string_view s, H2HeatNcr& out) {
  const std::string v = abundance::to_lower_ascii(s);
  for (const H2HeatNcr c :
       {H2HeatNcr::Omukai2000, H2HeatNcr::Lique2015,
        H2HeatNcr::Lique2015Extrap, H2HeatNcr::Lique2015L20,
        H2HeatNcr::Cascade}) {
    if (v == h2heat_ncr_name(c)) {
      out = c;
      return true;
    }
  }
  return false;
}

// log10 of the H de-excitation rate coefficient gamma^H [cm^3 s^-1] of the
// three Lique 2015 choices at T_K [K].  NaN for Omukai2000, for Cascade, for a
// value outside the enumeration (not a Lique table) and for T_K = NaN.
inline double lique2015_log10_gamma_H(double T_K, H2HeatNcr c) {
  namespace t = h2heat;
  const std::array<double, t::kNNode>* lg = nullptr;
  switch (c) {
    case H2HeatNcr::Lique2015:
    case H2HeatNcr::Lique2015Extrap:
      lg = &t::kLog10Leff;
      break;
    case H2HeatNcr::Lique2015L20:
      lg = &t::kLog10L20;
      break;
    case H2HeatNcr::Omukai2000:
    case H2HeatNcr::Cascade:
      break;
  }
  if (lg == nullptr) return std::numeric_limits<double>::quiet_NaN();
  const std::array<double, t::kNNode>& g = *lg;
  const std::array<double, t::kNNode>& lT = t::kLog10T;
  const double x = std::log10(T_K);
  if (T_K <= 100.0) {
    // At and below 100 K: no data below.  Extrapolate with the 100-200 K
    // slope, or hold the 100 K value.
    return (c == H2HeatNcr::Lique2015Extrap)
               ? g[0] + (g[1] - g[0]) / (lT[1] - lT[0]) * (x - lT[0])
               : g[0];
  }
  if (T_K >= 5000.0) return g[t::kNNode - 1];
  if (arche::is_nan(T_K)) return T_K;
  // 100 K < T_K < 5000 K.  The nodes are 100 K apart, so the interval is
  // i = floor(T/100) - 1, clamped to 0..48; at a node x - lT[i] is 0, or one ulp
  // of x where std::log10 and the literal differ, and the table value is
  // returned exactly (tests/h2heat_ncr_option.cc checks every node).
  const double fi = std::floor(T_K / 100.0) - 1.0;
  const std::size_t i = static_cast<std::size_t>(
      std::min(std::max(fi, 0.0), static_cast<double>(t::kNNode - 2)));
  return g[i] + (g[i + 1] - g[i]) / (lT[i + 1] - lT[i]) * (x - lT[i]);
}

// The factors of n_cr of the Lique 2015 choices that depend on T_K [K] alone:
// the de-excitation rate coefficients gamma^H and gamma^H2 [cm^3 s^-1].  NaN
// gamma_H for a choice without a Lique table.
struct LiqueGamma {
  double gamma_H = 0.0, gamma_H2 = 0.0;
};

inline LiqueGamma lique2015_gamma(double T_K, H2HeatNcr c) {
  LiqueGamma g;
  g.gamma_H = std::pow(10.0, lique2015_log10_gamma_H(T_K, c));
  g.gamma_H2 = 1.4e-12 * std::sqrt(T_K) * std::exp(-12000.0 / (T_K + 1200.0));
  return g;
}

// n_cr [cm^-3] of the Lique 2015 choices from those factors.
inline double lique2015_ncr(double yH, double yH2, const LiqueGamma& g) {
  const double den = yH * g.gamma_H + yH2 * g.gamma_H2;
  return (den > 1.0e-60) ? h2heat::kA / den : 1.0e50;
}

// Critical density n_cr [cm^-3] at gas temperature T_K [K] for abundances yH =
// y(H) and yH2 = y(H2) per hydrogen nucleus.  When the de-excitation sum
// vanishes (no H and no H2) n_cr = 1e50 cm^-3, i.e. f = 0.  A value outside
// the enumeration returns NaN; chem_full_step rejects it first.
// Cascade has no single n_cr and also returns NaN.
//
// The two sentinel thresholds are on different scales.  Omukai2000 compares
// the dimensionless denom_cr with 1e-30, i.e. y(H) gamma^H + y(H2) gamma^H2 <
// 1e-42 T^1/2 cm^3 s^-1 (1e-41 at 100 K); the Lique choices compare that sum
// itself [cm^3 s^-1] with 1e-60.  For both, the sentinel n_cr = 1e50 cm^-3
// gives f < 1e-37 below nH = 1e13 cm^-3, and above the Lique threshold n_cr
// <= 1e54 cm^-3, so n_cr / nH cannot overflow.  The default keeps its
// threshold so that it stays bit-identical to the expression used before
// the choice existed.
inline double h2_formation_heating_ncr(double T_K, double yH, double yH2,
                                       H2HeatNcr c) {
  if (c == H2HeatNcr::Omukai2000) {
    // Omukai 2000 eq. 23, written exactly as before the choice existed so
    // this choice stays bit-identical.
    double denom_cr = 1.6 * yH * std::exp(-std::pow(400.0 / T_K, 2.0)) +
                      1.4 * yH2 * std::exp(-12000.0 / (T_K + 1200.0));
    return (denom_cr > 1.0e-30) ? 1.0e6 / std::sqrt(T_K) / denom_cr : 1.0e50;
  }
  if (!h2heat_ncr_valid(c) || c == H2HeatNcr::Cascade)
    return std::numeric_limits<double>::quiet_NaN();
  return lique2015_ncr(yH, yH2, lique2015_gamma(T_K, c));
}

}  // namespace arche
