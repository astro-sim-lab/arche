// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// fs_collision_coef.h — collision coefficients of the O I and C I
// fine-structure cooling (FsCollisionCoef, core/state.h): run-time names and
// the tabulated coefficients of the non-default choices.  The default
// coefficients (the Abrahamsson et al. 2007 fits, the 0.5 / 0.05 rule for H2,
// the constant electron coefficients) stay in oi_cool_fs / ci_cool_fs
// (cooling/cooling_molecular.h).
//
// Every function returns de-excitation coefficients k(u -> l) [cm^3 s^-1] in
// arche's level index (the ground level is 0):
//   O I : 0 = 3P2, 1 = 3P1, 2 = 3P0.  k10 = 3P1 -> 3P2 (63 um),
//         k20 = 3P0 -> 3P2 (44 um), k21 = 3P0 -> 3P1 (145 um).
//   C I : 0 = 3P0, 1 = 3P1, 2 = 3P2.  k10 = 3P1 -> 3P0 (609 um),
//         k20 = 3P2 -> 3P0 (230 um), k21 = 3P2 -> 3P1 (370 um).
// The cooling functions compute the excitation coefficients from detailed
// balance, k(l -> u) = (g_u / g_l) k(u -> l) exp(-dE_ul / k_B T).
//
// Sources (values typed from the papers; the tests in
// tests/fs_collision_coef.cc check each table against a second number printed
// in the same paper or in another one):
//   O + H   Lique2018  Lique, Klos, Alexander, Le Picard & Dagdigian 2018,
//                      MNRAS 474, 2313: Table 2 (p. 2316, 50-1000 K); 10, 20
//                      and 30 K read from the curves of Fig. 2 (p. 2315,
//                      coordinates of the vector figure, which reproduce
//                      Table 2 to 1 %).
//           Lique2018Lamda
//                      the O + H block of the LAMDA file oatom@lique.dat,
//                      whose header reads "Lique et al. 2018, MNRAS 474,
//                      2313 corrected, transmitted by M. Wolfire.  T-points
//                      selected by E. Roueff" (19 points, 10-8000 K).  What
//                      was corrected is not published.  At 100-1000 K the
//                      three transitions are about 1.33-1.37 times Table 2 of the
//                      paper; below 100 K the 63 um coefficient has another
//                      shape (0.91 times the Fig. 2 value at 10 K).  The
//                      paper computed 10-1000 K; how the 1260-8000 K points
//                      were made is not stated.  They are kept, so that the
//                      table is the LAMDA set as distributed (in place of the
//                      power law continued from 630-890 K).
//           Vieira2017 Vieira & Krems 2017, ApJ 835, 255: Tables 1-3 (p. 4,
//                      50-1000 K).  The tables give excitation coefficients;
//                      they are converted to de-excitation with the level
//                      energies of the paper (158 and 227 cm^-1, p. 2).
//   C + H   Yan2023    Yan & Babb 2023, MNRAS 518, 6004: Table 1 (p. 6007,
//                      relaxation, 10-10000 K).
//   O + H2  Jaquet, Staemmler, Smith & Flower 1992, J. Phys. B 25, 285:
//           Table 10(a) (p. 295, 20-1500 K; the caption prints C(3P_J), the
//           columns and the text are for O).
//   C + H2  Schroder, Staemmler, Smith, Flower & Jaquet 1991, J. Phys. B 24,
//           2487: Table 10 (p. 2501, 10-1200 K).
//           Both H2 tables give para- and ortho-H2 separately.  arche does
//           not follow the ortho:para ratio, so the coefficient is
//           0.75 k(ortho) + 0.25 k(para): ortho:para = 3, the ratio of the
//           statistical weights at high temperature.  This is an
//           approximation; the thermal ratio at 20 K is 3e-3.
//   O + e   Bell, Berrington & Thomas 1998, MNRAS 293, L83: Table 2 (p. L86,
//           effective collision strengths, column "P", 50-3000 K).
//   C + e   Johnson, Burke & Kingston 1987, J. Phys. B 20, 2553: eq. (2) and
//           Table 5 (p. 2562; ln of the effective collision strength as a
//           polynomial in ln T, 7.5-1000 K and 1000-10000 K).  Glover &
//           Jappsen 2007 (ApJ 666, 1, Table 6) print the first coefficient
//           of the 3P0-3P1 fit above 1000 K as -4.44600e2; Table 5 of
//           Johnson et al. gives +0.444600(3) = +444.600, used here.
//           k(u -> l) = beta_e Upsilon / (g_u T^1/2) with beta_e =
//           (2 pi / k_B)^1/2 hbar^2 / m_e^3/2 = 8.629e-6 cm^3 s^-1 K^1/2.
//   O + He  Monteiro & Flower 1987, MNRAS 228, 101: Table 2 (p. 106,
//           100-1000 K); 10, 20, 30, 50 and 70 K read from the curves of
//           Lique et al. 2018, Fig. 2 (the same figure reproduces Table 2 of
//           Monteiro & Flower to 1 %).  The 145 um values below 100 K
//           (1e-13 cm^3 s^-1) are 0.1 point on the figure's linear axis and
//           uncertain by tens of per cent.
//   C + He  Staemmler & Flower 1991, J. Phys. B 24, 2343: Table 4(a)
//           (p. 2350, 10-150 K).
//
// Between the tabulated temperatures the coefficients are interpolated
// linearly in (ln T, ln k) (electrons: ln Upsilon).  Outside a table:
//   below the first temperature, the first value is held (heavy partners: k;
//     electrons: Upsilon, so that k varies as T^-1/2);
//   above the last temperature, the last interval is continued as a power
//     law with its own slope, rising or falling (the C + H2 table falls from
//     1100 to 1200 K; the same treatment Cloudy uses for C + He above 150 K).
// The C + e fit is used with T clamped to [7.5, 10000] K for Upsilon.
// Every function assumes a finite T_K > 0 (the cooling functions are called
// with such a T).  NaN is not handled consistently: the tables hold the first
// value, the electron coefficients return NaN.
// ---------------------------------------------------------------------------
#include <cmath>
#include <cstddef>
#include <iterator>
#include <string>
#include <string_view>

#include "core/state.h"  // FsCollisionCoef, phys::, abundance::to_lower_ascii

namespace arche {

// ===========================================================================
// Run-time names
// ===========================================================================

template <class E>
struct FsChoice {
  E value;
  const char* name;         // run-time name (lower case)
  const char* description;  // one line, written to the HDF5 output
};

// FsChoiceList<E>::items lists every enumerator of E with its name.
template <class E>
struct FsChoiceList;

template <>
struct FsChoiceList<OiHCoef> {
  static constexpr const char* key = "oi_h";
  static constexpr FsChoice<OiHCoef> items[] = {
      {OiHCoef::Abrahamsson2007, "abrahamsson2007",
       "Abrahamsson, Krems & Dalgarno 2007, ApJ 654, 1171 (fit)"},
      {OiHCoef::Lique2018, "lique2018",
       "Lique et al. 2018, MNRAS 474, 2313, Table 2 (10-30 K from Fig. 2)"},
      {OiHCoef::Lique2018Lamda, "lique2018_lamda",
       "Lique et al. 2018, MNRAS 474, 2313, corrected set of the LAMDA file "
       "oatom@lique.dat (10-8000 K); the correction is not published"},
      {OiHCoef::Vieira2017, "vieira2017",
       "Vieira & Krems 2017, ApJ 835, 255, Tables 1-3"}};
};

template <>
struct FsChoiceList<CiHCoef> {
  static constexpr const char* key = "ci_h";
  static constexpr FsChoice<CiHCoef> items[] = {
      {CiHCoef::Abrahamsson2007, "abrahamsson2007",
       "Abrahamsson, Krems & Dalgarno 2007, ApJ 654, 1171 (fit)"},
      {CiHCoef::Yan2023, "yan2023",
       "Yan & Babb 2023, MNRAS 518, 6004, Table 1"}};
};

template <>
struct FsChoiceList<FsH2Coef> {
  static constexpr const char* key = "h2";
  static constexpr FsChoice<FsH2Coef> items[] = {
      {FsH2Coef::Rule, "rule",
       "0.5 times the H coefficient, 0.05 for O 3P0-3P1 and C 3P1-3P0"},
      {FsH2Coef::Quantum, "quantum",
       "O: Jaquet et al. 1992, J. Phys. B 25, 285, Table 10(a); C: Schroder "
       "et al. 1991, J. Phys. B 24, 2487, Table 10; ortho:para = 3"}};
};

template <>
struct FsChoiceList<FsElectronCoef> {
  static constexpr const char* key = "electron";
  static constexpr FsChoice<FsElectronCoef> items[] = {
      {FsElectronCoef::Proton, "proton",
       "constants (O: 1.4e-8, 1.4e-8, 5.0e-9; C: 3.0e-9, 5.0e-9, 1.5e-8 "
       "cm^3 s^-1), the proton coefficients of Hollenbach & McKee 1989, "
       "Table 8"},
      {FsElectronCoef::Quantum, "quantum",
       "O: Bell, Berrington & Thomas 1998, MNRAS 293, L83, Table 2; C: "
       "Johnson, Burke & Kingston 1987, J. Phys. B 20, 2553, Table 5"}};
};

template <>
struct FsChoiceList<FsHe> {
  static constexpr const char* key = "he";
  static constexpr FsChoice<FsHe> items[] = {
      {FsHe::Off, "off", "no collisions with He"},
      {FsHe::On, "on",
       "O: Monteiro & Flower 1987, MNRAS 228, 101, Table 2 (below 100 K: "
       "Lique et al. 2018, Fig. 2); C: Staemmler & Flower 1991, J. Phys. B "
       "24, 2343, Table 4(a)"}};
};

// The entry of `v`, or nullptr for a value made by a cast.
template <class E>
constexpr const FsChoice<E>* fs_choice(E v) {
  for (const FsChoice<E>& c : FsChoiceList<E>::items)
    if (c.value == v) return &c;
  return nullptr;
}

template <class E>
constexpr bool fs_choice_valid(E v) {
  return fs_choice(v) != nullptr;
}

// Run-time name, or "invalid".
template <class E>
constexpr const char* fs_choice_name(E v) {
  const FsChoice<E>* c = fs_choice(v);
  return c ? c->name : "invalid";
}

// "a, b, c": the accepted names, for error messages.
template <class E>
std::string fs_choice_names() {
  std::string s;
  for (const FsChoice<E>& c : FsChoiceList<E>::items) {
    if (!s.empty()) s += ", ";
    s += c.name;
  }
  return s;
}

// Parse a run-time name (case-insensitive).  Returns false, leaving `out`
// unchanged, for anything else (the caller stops the run).
template <class E>
bool parse_fs_choice(std::string_view s, E& out) {
  const std::string v = abundance::to_lower_ascii(s);
  for (const FsChoice<E>& c : FsChoiceList<E>::items) {
    if (v == c.name) {
      out = c.value;
      return true;
    }
  }
  return false;
}

inline constexpr bool fs_collision_coef_valid(const FsCollisionCoef& f) {
  return fs_choice_valid(f.oi_h) && fs_choice_valid(f.ci_h) &&
         fs_choice_valid(f.h2) && fs_choice_valid(f.electron) &&
         fs_choice_valid(f.he);
}

inline constexpr bool fs_collision_coef_is_default(const FsCollisionCoef& f) {
  const FsCollisionCoef d{};
  return f.oi_h == d.oi_h && f.ci_h == d.ci_h && f.h2 == d.h2 &&
         f.electron == d.electron && f.he == d.he;
}

// "oi_h=lique2018 (source); ci_h=...; h2=...; electron=...; he=..." with the
// sources (the HDF5 attribute), or "oi_h=lique2018, ci_h=..., ..." without.
inline std::string fs_collision_coef_description(const FsCollisionCoef& f,
                                                 bool with_sources = true) {
  std::string s;
  auto add = [&s, with_sources](auto v) {
    using E = decltype(v);
    const FsChoice<E>* c = fs_choice(v);
    if (!s.empty()) s += with_sources ? "; " : ", ";
    s += std::string(FsChoiceList<E>::key) + "=" +
         (c ? std::string(c->name) : std::string("invalid"));
    if (c && with_sources) s += std::string(" (") + c->description + ")";
  };
  add(f.oi_h);
  add(f.ci_h);
  add(f.h2);
  add(f.electron);
  add(f.he);
  return s;
}

// ===========================================================================
// Tabulated coefficients
// ===========================================================================

// De-excitation coefficients [cm^3 s^-1] of the three transitions.
struct FsRates {
  double k10 = 0.0;
  double k20 = 0.0;
  double k21 = 0.0;
};

namespace fs_data {

// hc / k_B [cm K]: converts a level energy in cm^-1 to K.
inline constexpr double kHcOverK = phys::h_P * phys::c_light / phys::k_B;

// O + H, Lique et al. 2018 (de-excitation, 1e-10 cm^3 s^-1).  Table 2:
// "j = 1 -> j = 2" = k10, "j = 0 -> j = 2" = k20, "j = 0 -> j = 1" = k21.
// 10, 20, 30 K: Fig. 2.
inline constexpr double kLiqueH_T[] = {10.0,  20.0,  30.0,  50.0,  100.0,
                                       200.0, 300.0, 500.0, 700.0, 1000.0};
inline constexpr double kLiqueH_10[] = {0.775, 0.768, 0.786, 0.86, 1.11,
                                        1.66,  2.14,  2.87,  3.42, 4.00};
inline constexpr double kLiqueH_20[] = {0.518, 0.504, 0.519, 0.57, 0.76,
                                        1.16,  1.54,  2.17,  2.64, 3.14};
inline constexpr double kLiqueH_21[] = {0.871, 0.816, 0.805, 0.81, 0.83,
                                        0.96,  1.13,  1.52,  1.90, 2.43};

// O + H, LAMDA oatom@lique.dat (de-excitation, cm^3 s^-1, as printed in the
// file).  LAMDA levels 1, 2, 3 = 3P2, 3P1, 3P0: transition 1 (2 -> 1) = k10,
// 2 (3 -> 1) = k20, 3 (3 -> 2) = k21.
inline constexpr double kLamdaH_T[] = {
    10.0,   20.0,   30.0,   40.0,   60.0,   80.0,   110.0,
    160.0,  220.0,  320.0,  450.0,  630.0,  890.0,  1260.0,
    1780.0, 2510.0, 3550.0, 5010.0, 8000.0};
inline constexpr double kLamdaH_10[] = {
    7.0204e-11, 8.2028e-11, 9.0584e-11, 9.8459e-11, 1.1421e-10,
    1.3039e-10, 1.5488e-10, 1.9425e-10, 2.3747e-10, 2.9974e-10,
    3.6597e-10, 4.3801e-10, 5.1576e-10, 5.9551e-10, 6.7682e-10,
    7.6338e-10, 8.6209e-10, 9.7867e-10, 1.1762e-09};
inline constexpr double kLamdaH_20[] = {
    7.3118e-11, 6.9519e-11, 7.1053e-11, 7.4232e-11, 8.2569e-11,
    9.2191e-11, 1.0783e-10, 1.3515e-10, 1.6763e-10, 2.1768e-10,
    2.7340e-10, 3.3530e-10, 4.0291e-10, 4.7408e-10, 5.5063e-10,
    6.3692e-10, 7.3695e-10, 8.4933e-10, 1.0160e-09};
inline constexpr double kLamdaH_21[] = {
    1.2258e-10, 1.1282e-10, 1.1049e-10, 1.1007e-10, 1.1069e-10,
    1.1194e-10, 1.1472e-10, 1.2189e-10, 1.3383e-10, 1.5806e-10,
    1.9211e-10, 2.3911e-10, 3.0442e-10, 3.9226e-10, 5.0606e-10,
    6.4819e-10, 8.2175e-10, 1.0238e-09, 1.3390e-09};

// O + H, Vieira & Krems 2017, "This Work" columns (EXCITATION, 1e-11 cm^3
// s^-1).  Table 3 "j = 2 -> j' = 1" = arche 0 -> 1, Table 2 "j = 2 -> j' = 0"
// = 0 -> 2, Table 1 "j = 1 -> j' = 0" = 1 -> 2.  Level energies of the paper:
// 158 cm^-1 (3P1) and 227 cm^-1 (3P0).
inline constexpr double kVieiraH_T[] = {50.0,  70.0,  100.0, 150.0,
                                        200.0, 250.0, 300.0, 350.0,
                                        400.0, 450.0, 500.0, 600.0,
                                        700.0, 800.0, 900.0, 1000.0};
inline constexpr double kVieiraH_ex01[] = {
    0.103, 0.427, 1.32,  3.47,  5.99,  8.59,  11.17, 13.66,
    16.04, 18.30, 20.44, 24.39, 27.92, 31.10, 33.98, 36.61};
inline constexpr double kVieiraH_ex02[] = {
    0.0016, 0.0138, 0.0755, 0.321, 0.717, 1.21, 1.76, 2.34,
    2.93,   3.52,   4.09,   5.18,  6.20,  7.15, 8.02, 8.82};
inline constexpr double kVieiraH_ex12[] = {
    2.00,  4.00,  6.83,  10.48, 13.08, 14.99, 16.44, 17.58,
    18.50, 19.25, 19.89, 20.91, 21.71, 22.36, 22.92, 23.42};
inline constexpr double kVieiraE1_cm = 158.0;  // 3P1 [cm^-1]
inline constexpr double kVieiraE2_cm = 227.0;  // 3P0 [cm^-1]

// C + H, Yan & Babb 2023 Table 1, relaxation (1e-9 cm^3 s^-1).
// "j = 1 -> j = 0" = k10, "j = 2 -> j = 0" = k20, "j = 2 -> j = 1" = k21.
inline constexpr double kYanH_T[] = {10.0,   20.0,   50.0,   70.0,  100.0,
                                     200.0,  500.0,  700.0,  1000.0, 2000.0,
                                     5000.0, 7000.0, 10000.0};
inline constexpr double kYanH_10[] = {0.199, 0.182, 0.157, 0.153, 0.152,
                                      0.159, 0.189, 0.205, 0.227, 0.284,
                                      0.400, 0.458, 0.527};
inline constexpr double kYanH_20[] = {0.086, 0.080, 0.077, 0.081, 0.088,
                                      0.110, 0.149, 0.167, 0.189, 0.245,
                                      0.346, 0.393, 0.451};
inline constexpr double kYanH_21[] = {0.252, 0.251, 0.256, 0.265, 0.283,
                                      0.339, 0.450, 0.504, 0.572, 0.743,
                                      1.061, 1.213, 1.397};

// O + H2, Jaquet et al. 1992 Table 10(a), de-excitation (1e-10 cm^3 s^-1).
// "1 -> 2" = k10, "0 -> 2" = k20, "0 -> 1" = k21.
inline constexpr double kJaquet_T[] = {
    20.0,  40.0,  60.0,  80.0,  100.0, 120.0,  140.0,  160.0,  180.0,
    200.0, 250.0, 300.0, 350.0, 400.0, 450.0,  500.0,  600.0,  700.0,
    800.0, 900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0};
inline constexpr double kJaquetP_10[] = {
    0.89, 1.04, 1.21, 1.36, 1.49, 1.60, 1.69,
    1.78, 1.86, 1.93, 2.07, 2.19, 2.29,
    2.37, 2.45, 2.51, 2.64, 2.76, 2.87, 2.98,
    3.08, 3.17, 3.26, 3.34, 3.41, 3.48};
inline constexpr double kJaquetP_20[] = {
    1.11, 1.90, 2.05, 2.21, 2.37, 2.52, 2.66,
    2.79, 2.90, 3.01, 3.23, 3.41, 3.56,
    3.68, 3.78, 3.87, 4.04, 4.18, 4.31, 4.44,
    4.56, 4.67, 4.77, 4.87, 4.95, 5.02};
inline constexpr double kJaquetP_21[] = {
    0.004, 0.008, 0.012, 0.016, 0.021, 0.026, 0.032, 0.038, 0.045,
    0.052, 0.071, 0.090, 0.111, 0.131, 0.152, 0.173, 0.214, 0.253,
    0.290, 0.325, 0.357, 0.387, 0.414, 0.439, 0.461, 0.480};
inline constexpr double kJaquetO_10[] = {
    0.80, 0.95, 1.11, 1.25, 1.37, 1.48, 1.58,
    1.67, 1.75, 1.83, 1.99, 2.14, 2.26,
    2.37, 2.47, 2.57, 2.74, 2.90, 3.05, 3.19,
    3.32, 3.44, 3.55, 3.65, 3.74, 3.82};
inline constexpr double kJaquetO_20[] = {
    0.94, 1.77, 1.90, 2.06, 2.23, 2.38, 2.54,
    2.68, 2.81, 2.94, 3.21, 3.44, 3.64,
    3.80, 3.95, 4.08, 4.31, 4.51, 4.69, 4.86,
    5.02, 5.16, 5.29, 5.40, 5.50, 5.59};
inline constexpr double kJaquetO_21[] = {
    0.009, 0.017, 0.020, 0.025, 0.030, 0.036, 0.043, 0.050, 0.058,
    0.066, 0.087, 0.110, 0.135, 0.159, 0.185, 0.210, 0.259, 0.306,
    0.351, 0.394, 0.433, 0.470, 0.503, 0.533, 0.560, 0.584};

// C + H2, Schroder et al. 1991 Table 10, de-excitation (1e-10 cm^3 s^-1).
inline constexpr double kSchroder_T[] = {
    10.0,  20.0,  30.0,  40.0,  50.0,  60.0,  70.0,  80.0,  90.0,  100.0,
    120.0, 140.0, 160.0, 180.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0,
    500.0, 600.0, 700.0, 800.0, 900.0, 1000.0, 1100.0, 1200.0};
inline constexpr double kSchroderP_10[] = {
    0.96, 1.00, 0.91, 0.83, 0.77, 0.73, 0.70, 0.69, 0.67, 0.67,
    0.66, 0.66, 0.66, 0.67, 0.67, 0.69, 0.71, 0.72, 0.74, 0.75,
    0.76, 0.78, 0.80, 0.81, 0.82, 0.81, 0.81, 0.80};
inline constexpr double kSchroderP_20[] = {
    0.96, 0.99, 0.97, 0.95, 0.92, 0.90, 0.89, 0.87, 0.86, 0.86,
    0.85, 0.84, 0.84, 0.84, 0.85, 0.87, 0.88, 0.91, 0.93, 0.95,
    0.96, 1.00, 1.02, 1.04, 1.04, 1.04, 1.04, 1.03};
inline constexpr double kSchroderP_21[] = {
    1.75, 1.84, 1.84, 1.81, 1.79, 1.77, 1.76, 1.75, 1.75, 1.75,
    1.77, 1.79, 1.81, 1.84, 1.88, 1.96, 2.04, 2.12, 2.19, 2.26,
    2.32, 2.43, 2.51, 2.57, 2.60, 2.62, 2.61, 2.60};
inline constexpr double kSchroderO_10[] = {
    0.73, 0.81, 0.80, 0.78, 0.76, 0.74, 0.73, 0.72, 0.71, 0.71,
    0.71, 0.70, 0.71, 0.71, 0.71, 0.73, 0.74, 0.76, 0.77, 0.79,
    0.80, 0.83, 0.84, 0.86, 0.86, 0.86, 0.86, 0.85};
inline constexpr double kSchroderO_20[] = {
    0.52, 0.58, 0.60, 0.62, 0.63, 0.64, 0.65, 0.67, 0.68, 0.69,
    0.71, 0.73, 0.75, 0.77, 0.79, 0.83, 0.87, 0.91, 0.94, 0.97,
    1.00, 1.04, 1.08, 1.10, 1.11, 1.12, 1.12, 1.11};
inline constexpr double kSchroderO_21[] = {
    0.92, 1.05, 1.13, 1.19, 1.25, 1.30, 1.35, 1.39, 1.43, 1.48,
    1.55, 1.63, 1.70, 1.76, 1.82, 1.96, 2.08, 2.18, 2.28, 2.37,
    2.45, 2.58, 2.69, 2.76, 2.81, 2.83, 2.84, 2.83};

// Weight of ortho-H2 (ortho:para = 3).
inline constexpr double kOrthoFraction = 0.75;

// O + e, Bell et al. 1998 Table 2, column "P" (effective collision strength,
// dimensionless).  3P2-3P1 -> k10 (g_u = 3), 3P2-3P0 -> k20 (g_u = 1),
// 3P1-3P0 -> k21 (g_u = 1).
inline constexpr double kBell_T[] = {50.0,   100.0,  200.0, 500.0,
                                     1000.0, 2000.0, 3000.0};
inline constexpr double kBell_U10[] = {8.34e-4, 1.26e-3, 1.79e-3, 2.58e-3,
                                       3.35e-3, 4.61e-3, 5.92e-3};
inline constexpr double kBell_U20[] = {3.23e-4, 5.00e-4, 7.34e-4, 1.12e-3,
                                       1.49e-3, 2.08e-3, 2.64e-3};
inline constexpr double kBell_U21[] = {2.74e-7, 8.92e-7, 2.78e-6, 1.05e-5,
                                       2.38e-5, 4.62e-5, 6.98e-5};
inline constexpr double kBell_gu[3] = {3.0, 1.0, 1.0};

// C + e, Johnson et al. 1987 Table 5: ln Upsilon = a0 + a1 X + ... + a4 X^4,
// X = ln T.  Rows: 3P0-3P1 (k10, g_u = 3), 3P0-3P2 (k20, g_u = 5), 3P1-3P2
// (k21, g_u = 5).
inline constexpr double kJohnson_lo[3][5] = {
    {-9.25141, -0.773782, 0.361184, -0.0150892, -6.56325e-4},
    {-7.69735, -1.30743, 0.697638, -0.111338, 7.05277e-3},
    {-7.43870, -0.574430, 0.358264, -0.0418166, 2.35272e-3}};  // 7.5-1000 K
inline constexpr double kJohnson_hi[3][5] = {
    {444.600, -227.913, 42.5952, -3.47620, 0.105085},
    {350.609, -187.474, 36.1803, -3.03283, 0.0938138},
    {386.186, -202.192, 38.5049, -3.19268, 0.0978573}};  // 1000-10000 K
inline constexpr double kJohnson_gu[3] = {3.0, 5.0, 5.0};
inline constexpr double kJohnson_Tmin = 7.5;
inline constexpr double kJohnson_Tmid = 1000.0;
inline constexpr double kJohnson_Tmax = 10000.0;

// O + He (de-excitation, cm^3 s^-1).  10-70 K: Lique et al. 2018 Fig. 2;
// 100-1000 K: Monteiro & Flower 1987 Table 2, "1 -> 2" = k10, "0 -> 2" =
// k20, "0 -> 1" = k21.
inline constexpr double kOHe_T[] = {10.0,  20.0,  30.0,  50.0,  70.0,
                                    100.0, 200.0, 300.0, 400.0, 500.0,
                                    600.0, 700.0, 800.0, 900.0, 1000.0};
inline constexpr double kOHe_10[] = {
    1.65e-11, 1.86e-11, 2.15e-11, 2.78e-11, 3.41e-11,
    0.380e-10, 0.615e-10, 0.809e-10, 0.996e-10, 0.117e-9,
    0.131e-9,  0.145e-9,  0.160e-9,  0.174e-9,  0.188e-9};
inline constexpr double kOHe_20[] = {
    2.80e-11, 2.94e-11, 3.34e-11, 4.30e-11, 5.31e-11,
    0.578e-10, 0.992e-10, 0.132e-9, 0.160e-9, 0.185e-9,
    0.206e-9,  0.225e-9,  0.245e-9, 0.262e-9, 0.277e-9};
inline constexpr double kOHe_21[] = {
    1.10e-13, 1.71e-13, 2.58e-13, 5.10e-13, 8.58e-13,
    0.144e-11, 0.460e-11, 0.855e-11, 0.128e-10, 0.171e-10,
    0.215e-10, 0.259e-10, 0.301e-10, 0.343e-10, 0.386e-10};

// C + He, Staemmler & Flower 1991 Table 4(a) (1e-11 cm^3 s^-1).
inline constexpr double kStaemmler_T[] = {10.0, 20.0,  30.0,  40.0, 60.0,
                                          80.0, 100.0, 120.0, 150.0};
inline constexpr double kStaemmler_10[] = {0.849, 1.35, 1.53, 1.59, 1.65,
                                           1.69,  1.74, 1.79, 1.86};
inline constexpr double kStaemmler_20[] = {4.05, 4.23, 4.30, 4.34, 4.37,
                                           4.39, 4.42, 4.46, 4.53};
inline constexpr double kStaemmler_21[] = {7.15, 7.48, 7.64, 7.75, 7.92,
                                           8.09, 8.29, 8.51, 8.83};

}  // namespace fs_data

namespace fs_detail {

// A three-transition table in natural logs: lnT[i], lnv[t][i] with t = 0, 1,
// 2 for k10, k20, k21.
template <std::size_t N>
struct LnTable3 {
  double lnT[N];
  double lnv[3][N];
};

// ln of (scale * v) for the three columns.
template <std::size_t N>
LnTable3<N> make_ln_table(const double (&T)[N], const double (&v10)[N],
                          const double (&v20)[N], const double (&v21)[N],
                          double scale) {
  LnTable3<N> t{};
  for (std::size_t i = 0; i < N; ++i) {
    t.lnT[i] = std::log(T[i]);
    t.lnv[0][i] = std::log(scale * v10[i]);
    t.lnv[1][i] = std::log(scale * v20[i]);
    t.lnv[2][i] = std::log(scale * v21[i]);
  }
  return t;
}

// Linear interpolation in (ln T, ln v).  Below lnT[0] the first value is held;
// above lnT[N-1] the last interval is continued.  Returns exp of the result
// for the three columns.
template <std::size_t N>
FsRates eval_ln_table(const LnTable3<N>& t, double lnT) {
  static_assert(N >= 2, "a table needs two points");
  if (!(lnT > t.lnT[0]))  // also catches NaN: hold the first value
    return {std::exp(t.lnv[0][0]), std::exp(t.lnv[1][0]),
            std::exp(t.lnv[2][0])};
  std::size_t i = 0;
  while (i + 2 < N && lnT > t.lnT[i + 1]) ++i;
  const double w = (lnT - t.lnT[i]) / (t.lnT[i + 1] - t.lnT[i]);
  auto at = [&](int c) {
    return std::exp(t.lnv[c][i] + w * (t.lnv[c][i + 1] - t.lnv[c][i]));
  };
  return {at(0), at(1), at(2)};
}

// beta_e = (2 pi / k_B)^1/2 hbar^2 / m_e^3/2 [cm^3 s^-1 K^1/2]: k(u -> l) =
// beta_e Upsilon / (g_u T^1/2) for electron collisions.
inline double electron_beta() {
  static const double b = std::sqrt(2.0 * phys::pi / phys::k_B) * phys::hbar *
                          phys::hbar / (phys::m_e * std::sqrt(phys::m_e));
  return b;
}

}  // namespace fs_detail

// O + H, tabulated choices (Lique2018, Lique2018Lamda, Vieira2017).
// Abrahamsson2007 is the fit in oi_cool_fs; asking for it here returns zeros.
inline FsRates oi_h_table(OiHCoef c, double T_K) {
  using namespace fs_data;
  if (c == OiHCoef::Lique2018) {
    static const auto t = fs_detail::make_ln_table(kLiqueH_T, kLiqueH_10,
                                                   kLiqueH_20, kLiqueH_21,
                                                   1.0e-10);
    return fs_detail::eval_ln_table(t, std::log(T_K));
  }
  if (c == OiHCoef::Lique2018Lamda) {
    static const auto t = fs_detail::make_ln_table(kLamdaH_T, kLamdaH_10,
                                                   kLamdaH_20, kLamdaH_21,
                                                   1.0);
    return fs_detail::eval_ln_table(t, std::log(T_K));
  }
  if (c == OiHCoef::Vieira2017) {
    // excitation k(l -> u) -> de-excitation k(u -> l) = k(l -> u) (g_l /
    // g_u) exp(dE / T), g(3P2, 3P1, 3P0) = 5, 3, 1, energies of the paper.
    static const auto t = [] {
      constexpr std::size_t N = std::size(kVieiraH_T);
      double d10[N], d20[N], d21[N];
      const double e1 = kVieiraE1_cm * kHcOverK, e2 = kVieiraE2_cm * kHcOverK;
      for (std::size_t i = 0; i < N; ++i) {
        const double T = kVieiraH_T[i];
        d10[i] = kVieiraH_ex01[i] * (5.0 / 3.0) * std::exp(e1 / T);
        d20[i] = kVieiraH_ex02[i] * 5.0 * std::exp(e2 / T);
        d21[i] = kVieiraH_ex12[i] * 3.0 * std::exp((e2 - e1) / T);
      }
      return fs_detail::make_ln_table(kVieiraH_T, d10, d20, d21, 1.0e-11);
    }();
    return fs_detail::eval_ln_table(t, std::log(T_K));
  }
  return {};
}

// C + H, Yan & Babb 2023.
inline FsRates ci_h_yan2023(double T_K) {
  using namespace fs_data;
  static const auto t =
      fs_detail::make_ln_table(kYanH_T, kYanH_10, kYanH_20, kYanH_21, 1.0e-9);
  return fs_detail::eval_ln_table(t, std::log(T_K));
}

// ortho:para = 3 mixture of two interpolated tables.
inline FsRates fs_mix_ortho_para(const FsRates& o, const FsRates& p) {
  using fs_data::kOrthoFraction;
  return {kOrthoFraction * o.k10 + (1.0 - kOrthoFraction) * p.k10,
          kOrthoFraction * o.k20 + (1.0 - kOrthoFraction) * p.k20,
          kOrthoFraction * o.k21 + (1.0 - kOrthoFraction) * p.k21};
}

// O + H2, Jaquet et al. 1992 (ortho:para = 3).
inline FsRates oi_h2_quantum(double T_K) {
  using namespace fs_data;
  static const auto tp = fs_detail::make_ln_table(
      kJaquet_T, kJaquetP_10, kJaquetP_20, kJaquetP_21, 1.0e-10);
  static const auto to = fs_detail::make_ln_table(
      kJaquet_T, kJaquetO_10, kJaquetO_20, kJaquetO_21, 1.0e-10);
  const double lnT = std::log(T_K);
  return fs_mix_ortho_para(fs_detail::eval_ln_table(to, lnT),
                           fs_detail::eval_ln_table(tp, lnT));
}

// C + H2, Schroder et al. 1991 (ortho:para = 3).
inline FsRates ci_h2_quantum(double T_K) {
  using namespace fs_data;
  static const auto tp = fs_detail::make_ln_table(
      kSchroder_T, kSchroderP_10, kSchroderP_20, kSchroderP_21, 1.0e-10);
  static const auto to = fs_detail::make_ln_table(
      kSchroder_T, kSchroderO_10, kSchroderO_20, kSchroderO_21, 1.0e-10);
  const double lnT = std::log(T_K);
  return fs_mix_ortho_para(fs_detail::eval_ln_table(to, lnT),
                           fs_detail::eval_ln_table(tp, lnT));
}

// O + e, Bell et al. 1998.
inline FsRates oi_e_quantum(double T_K) {
  using namespace fs_data;
  static const auto t = fs_detail::make_ln_table(kBell_T, kBell_U10, kBell_U20,
                                                 kBell_U21, 1.0);
  const FsRates u = fs_detail::eval_ln_table(t, std::log(T_K));
  const double f = fs_detail::electron_beta() / std::sqrt(T_K);
  return {f * u.k10 / kBell_gu[0], f * u.k20 / kBell_gu[1],
          f * u.k21 / kBell_gu[2]};
}

// Effective collision strength of C + e (Johnson et al. 1987, eq. 2) for
// transition t = 0, 1, 2 (k10, k20, k21); T clamped to [7.5, 10000] K.
inline double ci_e_upsilon(int t, double T_K) {
  using namespace fs_data;
  const double T = std::fmin(std::fmax(T_K, kJohnson_Tmin), kJohnson_Tmax);
  const double* a = (T <= kJohnson_Tmid) ? kJohnson_lo[t] : kJohnson_hi[t];
  const double X = std::log(T);
  return std::exp(a[0] + X * (a[1] + X * (a[2] + X * (a[3] + X * a[4]))));
}

// C + e, Johnson et al. 1987.
inline FsRates ci_e_quantum(double T_K) {
  using namespace fs_data;
  const double f = fs_detail::electron_beta() / std::sqrt(T_K);
  return {f * ci_e_upsilon(0, T_K) / kJohnson_gu[0],
          f * ci_e_upsilon(1, T_K) / kJohnson_gu[1],
          f * ci_e_upsilon(2, T_K) / kJohnson_gu[2]};
}

// O + He, Monteiro & Flower 1987 (Lique et al. 2018 below 100 K).
inline FsRates oi_he(double T_K) {
  using namespace fs_data;
  static const auto t =
      fs_detail::make_ln_table(kOHe_T, kOHe_10, kOHe_20, kOHe_21, 1.0);
  return fs_detail::eval_ln_table(t, std::log(T_K));
}

// C + He, Staemmler & Flower 1991.
inline FsRates ci_he(double T_K) {
  using namespace fs_data;
  static const auto t = fs_detail::make_ln_table(
      kStaemmler_T, kStaemmler_10, kStaemmler_20, kStaemmler_21, 1.0e-11);
  return fs_detail::eval_ln_table(t, std::log(T_K));
}

}  // namespace arche
