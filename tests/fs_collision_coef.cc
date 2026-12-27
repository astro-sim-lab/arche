// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// fs_collision_coef.cc — CTest gate for ChemParams::fs_coef, the collision
// coefficients of the O I and C I fine-structure cooling
// (cooling/fs_collision_coef.h, cooling/cooling_molecular.h).
//
//   [a] defaults, names and the rejection of invalid values.
//   [b] transcription, ratio checks: tables against a second number printed
//       in the same paper or in another one (two points or fewer each; the
//       absolute check of each table is [b2]):
//         O + H  Lique2018  — Table 2 against the curve coordinates of Fig. 2
//                             (100, 200 K; within 1.5 %).
//         O + H  Lique2018Lamda — the LAMDA set against Table 2 of the paper
//                             it corrects: 1.32-1.38 times Table 2 at
//                             100-1000 K for all three transitions (the
//                             file gives 1.325-1.372), so an exponent or a
//                             column slip shows.
//         O + H  Vieira2017 — the excitation tables converted to
//                             de-excitation against the VK17 column of
//                             Lique et al. 2018 Table 2 (within 2 %; the
//                             3P0 -> 3P1 entry at 100 K differs by 9 % and
//                             is checked as that difference; VK17 Table 1
//                             and its Fig. 4 (+27 % over Abrahamsson at
//                             100 K) agree with each other, so the 5.07
//                             printed by Lique is the odd one out).
//         C + H  Yan2023    — the relaxation half of Table 1 against its
//                             excitation half through detailed balance with
//                             the paper's energies (eq. 4; within 1 %).
//         O + H2            — Jaquet Table 10(a) against Table 10(b)
//                             (excitation, two digits; within 3 %) and
//                             against the power laws of Glover & Jappsen
//                             2007 Table 6 (within 8 %).
//         C + H2            — Schroder Table 10 against the fits of Glover
//                             & Jappsen 2007 Table 6 (within 7 %).
//         O + e             — Bell Table 2 against the power laws of Glover
//                             & Jappsen 2007 Table 6 (100, 1000 K; 1 %).
//         C + e             — the two fits of Johnson Table 5 at 1000 K
//                             (within 5 %); beta_e against 8.629e-6.
//         O + He            — Monteiro & Flower: the ratio k(0->2) /
//                             k(0->1) quoted on p. 106 (40 at 100 K, 7 at
//                             1000 K) and the "old" curves of Lique et al.
//                             2018 Fig. 2 (within 1 %).
//         C + He            — Staemmler & Flower p. 2350: (a) / (b) at
//                             10 K "almost a factor of 6", and the ratio of
//                             the excitation coefficients 0 -> 2 / 0 -> 1 at
//                             45 K "approximately equal to 1.8" (10 %).
//   [b2] absolute fixtures: 3-10 points per table (ends and middle) typed
//       from the page images of Lique Table 2, Vieira Tables 1-3, Yan Table 1,
//       Jaquet Table 10(a), Schroder Table 10, Bell Table 2, Johnson Table 5,
//       Monteiro Table 2, Staemmler Table 4(a), independent of the arrays.
//       The other nodes are covered only by the ratio tests of [b].  The
//       LAMDA O + H set is checked at all 19 nodes: the fixture rows are the
//       file's numbers, one row per temperature, against the three arrays.
//   [c] temperature edges: below a table the first value is held (electrons:
//       Upsilon, so k T^1/2 is held); above it the last interval continues
//       as a power law; continuity at every tabulated point; every function
//       finite and positive from 1 K to 1e5 K.
//   [d] detailed balance: with a single collision partner at nH = 1e14 the
//       level populations of oi_cool_fs / ci_cool_fs reach LTE (1e-6), so the
//       excitation enters with (g_u / g_l) exp(-dE / T) for every partner.
//   [e] low-density limit: with a single partner at nH = 0.1 (O I) or 1e-3
//       (C I), Ld equals sum_u y k(0 -> u) E_u from the coefficient
//       functions (1e-4): each table reaches its transition with its own
//       abundance.  The expectation comes from the same coefficient
//       functions, so [e] checks the wiring, not the table values.
//   [f] he = on with y_He = 0 and the defaults are bit-identical to the
//       default call; every non-default choice changes the result.
//       The rule for H2 (0.5, 0.5, 0.05 times the selected H coefficient) is
//       checked with lique2018 and lique2018_lamda in [d] and [e].
//   [g] the integrator's line cooling at one state (integ::radiative_at): a
//       non-default oi_h changes Lambda_OI and leaves Lambda_CI bit-identical
//       (and conversely for ci_h); lique2018_lamda and lique2018 give different
//       Lambda_OI.  chem_full_step: the same choices reach it (each changes its
//       line; the other line moves only with the step's temperature, so it is
//       not compared there), and a cast value is rejected.  Every model with
//       metal line cooling (Nakauchi2021 and its Minimal form).  Only
//       oi_h and ci_h are passed through (lique2018, lique2018_lamda, yan2023);
//       h2, electron, he are covered by [d]-[f].
//   [h] Integrator::BackwardEulerBDF2 (Nakauchi2021): over dt = 1e3 s, which
//       backward Euler finishes, BDF2 gives the rates of backward Euler bit for
//       bit, for the default, lique2018 and yan2023.  Over dt = 1e12 s, which
//       BDF2 hands over to BDF, lique2018 and yan2023 move Lambda_OI and
//       Lambda_CI from the default by the ratio backward Euler gives (to 1 % of
//       the move), so the BDF steps do not fall back to the default.  Reads
//       data/metal_grain.h5 (run from the source root).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "cooling/cooling_molecular.h"
#include "cooling/fs_collision_coef.h"
#include "model_traits.h"
#include "solve/chemistry.h"

namespace {

using arche::CiHCoef;
using arche::FsCollisionCoef;
using arche::FsElectronCoef;
using arche::FsH2Coef;
using arche::FsHe;
using arche::FsRates;
using arche::OiHCoef;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool bit_eq(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool near(double a, double b, double rel) {
  return std::fabs(a - b) <= rel * std::fabs(b);
}

constexpr double kHcK = arche::fs_data::kHcOverK;  // [cm K]

// ---------------------------------------------------------------------------
// [a]
// ---------------------------------------------------------------------------
void check_names() {
  const FsCollisionCoef d{};
  check(arche::ChemParams{}.fs_coef.oi_h == OiHCoef::Abrahamsson2007 &&
            arche::ChemParams{}.fs_coef.ci_h == CiHCoef::Abrahamsson2007 &&
            arche::ChemParams{}.fs_coef.h2 == FsH2Coef::Rule &&
            arche::ChemParams{}.fs_coef.electron == FsElectronCoef::Proton &&
            arche::ChemParams{}.fs_coef.he == FsHe::Off &&
            arche::fs_collision_coef_is_default(d),
        "ChemParams{}.fs_coef is abrahamsson2007, abrahamsson2007, rule, "
        "proton, off");
  OiHCoef o = OiHCoef::Abrahamsson2007;
  CiHCoef c = CiHCoef::Abrahamsson2007;
  FsH2Coef h = FsH2Coef::Rule;
  FsElectronCoef e = FsElectronCoef::Proton;
  FsHe he = FsHe::Off;
  const bool parsed = arche::parse_fs_choice("LIQUE2018", o) &&
                      o == OiHCoef::Lique2018 &&
                      arche::parse_fs_choice("Lique2018_LAMDA", o) &&
                      o == OiHCoef::Lique2018Lamda &&
                      arche::parse_fs_choice("vieira2017", o) &&
                      o == OiHCoef::Vieira2017 &&
                      arche::parse_fs_choice("Yan2023", c) &&
                      c == CiHCoef::Yan2023 &&
                      arche::parse_fs_choice("quantum", h) &&
                      h == FsH2Coef::Quantum &&
                      arche::parse_fs_choice("quantum", e) &&
                      e == FsElectronCoef::Quantum &&
                      arche::parse_fs_choice("ON", he) && he == FsHe::On;
  check(parsed, "parse_fs_choice accepts the names, case-insensitive");
  OiHCoef o2 = OiHCoef::Lique2018;
  const bool rejected = !arche::parse_fs_choice("lique", o2) &&
                        !arche::parse_fs_choice("", o2) &&
                        !arche::parse_fs_choice("yan2023", o2) &&
                        !arche::parse_fs_choice("lamda", o2) &&
                        o2 == OiHCoef::Lique2018;
  check(rejected,
        "parse_fs_choice rejects unknown names and leaves the output");
  FsCollisionCoef bad{};
  bad.he = static_cast<FsHe>(7);
  check(!arche::fs_collision_coef_valid(bad) &&
            arche::fs_collision_coef_valid(d) &&
            std::string(arche::fs_choice_name(bad.he)) == "invalid",
        "a cast value is invalid");
  check(arche::fs_choice_names<OiHCoef>() ==
                "abrahamsson2007, lique2018, lique2018_lamda, vieira2017" &&
            arche::fs_collision_coef_description(d, false) ==
                "oi_h=abrahamsson2007, ci_h=abrahamsson2007, h2=rule, "
                "electron=proton, he=off",
        "names list and short description");
  FsCollisionCoef lam{};
  lam.oi_h = OiHCoef::Lique2018Lamda;
  check(arche::fs_collision_coef_valid(lam) &&
            !arche::fs_collision_coef_is_default(lam) &&
            arche::fs_collision_coef_description(lam).rfind(
                "oi_h=lique2018_lamda (Lique et al. 2018, MNRAS 474, 2313, "
                "corrected set of the LAMDA file oatom@lique.dat (10-8000 K); "
                "the correction is not published); ci_h=abrahamsson2007 (",
                0) == 0,
        "lique2018_lamda: valid, not the default, described with its source");
}

// ---------------------------------------------------------------------------
// [b] transcription
// ---------------------------------------------------------------------------
void check_transcription() {
  // O + H, Lique 2018: Table 2 against the curve coordinates of Fig. 2
  // (read from the vector figure): 100 K 0.838, 0.759, 1.117 and 200 K 0.959,
  // 1.164, 1.665 (1e-10 cm^3 s^-1; 0 -> 1, 0 -> 2, 1 -> 2).
  {
    const FsRates a = arche::oi_h_table(OiHCoef::Lique2018, 100.0);
    const FsRates b = arche::oi_h_table(OiHCoef::Lique2018, 200.0);
    const bool ok = near(a.k21, 0.838e-10, 0.015) &&
                    near(a.k20, 0.759e-10, 0.015) &&
                    near(a.k10, 1.117e-10, 0.015) &&
                    near(b.k21, 0.959e-10, 0.015) &&
                    near(b.k20, 1.164e-10, 0.015) &&
                    near(b.k10, 1.665e-10, 0.015);
    check(ok, "O+H lique2018: Table 2 = Fig. 2 curves at 100, 200 K (1.5 %)");
  }
  // O + H, LAMDA (the corrected Lique et al. 2018 set) against Table 2 of the
  // paper: 1.32-1.38 times Table 2 at 100-1000 K, all three transitions.
  {
    const double T[] = {100.0, 200.0, 300.0, 500.0, 700.0, 1000.0};
    bool ok = true;
    for (const double t : T) {
      const FsRates c = arche::oi_h_table(OiHCoef::Lique2018Lamda, t);
      const FsRates p = arche::oi_h_table(OiHCoef::Lique2018, t);
      for (const double r : {c.k10 / p.k10, c.k20 / p.k20, c.k21 / p.k21})
        ok = ok && r > 1.32 && r < 1.38;
    }
    check(ok, "O+H lique2018_lamda: 1.32-1.38 times Lique 2018 Table 2, "
              "100-1000 K, three transitions");
  }
  // O + H, Vieira & Krems 2017 converted, against Lique Table 2 "VK17".
  {
    const double T[] = {50.0, 200.0, 300.0, 500.0, 700.0, 1000.0};
    const double v21[] = {4.33, 6.43, 6.85, 7.27, 7.50, 7.76};
    const double v20[] = {0.55, 1.83, 2.61, 3.93, 4.94, 6.11};
    const double v10[] = {1.63, 3.17, 3.98, 5.37, 6.44, 7.66};
    bool ok = true;
    for (int i = 0; i < 6; ++i) {
      const FsRates r = arche::oi_h_table(OiHCoef::Vieira2017, T[i]);
      ok = ok && near(r.k21, v21[i] * 1e-10, 0.02) &&
           near(r.k20, v20[i] * 1e-10, 0.02) &&
           near(r.k10, v10[i] * 1e-10, 0.02);
    }
    const FsRates r100 = arche::oi_h_table(OiHCoef::Vieira2017, 100.0);
    ok = ok && near(r100.k20, 0.99e-10, 0.02) &&
         near(r100.k10, 2.14e-10, 0.02) &&
         near(r100.k21 / 5.07e-10, 1.091, 0.005);
    check(ok,
          "O+H vieira2017: converted Tables 1-3 = Lique 2018 Table 2 VK17 "
          "column (2 %; 3P0->3P1 at 100 K is 1.091 times the printed 5.07)");
  }
  // C + H, Yan & Babb 2023: relaxation vs excitation half.
  {
    const double e1 = 16.417 * kHcK, e2 = 43.413 * kHcK;
    const double T[] = {100.0, 200.0, 500.0, 1000.0, 10000.0};
    const double x01[] = {0.360, 0.425, 0.540, 0.665, 1.579};
    const double x02[] = {0.234, 0.401, 0.656, 0.888, 2.242};
    const double x12[] = {0.319, 0.465, 0.693, 0.917, 2.320};
    bool ok = true;
    for (int i = 0; i < 5; ++i) {
      const FsRates r = arche::ci_h_yan2023(T[i]);
      ok = ok &&
           near(3.0 * r.k10 * std::exp(-e1 / T[i]), x01[i] * 1e-9, 0.01) &&
           near(5.0 * r.k20 * std::exp(-e2 / T[i]), x02[i] * 1e-9, 0.01) &&
           near((5.0 / 3.0) * r.k21 * std::exp(-(e2 - e1) / T[i]),
                x12[i] * 1e-9, 0.01);
    }
    check(ok, "C+H yan2023: relaxation = excitation half of Table 1 by "
              "detailed balance (1 %)");
  }
  // O + H2, Jaquet 1992: Table 10(a) vs 10(b) at 400 and 450 K, and Glover
  // & Jappsen 2007 Table 6 power laws (k10, k20) at 100 and 1000 K.
  {
    using namespace arche::fs_data;
    const double e1 = 158.265 * kHcK, e2 = 226.977 * kHcK;
    auto tab = [](const double* T, const double* v, int n, double t) {
      for (int i = 0; i < n; ++i)
        if (T[i] == t) return v[i] * 1e-10;
      return -1.0;
    };
    constexpr int n = static_cast<int>(std::size(kJaquet_T));
    // (b) para 400 K: 2->1 0.80, 2->0 0.33, 1->0 0.034; 450 K: 0.88, 0.37,
    // 0.041.  ortho 400 K: 0.80, 0.34, 0.042; 450 K: 0.89, 0.38, 0.049.
    struct Row {
      const double *k10, *k20, *k21;
      double T, x01, x02, x12;
    };
    const Row rows[] = {
        {kJaquetP_10, kJaquetP_20, kJaquetP_21, 400.0, 0.80, 0.33, 0.034},
        {kJaquetP_10, kJaquetP_20, kJaquetP_21, 450.0, 0.88, 0.37, 0.041},
        {kJaquetO_10, kJaquetO_20, kJaquetO_21, 400.0, 0.80, 0.34, 0.042},
        {kJaquetO_10, kJaquetO_20, kJaquetO_21, 450.0, 0.89, 0.38, 0.049}};
    bool ok = true;
    for (const Row& r : rows) {
      const double k10 = tab(kJaquet_T, r.k10, n, r.T);
      const double k20 = tab(kJaquet_T, r.k20, n, r.T);
      const double k21 = tab(kJaquet_T, r.k21, n, r.T);
      ok = ok && near(0.6 * k10 * std::exp(-e1 / r.T), r.x01 * 1e-10, 0.03) &&
           near(0.2 * k20 * std::exp(-e2 / r.T), r.x02 * 1e-10, 0.03) &&
           near((1.0 / 3.0) * k21 * std::exp(-(e2 - e1) / r.T),
                r.x12 * 1e-10, 0.03);
    }
    check(ok, "O+H2 Jaquet: Table 10(a) = 10(b) by detailed balance, 400 "
              "and 450 K (3 %)");
    bool okg = true;
    for (const double T : {100.0, 1000.0}) {
      const double lp10 = tab(kJaquet_T, kJaquetP_10, n, T);
      const double lp20 = tab(kJaquet_T, kJaquetP_20, n, T);
      const double lo10 = tab(kJaquet_T, kJaquetO_10, n, T);
      const double lo20 = tab(kJaquet_T, kJaquetO_20, n, T);
      okg = okg && near(lp10, 3.46e-11 * std::pow(T, 0.316), 0.08) &&
            near(lp20, 7.07e-11 * std::pow(T, 0.268), 0.08) &&
            near(lo10, 2.7e-11 * std::pow(T, 0.362), 0.08) &&
            near(lo20, 5.49e-11 * std::pow(T, 0.317), 0.08);
    }
    check(okg, "O+H2 Jaquet: = Glover & Jappsen 2007 Table 6 power laws, "
               "100 and 1000 K (8 %)");
  }
  // C + H2, Schroder 1991 vs the Glover & Jappsen 2007 Table 6 fits.
  {
    using namespace arche::fs_data;
    auto gj_o = [](double T) {
      return FsRates{8.7e-11 - 6.6e-11 * std::exp(-T / 218.3) +
                         6.6e-11 * std::exp(-2.0 * T / 218.3),
                     1.2e-10 - 6.1e-11 * std::exp(-T / 387.3),
                     2.9e-10 - 1.9e-10 * std::exp(-T / 348.9)};
    };
    auto gj_p = [](double T) {
      return FsRates{7.9e-11 - 8.7e-11 * std::exp(-T / 126.4) +
                         1.3e-10 * std::exp(-2.0 * T / 126.4),
                     1.1e-10 - 8.6e-11 * std::exp(-T / 223.0) +
                         8.7e-11 * std::exp(-2.0 * T / 223.0),
                     2.7e-10 - 2.6e-10 * std::exp(-T / 250.7) +
                         1.8e-10 * std::exp(-2.0 * T / 250.7)};
    };
    static const auto tp = arche::fs_detail::make_ln_table(
        kSchroder_T, kSchroderP_10, kSchroderP_20, kSchroderP_21, 1e-10);
    static const auto to = arche::fs_detail::make_ln_table(
        kSchroder_T, kSchroderO_10, kSchroderO_20, kSchroderO_21, 1e-10);
    bool ok = true;
    for (const double T : {50.0, 100.0, 500.0, 1000.0}) {
      const FsRates p = arche::fs_detail::eval_ln_table(tp, std::log(T));
      const FsRates o = arche::fs_detail::eval_ln_table(to, std::log(T));
      const FsRates gp = gj_p(T), go = gj_o(T);
      ok = ok && near(p.k10, gp.k10, 0.07) && near(p.k20, gp.k20, 0.07) &&
           near(p.k21, gp.k21, 0.07) && near(o.k10, go.k10, 0.07) &&
           near(o.k20, go.k20, 0.07) && near(o.k21, go.k21, 0.07);
    }
    check(ok, "C+H2 Schroder: = Glover & Jappsen 2007 Table 6 fits, 50-1000 "
              "K (7 %)");
  }
  // O + e, Bell 1998 vs the Glover & Jappsen 2007 power laws.
  {
    bool ok = true;
    for (const double T : {100.0, 1000.0}) {
      const FsRates r = arche::oi_e_quantum(T);
      ok = ok && near(r.k10, 5.12e-10 * std::pow(T, -0.075), 0.01) &&
           near(r.k20, 4.86e-10 * std::pow(T, -0.026), 0.01) &&
           near(r.k21, 1.08e-14 * std::pow(T, 0.926), 0.01);
    }
    check(ok, "O+e Bell: = Glover & Jappsen 2007 Table 6 power laws, 100 "
              "and 1000 K (1 %)");
  }
  // C + e, Johnson 1987: the two fits meet at 1000 K; beta_e.
  {
    using namespace arche::fs_data;
    const double X = std::log(1000.0);
    bool ok = true;
    for (int t = 0; t < 3; ++t) {
      double lo = 0.0, hi = 0.0;
      for (int k = 4; k >= 0; --k) {
        lo = lo * X + kJohnson_lo[t][k];
        hi = hi * X + kJohnson_hi[t][k];
      }
      ok = ok && near(std::exp(hi), std::exp(lo), 0.05);
    }
    check(ok, "C+e Johnson: the 7.5-1000 K and 1000-10000 K fits agree at "
              "1000 K (5 %)");
    check(near(arche::fs_detail::electron_beta(), 8.629e-6, 1e-4),
          "beta_e from the constants = 8.629e-6 cm^3 s^-1 K^1/2 (1e-4)");
  }
  // O + He, Monteiro & Flower 1987.
  {
    const FsRates a = arche::oi_he(100.0), b = arche::oi_he(1000.0);
    const bool ratio = near(a.k20 / a.k21, 40.0, 0.02) &&
                       near(b.k20 / b.k21, 7.0, 0.03);
    // Lique 2018 Fig. 2, dashed (MF87) curves: 100 K 1.449e-12, 5.782e-11,
    // 3.801e-11; 1000 K 3.860e-11, 2.770e-10, 1.880e-10.
    const bool fig = near(a.k21, 1.449e-12, 0.01) &&
                     near(a.k20, 5.782e-11, 0.01) &&
                     near(a.k10, 3.801e-11, 0.01) &&
                     near(b.k21, 3.860e-11, 0.01) &&
                     near(b.k20, 2.770e-10, 0.01) &&
                     near(b.k10, 1.880e-10, 0.01);
    check(ratio, "O+He MF87: k(0->2)/k(0->1) = 40 at 100 K, 7 at 1000 K "
                 "(p. 106)");
    check(fig, "O+He MF87: = Lique 2018 Fig. 2 MF87 curves, 100 and 1000 K "
               "(1 %)");
  }
  // C + He, Staemmler & Flower 1991.
  {
    const FsRates a = arche::ci_he(10.0);
    const bool six = near(a.k10 / 0.143e-11, 6.0, 0.03);
    const double e1 = 16.4 * kHcK, e2 = 43.4 * kHcK, T = 45.0;
    const FsRates r = arche::ci_he(T);
    const double x02 = 5.0 * r.k20 * std::exp(-e2 / T);
    const double x01 = 3.0 * r.k10 * std::exp(-e1 / T);
    check(six && near(x02 / x01, 1.8, 0.10),
          "C+He Staemmler: (a)/(b) at 10 K ~ 6, excitation 0->2 / 0->1 at "
          "45 K ~ 1.8 (p. 2350)");
  }
}

// ---------------------------------------------------------------------------
// [b2] absolute fixtures.  Every number below was typed from the page image
// of the cited table (not from the production arrays and not from a text
// extraction: the text layer of Staemmler & Flower Table 4(a) reads 4.31
// where the page prints 4.37 for 2 -> 0 at 60 K).  Points: both ends and the
// middle of each table; a table is NOT checked at every node.  Tolerance 1e-6
// for direct entries (exact at a node), 1e-4 where detailed balance or beta_e
// is applied.
// ---------------------------------------------------------------------------
struct Abs3 {
  double T, a, b, c;  // temperature [K], k10, k20, k21 (or the paper's order)
};

bool rates_near(const FsRates& r, double k10, double k20, double k21,
                double rel) {
  return near(r.k10, k10, rel) && near(r.k20, k20, rel) &&
         near(r.k21, k21, rel);
}

void check_absolute_fixtures() {
  // Lique et al. 2018 Table 2 "This work", all seven rows (1e-10 cm^3 s^-1);
  // columns j=1->2 (k10), j=0->2 (k20), j=0->1 (k21).
  {
    const Abs3 rows[] = {{50, 0.86, 0.57, 0.81},  {100, 1.11, 0.76, 0.83},
                         {200, 1.66, 1.16, 0.96}, {300, 2.14, 1.54, 1.13},
                         {500, 2.87, 2.17, 1.52}, {700, 3.42, 2.64, 1.90},
                         {1000, 4.00, 3.14, 2.43}};
    bool ok = true;
    for (const Abs3& r : rows)
      ok = ok && rates_near(arche::oi_h_table(OiHCoef::Lique2018, r.T),
                            r.a * 1e-10, r.b * 1e-10, r.c * 1e-10, 1e-6);
    check(ok, "abs O+H lique2018: Table 2 'This work', 50-1000 K (7 rows)");
  }
  // LAMDA oatom@lique.dat, O + H block, all 19 temperatures (cm^3 s^-1):
  // transition 1 (2 -> 1, k10), 2 (3 -> 1, k20), 3 (3 -> 2, k21).
  {
    const Abs3 rows[] = {
        {10.000, 7.0204e-11, 7.3118e-11, 1.2258e-10},
        {20.000, 8.2028e-11, 6.9519e-11, 1.1282e-10},
        {30.000, 9.0584e-11, 7.1053e-11, 1.1049e-10},
        {40.000, 9.8459e-11, 7.4232e-11, 1.1007e-10},
        {60.000, 1.1421e-10, 8.2569e-11, 1.1069e-10},
        {80.000, 1.3039e-10, 9.2191e-11, 1.1194e-10},
        {110.00, 1.5488e-10, 1.0783e-10, 1.1472e-10},
        {160.00, 1.9425e-10, 1.3515e-10, 1.2189e-10},
        {220.00, 2.3747e-10, 1.6763e-10, 1.3383e-10},
        {320.00, 2.9974e-10, 2.1768e-10, 1.5806e-10},
        {450.00, 3.6597e-10, 2.7340e-10, 1.9211e-10},
        {630.00, 4.3801e-10, 3.3530e-10, 2.3911e-10},
        {890.00, 5.1576e-10, 4.0291e-10, 3.0442e-10},
        {1260.0, 5.9551e-10, 4.7408e-10, 3.9226e-10},
        {1780.0, 6.7682e-10, 5.5063e-10, 5.0606e-10},
        {2510.0, 7.6338e-10, 6.3692e-10, 6.4819e-10},
        {3550.0, 8.6209e-10, 7.3695e-10, 8.2175e-10},
        {5010.0, 9.7867e-10, 8.4933e-10, 1.0238e-09},
        {8000.0, 1.1762e-09, 1.0160e-09, 1.3390e-09}};
    bool ok = std::size(rows) == std::size(arche::fs_data::kLamdaH_T);
    for (const Abs3& r : rows)
      ok = ok && rates_near(arche::oi_h_table(OiHCoef::Lique2018Lamda, r.T),
                            r.a, r.b, r.c, 1e-12);
    check(ok, "abs O+H lique2018_lamda: LAMDA O + H block, all 19 nodes "
              "10-8000 K");
  }
  // Vieira & Krems 2017 Tables 1-3 "This Work" (EXCITATION, 1e-11): Table 3
  // 2->1 (0->1), Table 2 2->0 (0->2), Table 1 1->0 (1->2); converted with
  // hc/k = 1.438777 K cm, 158 and 227 cm^-1, g = 5, 3, 1.
  {
    struct V { double T, e01, e02, e12; };
    const V rows[] = {{50, 0.103, 0.0016, 2.00},  {100, 1.32, 0.0755, 6.83},
                      {500, 20.44, 4.09, 19.89},  {1000, 36.61, 8.82, 23.42}};
    bool ok = true;
    for (const V& v : rows) {
      const double u1 = 158.0 * 1.438777, u2 = 227.0 * 1.438777;
      const double d10 = v.e01 * 1e-11 * (5.0 / 3.0) * std::exp(u1 / v.T);
      const double d20 = v.e02 * 1e-11 * 5.0 * std::exp(u2 / v.T);
      const double d21 = v.e12 * 1e-11 * 3.0 * std::exp((u2 - u1) / v.T);
      ok = ok && rates_near(arche::oi_h_table(OiHCoef::Vieira2017, v.T), d10,
                            d20, d21, 1e-4);
    }
    check(ok, "abs O+H vieira2017: Tables 1-3 excitation at 50, 100, 500, "
              "1000 K, converted to de-excitation");
  }
  // Yan & Babb 2023 Table 1, relaxation half (1e-9 cm^3 s^-1): j=1->0 (k10),
  // 2->0 (k20), 2->1 (k21).
  {
    const Abs3 rows[] = {{10, 0.199, 0.086, 0.252},   {100, 0.152, 0.088, 0.283},
                         {1000, 0.227, 0.189, 0.572}, {10000, 0.527, 0.451, 1.397}};
    bool ok = true;
    for (const Abs3& r : rows)
      ok = ok && rates_near(arche::ci_h_yan2023(r.T), r.a * 1e-9, r.b * 1e-9,
                            r.c * 1e-9, 1e-6);
    check(ok, "abs C+H yan2023: Table 1 relaxation at 10, 100, 1000, 10000 K");
  }
  // Jaquet et al. 1992 Table 10(a) (1e-10): para (1->2, 0->2, 0->1) then
  // ortho; the function mixes 0.75 ortho + 0.25 para.
  {
    struct J { double T, p[3], o[3]; };
    const J rows[] = {{20, {0.89, 1.11, 0.004}, {0.80, 0.94, 0.009}},
                      {40, {1.04, 1.90, 0.008}, {0.95, 1.77, 0.017}},
                      {400, {2.37, 3.68, 0.131}, {2.37, 3.80, 0.159}},
                      {1000, {3.08, 4.56, 0.357}, {3.32, 5.02, 0.433}},
                      {1500, {3.48, 5.02, 0.480}, {3.82, 5.59, 0.584}}};
    bool ok = true;
    for (const J& j : rows) {
      auto m = [&](int i) { return (0.75 * j.o[i] + 0.25 * j.p[i]) * 1e-10; };
      ok = ok && rates_near(arche::oi_h2_quantum(j.T), m(0), m(1), m(2), 1e-6);
    }
    check(ok, "abs O+H2 Jaquet: Table 10(a) at 20, 40, 400, 1000, 1500 K "
              "(ortho:para = 3)");
  }
  // Schroder et al. 1991 Table 10 (1e-10): para 1->0, 2->0, 2->1; ortho the
  // same.
  {
    struct S { double T, p[3], o[3]; };
    const S rows[] = {{10, {0.96, 0.96, 1.75}, {0.73, 0.52, 0.92}},
                      {100, {0.67, 0.86, 1.75}, {0.71, 0.69, 1.48}},
                      {600, {0.78, 1.00, 2.43}, {0.83, 1.04, 2.58}},
                      {1200, {0.80, 1.03, 2.60}, {0.85, 1.11, 2.83}}};
    bool ok = true;
    for (const S& s : rows) {
      auto m = [&](int i) { return (0.75 * s.o[i] + 0.25 * s.p[i]) * 1e-10; };
      ok = ok && rates_near(arche::ci_h2_quantum(s.T), m(0), m(1), m(2), 1e-6);
    }
    check(ok, "abs C+H2 Schroder: Table 10 at 10, 100, 600, 1200 K "
              "(ortho:para = 3)");
  }
  // Bell et al. 1998 Table 2 column P, effective collision strengths:
  // 3P2-3P1 (g_u = 3), 3P2-3P0 (1), 3P1-3P0 (1); k = beta_e T^-1/2 Y / g_u.
  {
    const Abs3 rows[] = {{50, 8.34e-4, 3.23e-4, 2.74e-7},
                         {500, 2.58e-3, 1.12e-3, 1.05e-5},
                         {3000, 5.92e-3, 2.64e-3, 6.98e-5}};
    bool ok = true;
    for (const Abs3& r : rows) {
      const double f = 8.6291e-6 / std::sqrt(r.T);
      ok = ok && rates_near(arche::oi_e_quantum(r.T), f * r.a / 3.0, f * r.b,
                            f * r.c, 2e-4);
    }
    check(ok, "abs O+e Bell: Table 2 P column at 50, 500, 3000 K");
  }
  // Johnson et al. 1987 Table 5 coefficients (typed again here), eq. (2):
  // ln Y = sum a_n (ln T)^n; 7.5-1000 K and 1000-10000 K.
  {
    const double lo[3][5] = {
        {-9.25141, -0.773782, 0.361184, -0.0150892, -6.56325e-4},
        {-7.69735, -1.30743, 0.697638, -0.111338, 7.05277e-3},
        {-7.43870, -0.574430, 0.358264, -0.0418166, 2.35272e-3}};
    const double hi[3][5] = {
        {444.600, -227.913, 42.5952, -3.47620, 0.105085},
        {350.609, -187.474, 36.1803, -3.03283, 0.0938138},
        {386.186, -202.192, 38.5049, -3.19268, 0.0978573}};
    const double gu[3] = {3.0, 5.0, 5.0};
    bool ok = true;
    for (const double T : {7.5, 100.0, 1000.0, 5000.0, 10000.0}) {
      double k[3];
      for (int t = 0; t < 3; ++t) {
        const double* a = (T <= 1000.0) ? lo[t] : hi[t];
        const double X = std::log(T);
        const double Y =
            std::exp(a[0] + X * (a[1] + X * (a[2] + X * (a[3] + X * a[4]))));
        k[t] = 8.6291e-6 / std::sqrt(T) * Y / gu[t];
      }
      ok = ok && rates_near(arche::ci_e_quantum(T), k[0], k[1], k[2], 2e-4);
    }
    check(ok, "abs C+e Johnson: Table 5 fits at 7.5, 100, 1000, 5000, "
              "10000 K");
  }
  // Monteiro & Flower 1987 Table 2 (cm^3 s^-1): 0->1 (k21), 0->2 (k20), 1->2
  // (k10).
  {
    const Abs3 rows[] = {{100, 0.380e-10, 0.578e-10, 0.144e-11},
                         {500, 0.117e-9, 0.185e-9, 0.171e-10},
                         {1000, 0.188e-9, 0.277e-9, 0.386e-10}};
    bool ok = true;
    for (const Abs3& r : rows)
      ok = ok && rates_near(arche::oi_he(r.T), r.a, r.b, r.c, 1e-6);
    check(ok, "abs O+He MF87: Table 2 at 100, 500, 1000 K");
  }
  // Staemmler & Flower 1991 Table 4(a), page image (1e-11): 1->0, 2->0, 2->1.
  {
    const Abs3 rows[] = {{10, 0.849, 4.05, 7.15}, {60, 1.65, 4.37, 7.92},
                         {100, 1.74, 4.42, 8.29}, {150, 1.86, 4.53, 8.83}};
    bool ok = true;
    for (const Abs3& r : rows)
      ok = ok && rates_near(arche::ci_he(r.T), r.a * 1e-11, r.b * 1e-11,
                            r.c * 1e-11, 1e-6);
    check(ok, "abs C+He Staemmler: Table 4(a) at 10, 60, 100, 150 K "
              "(2->0 at 60 K is 4.37 on the page)");
  }
}

// ---------------------------------------------------------------------------
// [c] temperature edges
// ---------------------------------------------------------------------------
using RateFn = std::function<FsRates(double)>;

struct NamedFn {
  const char* name;
  RateFn f;
  double Tmin, Tprev, Tmax;  // first, second-to-last and last table point [K]
  bool electron;             // Upsilon held below Tmin
};

// One spin table of H2 (the quantum functions mix ortho and para after the
// interpolation, so their edges are checked per spin).
template <std::size_t N>
RateFn spin(const double (&T)[N], const double (&a)[N], const double (&b)[N],
            const double (&c)[N]) {
  const auto t = arche::fs_detail::make_ln_table(T, a, b, c, 1e-10);
  return [t](double x) {
    return arche::fs_detail::eval_ln_table(t, std::log(x));
  };
}

std::vector<NamedFn> table_functions() {
  using namespace arche::fs_data;
  return {
      {"O+H lique2018",
       [](double T) { return arche::oi_h_table(OiHCoef::Lique2018, T); }, 10.0,
       700.0, 1000.0, false},
      {"O+H lique2018_lamda",
       [](double T) { return arche::oi_h_table(OiHCoef::Lique2018Lamda, T); },
       10.0, 5010.0, 8000.0, false},
      {"O+H vieira2017",
       [](double T) { return arche::oi_h_table(OiHCoef::Vieira2017, T); },
       50.0, 900.0, 1000.0, false},
      {"C+H yan2023", arche::ci_h_yan2023, 10.0, 7000.0, 10000.0, false},
      {"O+H2 para (Jaquet)", spin(kJaquet_T, kJaquetP_10, kJaquetP_20,
                                  kJaquetP_21), 20.0, 1400.0, 1500.0, false},
      {"O+H2 ortho (Jaquet)", spin(kJaquet_T, kJaquetO_10, kJaquetO_20,
                                   kJaquetO_21), 20.0, 1400.0, 1500.0, false},
      {"C+H2 para (Schroder)", spin(kSchroder_T, kSchroderP_10,
                                    kSchroderP_20, kSchroderP_21),
       10.0, 1100.0, 1200.0, false},
      {"C+H2 ortho (Schroder)", spin(kSchroder_T, kSchroderO_10,
                                     kSchroderO_20, kSchroderO_21),
       10.0, 1100.0, 1200.0, false},
      {"O+e quantum", arche::oi_e_quantum, 50.0, 2000.0, 3000.0, true},
      {"O+He", arche::oi_he, 10.0, 900.0, 1000.0, false},
      {"C+He", arche::ci_he, 10.0, 120.0, 150.0, false}};
}

void check_edges() {
  for (const NamedFn& n : table_functions()) {
    const FsRates lo = n.f(n.Tmin), lo2 = n.f(0.5 * n.Tmin);
    bool below;
    if (n.electron) {
      const double s = std::sqrt(0.5);  // k ~ T^-1/2 at fixed Upsilon
      below = near(lo2.k10 * s, lo.k10, 1e-12) &&
              near(lo2.k20 * s, lo.k20, 1e-12) &&
              near(lo2.k21 * s, lo.k21, 1e-12);
    } else {
      below = bit_eq(lo.k10, lo2.k10) && bit_eq(lo.k20, lo2.k20) &&
              bit_eq(lo.k21, lo2.k21);
    }
    // Above: k(2 Tmax) = k(Tmax) (k(Tmax) / k(Tprev))^(ln 2 / ln(Tmax/Tprev))
    // for the heavy partners (Upsilon for electrons: k T^1/2).
    const FsRates a = n.f(n.Tmax), b = n.f(n.Tprev), c = n.f(2.0 * n.Tmax);
    const double ex = std::log(2.0) / std::log(n.Tmax / n.Tprev);
    auto up = [&](double ka, double kb, double kc) {
      const double s = n.electron ? std::sqrt(2.0) : 1.0;
      const double sb = n.electron ? std::sqrt(n.Tprev / n.Tmax) : 1.0;
      return near(kc * s, ka * std::pow(ka / (kb * sb), ex), 1e-10);
    };
    const bool above = up(a.k10, b.k10, c.k10) && up(a.k20, b.k20, c.k20) &&
                       up(a.k21, b.k21, c.k21);
    bool fin = true, cont = true;
    for (double lt = 0.0; lt <= 5.0; lt += 0.01) {
      const FsRates r = n.f(std::pow(10.0, lt));
      fin = fin && std::isfinite(r.k10) && std::isfinite(r.k20) &&
            std::isfinite(r.k21) && r.k10 > 0.0 && r.k20 > 0.0 && r.k21 > 0.0;
    }
    // continuity at the table ends (interpolation hits the nodes)
    for (const double T : {n.Tmin, n.Tmax}) {
      const FsRates m = n.f(T * (1.0 - 1e-9)), p = n.f(T * (1.0 + 1e-9));
      cont = cont && near(m.k10, p.k10, 1e-7) && near(m.k20, p.k20, 1e-7) &&
             near(m.k21, p.k21, 1e-7);
    }
    check(below && above && fin && cont,
          std::string(n.name) +
              ": held below, power law above, continuous at the ends, "
              "finite and positive 1-1e5 K");
  }
  // H2 quantum = 0.75 ortho + 0.25 para of the interpolated spin tables.
  {
    using namespace arche::fs_data;
    const RateFn op = spin(kJaquet_T, kJaquetP_10, kJaquetP_20, kJaquetP_21);
    const RateFn oo = spin(kJaquet_T, kJaquetO_10, kJaquetO_20, kJaquetO_21);
    const RateFn cp =
        spin(kSchroder_T, kSchroderP_10, kSchroderP_20, kSchroderP_21);
    const RateFn co =
        spin(kSchroder_T, kSchroderO_10, kSchroderO_20, kSchroderO_21);
    bool ok = true;
    for (const double T : {5.0, 37.0, 333.0, 2500.0}) {
      const FsRates o = arche::oi_h2_quantum(T), c = arche::ci_h2_quantum(T);
      const FsRates o1 = oo(T), o0 = op(T), c1 = co(T), c0 = cp(T);
      ok = ok && near(o.k10, 0.75 * o1.k10 + 0.25 * o0.k10, 1e-14) &&
           near(o.k21, 0.75 * o1.k21 + 0.25 * o0.k21, 1e-14) &&
           near(c.k10, 0.75 * c1.k10 + 0.25 * c0.k10, 1e-14) &&
           near(c.k20, 0.75 * c1.k20 + 0.25 * c0.k20, 1e-14);
    }
    check(ok, "H2 quantum = 0.75 ortho + 0.25 para (O and C)");
  }
  // C + e: Upsilon clamped to [7.5, 10000] K.
  {
    const FsRates a = arche::ci_e_quantum(7.5), b = arche::ci_e_quantum(3.0);
    const FsRates c = arche::ci_e_quantum(1e4), d = arche::ci_e_quantum(4e4);
    const double s1 = std::sqrt(3.0 / 7.5), s2 = std::sqrt(4.0);
    bool fin = true;
    for (double lt = 0.0; lt <= 5.0; lt += 0.01) {
      const FsRates r = arche::ci_e_quantum(std::pow(10.0, lt));
      fin = fin && std::isfinite(r.k10) && r.k10 > 0.0 &&
            std::isfinite(r.k20) && r.k20 > 0.0 && std::isfinite(r.k21) &&
            r.k21 > 0.0;
    }
    check(near(b.k10 * s1, a.k10, 1e-12) && near(b.k21 * s1, a.k21, 1e-12) &&
              near(d.k10 * s2, c.k10, 1e-12) &&
              near(d.k20 * s2, c.k20, 1e-12) && fin,
          "C+e quantum: Upsilon held outside 7.5-10000 K, finite and positive");
  }
  // table nodes are reproduced exactly (Lique 50 K, Yan 10000 K)
  {
    const FsRates l = arche::oi_h_table(OiHCoef::Lique2018, 50.0);
    const FsRates y = arche::ci_h_yan2023(10000.0);
    check(near(l.k10, 0.86e-10, 1e-12) && near(l.k20, 0.57e-10, 1e-12) &&
              near(l.k21, 0.81e-10, 1e-12) && near(y.k10, 0.527e-9, 1e-12) &&
              near(y.k21, 1.397e-9, 1e-12),
          "table nodes reproduced (Lique 50 K, Yan 10000 K)");
  }
}

// ---------------------------------------------------------------------------
// [d] [e] through oi_cool_fs / ci_cool_fs
// ---------------------------------------------------------------------------
struct Atom {
  const char* name;
  double g[3];
  double E[3];  // level energies [K] as in the cooling functions
  double A10, A20, A21;
  bool oxygen;
};
const Atom kO{"O I", {5.0, 3.0, 1.0}, {0.0, 230.0, 328.0}, 9.0e-5, 1.0e-10,
              1.7e-5, true};
const Atom kC{"C I", {1.0, 3.0, 5.0}, {0.0, 24.0, 63.0}, 7.9e-8, 2.0e-14,
              2.7e-7, false};

struct Partner {
  double y_e = 0.0, y_H = 0.0, y_H2 = 0.0, y_He = 0.0;
};

double cool(const Atom& a, double nH, double T, const Partner& p,
            const FsCollisionCoef& fc) {
  double esc[3] = {1.0, 1.0, 1.0};
  constexpr double T_rad = 0.1;  // Q_bg = 0: no background field
  return a.oxygen ? arche::oi_cool_fs(nH, T, p.y_e, p.y_H, p.y_H2, 0.0, 0.0,
                                      T_rad, esc, p.y_He, fc)
                  : arche::ci_cool_fs(nH, T, p.y_e, p.y_H, p.y_H2, 0.0, 0.0,
                                      T_rad, esc, p.y_He, fc);
}

struct Case {
  const char* name;
  Partner p;
  FsCollisionCoef fc;
  std::function<FsRates(double)> k_O, k_C;  // de-excitation of the partner
};

std::vector<Case> cases() {
  std::vector<Case> v;
  FsCollisionCoef f{};
  f.oi_h = OiHCoef::Lique2018;
  f.ci_h = CiHCoef::Yan2023;
  v.push_back({"H (lique2018 / yan2023)", {0, 1.0, 0, 0}, f,
               [](double T) {
                 return arche::oi_h_table(OiHCoef::Lique2018, T);
               },
               arche::ci_h_yan2023});
  f = FsCollisionCoef{};
  f.oi_h = OiHCoef::Lique2018Lamda;
  v.push_back({"H (lique2018_lamda)", {0, 1.0, 0, 0}, f,
               [](double T) {
                 return arche::oi_h_table(OiHCoef::Lique2018Lamda, T);
               },
               nullptr});
  // rule: H2 = 0.5, 0.5, 0.05 times the selected H coefficient.
  for (const OiHCoef o : {OiHCoef::Lique2018, OiHCoef::Lique2018Lamda}) {
    f = FsCollisionCoef{};
    f.oi_h = o;
    v.push_back({o == OiHCoef::Lique2018 ? "H2 (rule, lique2018)"
                                         : "H2 (rule, lique2018_lamda)",
                 {0, 0, 0.5, 0}, f,
                 [o](double T) {
                   const FsRates h = arche::oi_h_table(o, T);
                   return FsRates{0.5 * h.k10, 0.5 * h.k20, 0.05 * h.k21};
                 },
                 nullptr});
  }
  f = FsCollisionCoef{};
  f.oi_h = OiHCoef::Vieira2017;
  v.push_back({"H (vieira2017)", {0, 1.0, 0, 0}, f,
               [](double T) {
                 return arche::oi_h_table(OiHCoef::Vieira2017, T);
               },
               nullptr});
  f = FsCollisionCoef{};
  f.h2 = FsH2Coef::Quantum;
  v.push_back({"H2 (quantum)", {0, 0, 0.5, 0}, f, arche::oi_h2_quantum,
               arche::ci_h2_quantum});
  f = FsCollisionCoef{};
  f.electron = FsElectronCoef::Quantum;
  v.push_back({"e (quantum)", {1e-2, 0, 0, 0}, f, arche::oi_e_quantum,
               arche::ci_e_quantum});
  f = FsCollisionCoef{};
  f.he = FsHe::On;
  v.push_back({"He (on)", {0, 0, 0, 0.0833}, f, arche::oi_he, arche::ci_he});
  return v;
}

double y_of(const Partner& p) { return p.y_e + p.y_H + p.y_H2 + p.y_He; }

void check_lte_and_low_density() {
  for (const Atom* a : {&kO, &kC}) {
    for (const Case& c : cases()) {
      const auto& kf = a->oxygen ? c.k_O : c.k_C;
      if (!kf) continue;
      bool lte = true, low = true;
      for (const double T : {30.0, 300.0, 3000.0}) {
        // [d] LTE at nH = 1e14 (C/A > 1e7 for every transition)
        const double nH = 1e14;
        double Zp = 0.0, Llte = 0.0;
        for (int u = 0; u < 3; ++u) Zp += a->g[u] * std::exp(-a->E[u] / T);
        const double f1 = a->g[1] * std::exp(-a->E[1] / T) / Zp;
        const double f2 = a->g[2] * std::exp(-a->E[2] / T) / Zp;
        const double kB = arche::phys::k_B;
        Llte = kB * (a->E[1] * a->A10 * f1 + a->E[2] * a->A20 * f2 +
                     (a->E[2] - a->E[1]) * a->A21 * f2);
        const double L = cool(*a, nH, T, c.p, c.fc) * nH;
        lte = lte && near(L, Llte, 1e-6);
        // [e] low density: every excitation is radiated.
        // C/A < 1e-6 (O I at nH = 0.1, C I at 1e-3: A10 = 7.9e-8 s^-1).
        // Lower densities lose digits in the closed form of the 3-level
        // populations (O I at 30 K and 1e-5 cm^-3: 9 %).
        const double nl = a->oxygen ? 0.1 : 1e-3;
        const FsRates k = kf(T);
        const double y = y_of(c.p);
        const double x01 = (a->g[1] / a->g[0]) * k.k10 * std::exp(-a->E[1] / T);
        const double x02 = (a->g[2] / a->g[0]) * k.k20 * std::exp(-a->E[2] / T);
        const double Lexp = kB * y * (x01 * a->E[1] + x02 * a->E[2]);
        const double Ll = cool(*a, nl, T, c.p, c.fc);
        low = low && near(Ll, Lexp, 1e-4);
      }
      check(lte, std::string(a->name) + " " + c.name +
                     ": LTE populations at nH = 1e14 (1e-6), 30-3000 K");
      check(low, std::string(a->name) + " " + c.name +
                     ": low-density Ld = y sum k(0->u) E_u (1e-4), 30-3000 K");
    }
  }
}

// ---------------------------------------------------------------------------
// [f]
// ---------------------------------------------------------------------------
void check_default_identity() {
  const Partner p{1e-4, 0.6, 0.2, 0.0};
  FsCollisionCoef he{};
  he.he = FsHe::On;
  bool same = true, changed = true;
  for (const Atom* a : {&kO, &kC}) {
    for (const double nH : {1.0, 1e4, 1e8}) {
      for (const double T : {20.0, 200.0, 2000.0}) {
        double e0[3] = {1.0, 1.0, 1.0}, e1[3] = {1.0, 1.0, 1.0};
        const double d0 =
            a->oxygen
                ? arche::oi_cool_fs(nH, T, p.y_e, p.y_H, p.y_H2, 1e-3, 1e18,
                                    2.725, e0)
                : arche::ci_cool_fs(nH, T, p.y_e, p.y_H, p.y_H2, 1e-3, 1e18,
                                    2.725, e0);
        const double d1 =
            a->oxygen
                ? arche::oi_cool_fs(nH, T, p.y_e, p.y_H, p.y_H2, 1e-3, 1e18,
                                    2.725, e1, 0.0, he)
                : arche::ci_cool_fs(nH, T, p.y_e, p.y_H, p.y_H2, 1e-3, 1e18,
                                    2.725, e1, 0.0, he);
        same = same && bit_eq(d0, d1);
        Partner q = p;
        q.y_He = 0.0833;
        for (const Case& c : cases()) {
          if (!a->oxygen && !c.k_C) continue;  // O-only choices
          FsCollisionCoef f = c.fc;
          double e2[3] = {1.0, 1.0, 1.0};
          const double d2 =
              a->oxygen ? arche::oi_cool_fs(nH, T, q.y_e, q.y_H, q.y_H2, 1e-3,
                                            1e18, 2.725, e2, q.y_He, f)
                        : arche::ci_cool_fs(nH, T, q.y_e, q.y_H, q.y_H2, 1e-3,
                                            1e18, 2.725, e2, q.y_He, f);
          if (nH < 1e8) changed = changed && !bit_eq(d2, d0);
        }
      }
    }
  }
  check(same, "he = on with y_He = 0 is bit-identical to the default call");
  check(changed, "every non-default choice changes Ld below nH = 1e8");
}

// ---------------------------------------------------------------------------
// [g]
// ---------------------------------------------------------------------------
constexpr double kKernelNH = 1.0e3;    // [cm^-3]
constexpr double kKernelT = 150.0;     // [K]
constexpr double kKernelColumn = 1e-3;  // [g cm^-2], optically thin

template <class Model, class Table>
arche::ChemFullRates run_kernel(
    const Table& tbl, const FsCollisionCoef& fc, double dt = 1.0e3,
    arche::Integrator integ = arche::Integrator::BackwardEuler) {
  using Sp = typename Model::Sp;
  auto cell = std::make_unique<arche::ChemCell<Model>>();
  cell->state.nH = kKernelNH;
  cell->state.T_K = kKernelT;
  cell->state.mu = 1.27;
  cell->state.y[Sp::H] = 0.99;
  cell->state.y[Sp::H2] = 5e-3;
  cell->state.y[Sp::e] = 1e-4;
  cell->state.y[Sp::Hp] = 1e-4;
  cell->state.y[Sp::He] = 0.0833;
  cell->state.y[Sp::C] = 1e-7;
  cell->state.y[Sp::O] = 3e-7;
  arche::ChemParams p{};
  p.T_rad = 2.725;
  p.T_gr_K = 20.0;
  p.Z_metal = 1e-3;
  p.fs_coef = fc;
  p.integrator = integ;
  arche::ChemShielding sh{};
  sh.cnt_column = kKernelColumn;
  return arche::chem_full_step<Model>(*cell, dt, p, sh, tbl);
}

// The line cooling of the same state at its temperature.
template <class Model>
arche::integ::Radiative lines_of(const FsCollisionCoef& fc) {
  using Sp = typename Model::Sp;
  std::array<double, Model::N_sp> y{};
  y[Sp::H] = 0.99;
  y[Sp::H2] = 5e-3;
  y[Sp::e] = 1e-4;
  y[Sp::Hp] = 1e-4;
  y[Sp::He] = 0.0833;
  y[Sp::C] = 1e-7;
  y[Sp::O] = 3e-7;
  arche::ChemParams p{};
  p.T_rad = 2.725;
  p.T_gr_K = 20.0;
  p.Z_metal = 1e-3;
  p.fs_coef = fc;
  arche::ChemShielding sh{};
  sh.cnt_column = kKernelColumn;
  arche::integ::EscOf<Model> es{};
  return arche::integ::radiative_at<Model>(y, kKernelNH, kKernelT, p, sh, es);
}

template <class Model, class Table>
void check_kernel(const char* name, const Table& tbl) {
  const arche::ChemFullRates d = run_kernel<Model>(tbl, FsCollisionCoef{});
  FsCollisionCoef fo{};
  fo.oi_h = OiHCoef::Lique2018;
  const arche::ChemFullRates o = run_kernel<Model>(tbl, fo);
  FsCollisionCoef fl{};
  fl.oi_h = OiHCoef::Lique2018Lamda;
  const arche::ChemFullRates l = run_kernel<Model>(tbl, fl);
  FsCollisionCoef fcc{};
  fcc.ci_h = CiHCoef::Yan2023;
  const arche::ChemFullRates c = run_kernel<Model>(tbl, fcc);
  check(!bit_eq(o.Lambda_OI, d.Lambda_OI) && !bit_eq(l.Lambda_OI, d.Lambda_OI) &&
            !bit_eq(l.Lambda_OI, o.Lambda_OI) &&
            !bit_eq(c.Lambda_CI, d.Lambda_CI),
        std::string(name) + ": chem_full_step: oi_h (lique2018, "
                            "lique2018_lamda) changes Lambda_OI, ci_h Lambda_CI");
  const auto rd = lines_of<Model>(FsCollisionCoef{});
  const auto ro = lines_of<Model>(fo);
  const auto rl = lines_of<Model>(fl);
  const auto rc = lines_of<Model>(fcc);
  check(!bit_eq(ro.OI, rd.OI) && bit_eq(ro.CI, rd.CI) && !bit_eq(rl.OI, rd.OI) &&
            !bit_eq(rl.OI, ro.OI) && bit_eq(rl.CI, rd.CI) &&
            !bit_eq(rc.CI, rd.CI) && bit_eq(rc.OI, rd.OI),
        std::string(name) + ": radiative_at: oi_h changes Lambda_OI only, ci_h "
                            "Lambda_CI only (bit-identical)");
  FsCollisionCoef bad{};
  bad.electron = static_cast<FsElectronCoef>(9);
  bool threw = false;
  try {
    run_kernel<Model>(tbl, bad);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  check(threw, std::string(name) + ": chem_full_step rejects a cast value");
}

// ---------------------------------------------------------------------------
// [h]
// ---------------------------------------------------------------------------
constexpr double kBdfDt = 1.0e12;  // [s]: Integrator::BackwardEulerBDF2 hands over

bool same_rates(const arche::ChemFullRates& a, const arche::ChemFullRates& b) {
  return bit_eq(a.Lambda_OI, b.Lambda_OI) && bit_eq(a.Lambda_CI, b.Lambda_CI) &&
         bit_eq(a.Lambda_net, b.Lambda_net);
}

void check_bdf2(const arche::MetalGrainTable& tbl) {
  using Model = arche::Nakauchi2021;
  constexpr auto kBe = arche::Integrator::BackwardEuler;
  constexpr auto kBdf2 = arche::Integrator::BackwardEulerBDF2;
  FsCollisionCoef fo{};
  fo.oi_h = OiHCoef::Lique2018;
  FsCollisionCoef fc{};
  fc.ci_h = CiHCoef::Yan2023;
  const FsCollisionCoef choices[3] = {FsCollisionCoef{}, fo, fc};

  // A call that backward Euler finishes: BDF2 gives the same rates bit for bit,
  // the default included.
  bool short_same = true;
  for (const FsCollisionCoef& f : choices)
    short_same = short_same && same_rates(run_kernel<Model>(tbl, f, 1.0e3, kBe),
                                          run_kernel<Model>(tbl, f, 1.0e3, kBdf2));
  check(short_same, "dt = 1e3 s: BDF2 = backward Euler bit for bit (default, "
                    "lique2018, yan2023)");

  // A call handed over to BDF: the choices reach its steps, with the effect of
  // backward Euler.
  arche::ChemFullRates be[3], bdf[3];
  bool handed = true;
  for (int i = 0; i < 3; ++i) {
    be[i] = run_kernel<Model>(tbl, choices[i], kBdfDt, kBe);
    bdf[i] = run_kernel<Model>(tbl, choices[i], kBdfDt, kBdf2);
    handed = handed && !be[i].solver_failed && !bdf[i].solver_failed &&
             bdf[i].status.bdf_handovers == 1 && bdf[i].status.bdf_steps > 0;
  }
  check(handed, "dt = 1e12 s: every call solved; with BDF2 each was handed over "
                "to BDF");
  const double ro_be = be[1].Lambda_OI / be[0].Lambda_OI;
  const double ro_bdf = bdf[1].Lambda_OI / bdf[0].Lambda_OI;
  const double rc_be = be[2].Lambda_CI / be[0].Lambda_CI;
  const double rc_bdf = bdf[2].Lambda_CI / bdf[0].Lambda_CI;
  char buf[300];
  std::snprintf(buf, sizeof buf,
                "dt = 1e12 s: Lambda_OI(lique2018) / default = %.6f (be), %.6f "
                "(bdf2); Lambda_CI(yan2023) / default = %.6f (be), %.6f (bdf2); "
                "be vs bdf2 < 0.01 x the move",
                ro_be, ro_bdf, rc_be, rc_bdf);
  check(std::abs(ro_bdf - 1.0) > 1e-3 && std::abs(rc_bdf - 1.0) > 1e-3 &&
            std::abs(ro_bdf - ro_be) < 0.01 * std::abs(ro_be - 1.0) &&
            std::abs(rc_bdf - rc_be) < 0.01 * std::abs(rc_be - 1.0),
        buf);
}

}  // namespace

int main() {
  const std::string h5 = "data/metal_grain.h5";
  try {
    std::printf("[a] defaults, names, invalid values\n");
    check_names();
    std::printf("[b] transcription against a second printed number\n");
    check_transcription();
    std::printf("[b2] absolute fixtures typed from the page images\n");
    check_absolute_fixtures();
    std::printf("[c] temperature edges\n");
    check_edges();
    std::printf("[d][e] detailed balance and the low-density limit\n");
    check_lte_and_low_density();
    std::printf("[f] default identity\n");
    check_default_identity();
    std::printf("[g] chem_full_step\n");
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table(h5));
    check_kernel<arche::Nakauchi2021>("Nakauchi2021", *mt);
    {
      const auto mn =
          std::make_unique<arche::metal_grain_minimal::MinimalTable>(
              arche::make_metal_minimal_table(*mt));
      check_kernel<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *mn);
    }
    std::printf("[h] Integrator::BackwardEulerBDF2\n");
    check_bdf2(*mt);
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL",
              g_failures, g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
