// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_balance_option.cc — CTest gate for ChemParams::grain_balance, the
// choice of the energy balance that sets the grain temperature T_gr
// (cnt_cool_metal_consistent_solve, cooling/cooling_grain.h; grtemp_consistent,
// cooling/grain.h).
//
// Notation: kappa = kp_gr(rho, T_gr) [cm^2 g^-1 per unit Z], tau the continuum
// optical depth, tau = (k_gas + Z kappa) x column, beta = min(1, tau^-2), Z the
// grain amount, L(T_gr) the collisional gas-to-grain transfer, e1 = 1 - exp(-tau)
// as the kernel evaluates it (tau - tau^2/2 for tau <= 1e-3), E = 4 sigma kappa Z
// T_gr^4 beta the grain emission.  The depth is an output of the solve; a point
// names the depth it aims at, and the checks use the depth returned.
//
//   [a] default — ChemParams{}.grain_balance is EmitterField (TgasField before
//       the switch).
//   [b] energy identity — where T_gr converges below T_gas without clamping,
//       the grain cooling Lambda_gr satisfies
//         omukai2005: Lambda_gr = 4 sigma Z [n_H L + kappa T_rad^4 (e^-tau -
//                     beta)]
//         tgas_field: Lambda_gr - 4 sigma Z n_H L = 4 sigma kappa Z [T_gas^4
//                     e1 + T_rad^4 (e^-tau - beta)]
//       Points: tau = 1e-4 ... 1 (beta = 1) with T_rad = 2.725 K (z = 0) and
//       30 K, 57 K (about z = 10, 20; the CMB remainder grows as T_rad^4),
//       both balances; tau = 2 and 5 (beta = tau^-2), omukai2005 only, since
//       tgas_field clamps there ([b2]).  The right-hand sides are built here:
//       L (with its coefficient 4.9e-2, which is 1.1e-5 / (4 sigma_SB) = 0.0485
//       of Omukai 2000 eq. 19), e1, rho and the identities are written out;
//       kp_gr, vol_gr, phys::sigma_B and phys::m_p are the kernel's (the
//       identity tests the bookkeeping between the balance and Lambda_gr, not
//       the opacity).
//       Tolerance per point: the solve stops when its bracket is below 1e-12
//       T_gr, so |F(T_gr)| <= |dF/d ln T_gr| x 1e-12 with F the balance (tau
//       following T_gr).  Multiplied by 4 sigma Z this is the error of the
//       identity, A E 1e-12 with A = |dF/d ln T_gr| / (kappa T_gr^4 beta) (finite
//       difference, both balances), i.e. a relative error estimate
//         bound = A x 1e-12 x E / |right-hand side|.
//       A is a local central difference at T_gr (step 1e-6 T_gr), so this is
//       a linearised estimate, not a strict bound over the bracket; keep new
//       points away from the vaporization steps of kp_gr and vol_gr.  At
//       tau <= 1 the estimate is far below 1e-9 and the floor sets the
//       tolerance; the A-dependent term matters only at tau = 2 and 5.
//       For tgas_field the right-hand side is Lambda_J + CMB remainder, so the
//       bound carries Lambda_gr / Lambda_J.  A grows as T_gr -> T_gas, since
//       dL/dT_gr does not vanish there while E stays finite (tau = 2, 5).
//       The test requires rel <= max(1e-9, 10 x bound) and prints both.
//       Mutation (estimated, not run): a kernel whose CMB heating carried
//       beta instead of exp(-tau) would satisfy the identity without the
//       remainder; the relative size of the remainder (the error this test
//       would then see) is printed and required to exceed 1e3 x the tolerance
//       at the T_rad = 30 K and 57 K points.
//   [b2] clamped tgas_field — at tau = 2 (beta = 1/4 < 1 - e^-2), tgas_field
//       returns T_gr == T_gas exactly, and Lambda_gr equals 4 sigma
//       kp_gr(rho, T_gas) Z (T_gas^4 - T_rad^4) beta written here from T_gas
//       (not from the returned T_gr), relative <= 1e-14.
//   [c] the identities discriminate — each fails, by the fraction
//       Lambda_J / Lambda_gr of the absorbed field, on the other balance's
//       output (so [b] is not vacuous).
//   [d] earlier default bit-identical — TgasField equals, bit for bit, the grain
//       temperature solve without the choice (copied below); Omukai2005 equals
//       the same copy with the T_gas^4 term dropped.  (In a build with FMA
//       contraction, T_gr within 2e-12 instead: see same_solve.)  Grid of columns incl. 0 and
//       depths around the 1e-3 branch edge up to 50.  On this grid omukai2005
//       gives no higher T_gr than tgas_field; that order holds in general only
//       where the balance has a single root (away from the evaporation steps of
//       kappa and vol_gr, where the root found depends on the starting value).
//       At tau >= 2 (beta = tau^-2 < 1 - exp(-tau)) tgas_field has no root below
//       T_gas and clamps T_gr at T_gas at every point where grains remain (where
//       they have evaporated, kp_gr = 0, the balance vanishes identically and the
//       search returns the evaporation edge below T_gas); omukai2005 stays at or
//       below T_gas (below it when T_gas > T_rad (e^-tau / beta)^(1/4) and the
//       grains do not evaporate), and the gap is printed.
//   [e] wiring — for Nakauchi2021 and Nakauchi2021_Minimal,
//       integ::continuum_at returns T_gr, Lambda_gr, kappa and tau within 1e-10
//       (relative) of the solve with the same balance (not bit for bit: the
//       library and this test may contract the solve into FMA differently); chem_full_step over a step too short to move the gas
//       temperature returns T_gr_K and Lambda_gr within 1e-9 of them (not bit for
//       bit: the step advances its own temperature and returns the end state's
//       T_gr_K and the mean of the start and end Lambda_gr); omukai2005 gives a
//       lower T_gr.  A balance disabled as a choice (grain_balance_valid false,
//       omukai2005 at present) takes the continuum_at part only.
//   [e2] both integrators — chem_full_step<Nakauchi2021> over an interval long
//       enough that Integrator::BackwardEulerBDF2 hands it over to BDF (checked:
//       bdf_handovers == 1), for each balance that can be chosen and each integrator: a balance
//       other than tgas_field moves the returned end-state T_gr_K from
//       tgas_field's by more than 1e-6, and backward Euler and BDF2 agree on it
//       to within a tenth of that move, so the BDF steps do not fall back to
//       tgas_field; one BDF chord step (bdf::solve_step) from the same state
//       returns a different end-state T_gr with each balance other than
//       tgas_field, and tgas_field repeated bit for bit.
//   [f] invalid values — parse_grain_balance rejects unknown names and leaves
//       its output unchanged, accepts the names case-insensitively; a
//       value made by a cast is not valid and chem_full_step throws
//       std::invalid_argument on it.  The same holds for omukai2005 while it is
//       disabled as a choice.
//
// Needs data/metal_grain.h5 for [e] and [f]; runs from the project root.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

#include "cooling/cooling_grain.h"
#include "cooling/grain.h"
#include "model_traits.h"
#include "solve/chemistry.h"

namespace {

using arche::ChemParams;
using arche::GrainBalance;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool bit_eq(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

constexpr double kTRad = 2.725;     // CMB temperature at z = 0 [K]
constexpr double kYHe = arche::abundance_ref::yHe;  // He/H number ratio
constexpr double kTol = 1.0e-9;     // [b] relative tolerance (floor)
constexpr double kBisect = 1.0e-12; // bracket width the solve stops at, |dx / T_gr|

struct Out {
  double T_gr, k_gr, k_gas, L_gr, L_gas, L_cnt, tau, beta;
};

// The continuum channel at a column mass [g cm^-2]: the grain temperature and the
// depth solved together, as every evaluation of the integrator does.
Out run_column(GrainBalance b, double nH, double T, double column, double Z,
               double T_rad, double T_gr0) {
  Out o{};
  o.T_gr = T_gr0;
  arche::cnt_cool_metal_consistent_solve(nH, T, T_rad, column, Z, arche::kMassPerHConstant, b, o.T_gr,
                                         o.k_gr, o.k_gas, o.L_gr, o.L_gas,
                                         o.L_cnt, o.tau, o.beta);
  return o;
}

// The column whose depth at the returned T_gr is about tau_want.  The depth is an
// output, tau = (k_gas + Z kp_gr(T_gr)) column; damped because kp_gr(T_gr) can be
// steep.  Exactness is not needed: every identity below uses the returned depth.
double column_for(GrainBalance b, double nH, double T, double tau_want, double Z,
                  double T_rad, double T_gr0) {
  if (tau_want <= 0.0) return 0.0;
  const double rho = nH * (1.0 + 4.0 * kYHe) * arche::phys::m_p;
  double col = tau_want / (arche::detail::eval_opacity(T, rho) +
                           Z * arche::detail::kp_gr(rho, T_gr0));
  for (int i = 0; i < 60; ++i) {
    const double got = run_column(b, nH, T, col, Z, T_rad, T_gr0).tau;
    if (!(got > 0.0) || std::abs(got - tau_want) <= 1.0e-6 * tau_want) break;
    col *= std::sqrt(tau_want / got);
  }
  return col;
}

Out run(GrainBalance b, double nH, double T, double tau_want, double Z,
        double T_rad, double T_gr0) {
  return run_column(b, nH, T, column_for(b, nH, T, tau_want, Z, T_rad, T_gr0), Z,
                    T_rad, T_gr0);
}

// The weight of the field at T_gas as the kernel evaluates it.  For
// tau <= 1e-3 it is the two-term series, whose relative error against
// 1 - exp(-tau) is tau^2/6 <= 1.7e-7.
double e1_kernel(double tau) {
  return tau <= 1.0e-3 ? tau - 0.5 * tau * tau : 1.0 - std::exp(-tau);
}

// Collisional gas-to-grain transfer per unit Z and per hydrogen nucleus
// (grtemp's funcL), written out from Omukai 2000 eq. 19: 4 sigma_SB times
// 4.9e-2 is its coefficient 1.1e-5 (printed as 1.1e5 in eq. 19, corrected in
// Omukai et al. 2005 footnote 6).  vol_gr is the kernel's.
double funcL(double rho, double T, double Td) {
  return 4.9e-2 * arche::detail::vol_gr(rho, Td) * std::sqrt(T / 1000.0) *
         (1.0 - 0.8 * std::exp(-75.0 / T)) * (T - Td);
}

// The balance residual F(Td) = kappa Td^4 beta - n_H L - kappa (T^4 w +
// T_rad^4 e^-tau), w = e1 (tgas_field) or 0 (omukai2005), with tau, beta and w at
// Td, for the amplification estimate.
double balance(double nH, double rho, double T, double column, double k_gas,
               double Z, bool field, double T_rad, double Td) {
  const double kp = arche::detail::kp_gr(rho, Td);
  const double tau = (k_gas + Z * kp) * column;
  const double beta = tau > 1.0 ? 1.0 / (tau * tau) : 1.0;
  const double w = field ? e1_kernel(tau) : 0.0;
  return kp * Td * Td * Td * Td * beta - nH * funcL(rho, T, Td) -
         kp * (T * T * T * T * w +
               T_rad * T_rad * T_rad * T_rad * std::exp(-tau));
}

// A = |dF/d ln T_gr| / (kappa T_gr^4 beta) by a central difference.
double amplification(double nH, double rho, double T, double column, double k_gas,
                     double Z, bool field, double T_rad, double Tgr, double beta) {
  const double h = 1.0e-6 * Tgr;
  const double dF =
      (balance(nH, rho, T, column, k_gas, Z, field, T_rad, Tgr + h) -
       balance(nH, rho, T, column, k_gas, Z, field, T_rad, Tgr - h)) /
      (2.0 * h);
  return std::abs(dF * Tgr) /
         (arche::detail::kp_gr(rho, Tgr) * Tgr * Tgr * Tgr * Tgr * beta);
}

struct Point {
  double nH;     // [cm^-3]
  double T;      // [K]
  double tau;    // continuum optical depth aimed at
  double Z;      // grain amount [Z_sun]
  double T_rad;  // CMB temperature [K]
  bool both;     // tgas_field too (false: it clamps at this tau)
};

constexpr std::array<Point, 19> kPoints = {{
    // z = 0
    {1.0e8, 300.0, 1.0e-4, 1.0e-4, kTRad, true},
    {1.0e9, 244.0, 5.0e-4, 1.0e-3, kTRad, true},
    {1.0e10, 469.0, 1.0e-3, 1.0e-4, kTRad, true},
    {1.0e11, 617.0, 0.03, 1.0e-4, kTRad, true},
    {1.0e12, 546.0, 0.1, 1.0e-4, kTRad, true},
    {1.0e12, 1164.0, 0.13, 1.0e-4, kTRad, true},
    {1.0e13, 365.0, 0.5, 1.0e-4, kTRad, true},
    {1.0e11, 300.0, 0.5, 1.0e-3, kTRad, true},
    {1.0e14, 1500.0, 1.0, 1.0e-5, kTRad, true},
    // T_rad = 30 K and 57 K (about z = 10 and 20)
    {1.0e8, 300.0, 1.0e-4, 1.0e-4, 30.0, true},
    {1.0e10, 469.0, 1.0e-3, 1.0e-4, 30.0, true},
    {1.0e11, 300.0, 0.5, 1.0e-3, 57.0, true},
    {1.0e12, 546.0, 0.1, 1.0e-4, 57.0, true},
    // tau = 2 and 5, beta = tau^-2: omukai2005 only
    {1.0e13, 400.0, 2.0, 1.0e-4, kTRad, false},
    {1.0e15, 450.0, 2.0, 1.0e-4, kTRad, false},
    {1.0e14, 1500.0, 5.0, 1.0e-5, kTRad, false},
    {1.0e16, 950.0, 5.0, 1.0e-4, kTRad, false},
    {1.0e13, 400.0, 2.0, 1.0e-4, 57.0, false},
    {1.0e15, 950.0, 5.0, 1.0e-4, 57.0, false},
}};

void check_identity() {
  constexpr double sig4 = 4.0 * arche::phys::sigma_B;
  bool all_below = true, all_ok_o = true, all_ok_t = true, mut_ok = true;
  double worst_ratio = 0.0;  // max rel / tolerance
  double max_bound = 0.0, cmb_z0 = 0.0, cmb_hi = 0.0, mut_min = 1.0e300;
  double min_cross_o = 1.0e300, min_cross_t = 1.0e300;
  std::printf("    %-7s %-5s %-6s %-5s %-5s | %-9s %-8s %-8s %-8s %-9s "
              "%-8s | %-9s %-8s %-8s %-7s %-8s\n",
              "nH", "T", "tau", "Z", "T_rad", "T_gr(o05)", "rel(o05)",
              "bnd(o05)", "A(o05)", "CMB/Lgr", "x(o05)", "T_gr(tgf)",
              "rel(tgf)", "bnd(tgf)", "LJ/Lgr", "x(tgf)");
  for (const Point& q : kPoints) {
    const double rho = q.nH * (1.0 + 4.0 * kYHe) * arche::phys::m_p;
    const double T4 = q.T * q.T * q.T * q.T;
    const double Tr4 = q.T_rad * q.T_rad * q.T_rad * q.T_rad;

    // omukai2005
    const double col_o = column_for(GrainBalance::Omukai2005, q.nH, q.T, q.tau,
                                    q.Z, q.T_rad, q.T_rad);
    const Out o = run_column(GrainBalance::Omukai2005, q.nH, q.T, col_o, q.Z,
                             q.T_rad, q.T_rad);
    const double beta = o.beta;
    const double em = std::exp(-o.tau);
    const double e1 = e1_kernel(o.tau);
    const double kp_o = arche::detail::kp_gr(rho, o.T_gr);
    const double E_o = sig4 * q.Z * kp_o * o.T_gr * o.T_gr * o.T_gr * o.T_gr *
                       beta;
    const double coll_o = sig4 * q.Z * q.nH * funcL(rho, q.T, o.T_gr);
    const double cmb_o = sig4 * q.Z * kp_o * Tr4 * (em - beta);
    const double rhs_o = coll_o + cmb_o;
    const double rel_o = std::abs(o.L_gr - rhs_o) / std::abs(rhs_o);
    const double A_o = amplification(q.nH, rho, q.T, col_o, o.k_gas, q.Z, false,
                                     q.T_rad, o.T_gr, beta);
    const double bnd_o = A_o * kBisect * E_o / std::abs(rhs_o);
    const double tol_o = std::max(kTol, 10.0 * bnd_o);
    // the same identity applied with the absorbed field (should fail)
    const double cross_o =
        std::abs(o.L_gr - (rhs_o + sig4 * q.Z * kp_o * T4 * e1)) /
        std::abs(o.L_gr);
    // mutation: CMB heating with esc_cnt in place of exp(-tau) removes the
    // remainder; this is the relative error the identity would then show
    const double mut = std::abs(cmb_o) / std::abs(o.L_gr);
    all_below = all_below && o.T_gr < q.T;
    all_ok_o = all_ok_o && rel_o <= tol_o;
    worst_ratio = std::max(worst_ratio, rel_o / tol_o);
    max_bound = std::max(max_bound, bnd_o);
    if (q.T_rad == kTRad && q.both) cmb_z0 = std::max(cmb_z0, mut);
    if (q.T_rad > kTRad) {
      cmb_hi = std::max(cmb_hi, mut);
      mut_min = std::min(mut_min, mut / tol_o);
      mut_ok = mut_ok && mut > 1.0e3 * tol_o;
    }
    if (q.both) min_cross_o = std::min(min_cross_o, cross_o);

    double T_gr_t = 0.0, rel_t = 0.0, bnd_t = 0.0, LJ_frac = 0.0,
           cross_t = 0.0;
    if (q.both) {
      // tgas_field
      const double col_t = column_for(GrainBalance::TgasField, q.nH, q.T, q.tau,
                                      q.Z, q.T_rad, q.T_rad);
      const Out t = run_column(GrainBalance::TgasField, q.nH, q.T, col_t, q.Z,
                               q.T_rad, q.T_rad);
      const double beta_t = t.beta;
      const double em_t = std::exp(-t.tau);
      const double e1_t = e1_kernel(t.tau);
      const double kp_t = arche::detail::kp_gr(rho, t.T_gr);
      const double E_t = sig4 * q.Z * kp_t * t.T_gr * t.T_gr * t.T_gr *
                         t.T_gr * beta_t;
      const double coll_t = sig4 * q.Z * q.nH * funcL(rho, q.T, t.T_gr);
      const double LJ_t = sig4 * q.Z * kp_t * T4 * e1_t;
      const double cmb_t = sig4 * q.Z * kp_t * Tr4 * (em_t - beta_t);
      const double lhs_t = t.L_gr - coll_t;
      const double rhs_t = LJ_t + cmb_t;
      rel_t = std::abs(lhs_t - rhs_t) / std::abs(rhs_t);
      const double A_t = amplification(q.nH, rho, q.T, col_t, t.k_gas, q.Z, true,
                                       q.T_rad, t.T_gr, beta_t);
      bnd_t = A_t * kBisect * E_t / std::abs(rhs_t);
      const double tol_t = std::max(kTol, 10.0 * bnd_t);
      all_ok_t = all_ok_t && rel_t <= tol_t;
      worst_ratio = std::max(worst_ratio, rel_t / tol_t);
      max_bound = std::max(max_bound, bnd_t);
      all_below = all_below && t.T_gr < q.T;
      // the omukai2005 identity on the tgas_field output (should fail)
      cross_t = std::abs(t.L_gr - (coll_t + cmb_t)) / std::abs(t.L_gr);
      min_cross_t = std::min(min_cross_t, cross_t);
      T_gr_t = t.T_gr;
      LJ_frac = LJ_t / t.L_gr;
    }
    std::printf("    %-7.0e %-5.0f %-6.0e %-5.0e %-5.1f | %-9.3f %-8.1e "
                "%-8.1e %-8.2f %-9.2e %-8.1e | ",
                q.nH, q.T, o.tau, q.Z, q.T_rad, o.T_gr, rel_o, bnd_o, A_o,
                cmb_o / o.L_gr, cross_o);
    if (q.both)
      std::printf("%-9.3f %-8.1e %-8.1e %-7.4f %-8.1e\n", T_gr_t, rel_t, bnd_t,
                  LJ_frac, cross_t);
    else
      std::printf("(clamps: [b2])\n");
  }
  char buf[220];
  check(all_below, "T_gr < T_gas at every point (no clamp) for the balances "
                   "tested there");
  std::snprintf(buf, sizeof buf,
                "omukai2005 identity, rel <= max(1e-9, 10 x bound) at all %zu "
                "points",
                kPoints.size());
  check(all_ok_o, buf);
  check(all_ok_t, "tgas_field identity, rel <= max(1e-9, 10 x bound) at the "
                  "13 points with tau <= 1");
  std::snprintf(buf, sizeof buf,
                "max rel / tolerance %.3e; max bisection bound %.3e",
                worst_ratio, max_bound);
  check(worst_ratio <= 1.0, buf);
  std::snprintf(buf, sizeof buf,
                "CMB remainder / Lambda_gr: max %.3e at z = 0 (tau <= 1), max "
                "%.3e at T_rad = 30, 57 K",
                cmb_z0, cmb_hi);
  check(cmb_hi > cmb_z0, buf);
  std::snprintf(buf, sizeof buf,
                "mutation exp(-tau) -> beta in the CMB heating is detected "
                "at the T_rad = 30, 57 K points (min error / tolerance %.3e)",
                mut_min);
  check(mut_ok, buf);
  std::printf("[c] the identities discriminate\n");
  std::snprintf(buf, sizeof buf,
                "omukai2005 output fails the identity with the absorbed field "
                "added (min rel %.3e)",
                min_cross_o);
  check(min_cross_o > 1.0e3 * kTol, buf);
  std::snprintf(buf, sizeof buf,
                "tgas_field output fails the omukai2005 identity (min rel "
                "%.3e)",
                min_cross_t);
  check(min_cross_t > 1.0e3 * kTol, buf);
}

// [b2] tgas_field at tau = 2: clamped at T_gas, Lambda_gr from T_gas.  The depth follows
// T_gr, so where the grains have nearly evaporated at T_gas a point cannot hold depth 2 at
// T_gr = T_gas: the depth falls below 1.197 (where beta = 1 - e^-tau) and a root exists
// below T_gas.  Such a point is not a clamp case; T_gr must be below T_gas at a change of
// sign of the balance within the bracket width the solve stops at (the two points below:
// T_gr = 1480 K and 1452 K, where kp_gr falls with d ln kp / d ln T of about -110).
void check_clamped() {
  constexpr double sig4 = 4.0 * arche::phys::sigma_B;
  constexpr double tau = 2.0;  // beta = 1/4 < 1 - e^-2 = 0.865
  constexpr double kTauClamp = 1.197;
  long n = 0, exact = 0, lam_ok = 0, n_root = 0, root_ok = 0;
  double worst = 0.0;
  for (double nH : {1.0e10, 1.0e13, 1.0e16})
    for (double T : {100.0, 450.0, 1500.0})
      for (double T_rad : {kTRad, 57.0}) {
        constexpr double Z = 1.0e-4;
        const double column =
            column_for(GrainBalance::TgasField, nH, T, tau, Z, T_rad, T_rad);
        const Out t = run_column(GrainBalance::TgasField, nH, T, column, Z, T_rad,
                                 T_rad);
        const double rho = nH * (1.0 + 4.0 * kYHe) * arche::phys::m_p;
        if (t.tau < kTauClamp) {
          const double width = 2.0 * kBisect * t.T_gr;
          const double f_lo = balance(nH, rho, T, column, t.k_gas, Z, true, T_rad,
                                      t.T_gr - width);
          const double f_hi = balance(nH, rho, T, column, t.k_gas, Z, true, T_rad,
                                      t.T_gr + width);
          ++n_root;
          if (t.T_gr < T && f_lo <= 0.0 && f_hi >= 0.0) ++root_ok;
          continue;
        }
        const double expect = sig4 * arche::detail::kp_gr(rho, T) * Z *
                              (std::pow(T, 4) - std::pow(T_rad, 4)) * t.beta;
        const double rel = std::abs(t.L_gr - expect) / std::abs(expect);
        ++n;
        if (t.T_gr == T) ++exact;
        if (rel <= 1.0e-14) ++lam_ok;
        worst = std::max(worst, rel);
      }
  check(n > 0 && exact == n,
        "tgas_field, depth >= 1.197 at T_gas: T_gr == T_gas at " +
            std::to_string(exact) + " of " + std::to_string(n) + " points");
  char buf[220];
  std::snprintf(buf, sizeof buf,
                "Lambda_gr == 4 sigma kp_gr(rho, T_gas) Z (T_gas^4 - T_rad^4) "
                "beta from T_gas, rel <= 1e-14 at %ld of %ld points (max %.3e)",
                lam_ok, n, worst);
  check(lam_ok == n, buf);
  std::snprintf(buf, sizeof buf,
                "points that cannot hold the depth at T_gas (grains nearly "
                "evaporated): %ld, T_gr below T_gas at a sign change of the balance "
                "within 2e-12 T_gr at %ld",
                n_root, root_ok);
  check(root_ok == n_root, buf);
}

// The grain temperature solve as it was before GrainBalance existed (copied
// verbatim; zero_fact drops the T_gas^4 term of the root function, for the
// Omukai2005 comparison).  kp_gr, vol_gr, gas_grain_transfer, eval_opacity,
// dust_per_gram_factor and grain_term are the kernel's.
void legacy_grtemp_consistent(double nH, double T_gas, double column, double k_gas,
                              double Z_metal, double T_rad, double mH, bool zero_fact,
                              double& T_gr, double& tau_cnt, double& esc_cnt,
                              double& esc_fact) {
  constexpr double m_p = arche::phys::m_p;
  const double rho = mH * m_p * nH;
  const double f_dust = arche::dust_per_gram_factor(mH);
  const double T_gas4 = std::pow(T_gas, 4.0);
  const double T_rad4 = std::pow(T_rad, 4.0);
  const double T_hi = std::max(T_gas, T_rad);  // upper bound of T_gr [K]

  struct Depth {
    double tau, esc, fact;
  };
  auto depth_kp = [&](double kp) {
    Depth d;
    d.tau = (k_gas + Z_metal * kp * f_dust) * column;
    d.esc = d.tau > 1.0 ? 1.0 / (d.tau * d.tau) : 1.0;
    d.fact =
        d.tau <= 1.0e-3 ? d.tau - 0.5 * d.tau * d.tau : 1.0 - std::exp(-d.tau);
    return d;
  };
  auto funcL = [&](double Td) {
    return arche::detail::gas_grain_transfer(rho, T_gas, Td);
  };
  auto func = [&](double Td) {
    const double kp = arche::detail::kp_gr(rho, Td);
    const Depth d = depth_kp(kp);
    if (zero_fact)
      return kp * std::pow(Td, 4.0) * d.esc - nH * funcL(Td) -
             kp * T_rad4 * std::exp(-d.tau);
    return kp * std::pow(Td, 4.0) * d.esc - nH * funcL(Td) -
           kp * (T_gas4 * d.fact + T_rad4 * std::exp(-d.tau));
  };
  auto finish = [&]() {
    const Depth d = depth_kp(arche::detail::kp_gr(rho, T_gr));
    tau_cnt = d.tau;
    esc_cnt = d.esc;
    esc_fact = d.fact;
  };

  const double f0 = func(T_gr);
  if (f0 == 0.0) {
    // As in grtemp: T_gr = T_gas only when the dust has evaporated; otherwise the
    // guess is a root and is kept.
    const bool evaporated =
        arche::detail::kp_gr(rho, T_gr) == 0.0 && arche::detail::vol_gr(rho, T_gr) == 0.0;
    T_gr = evaporated ? T_gas : std::min(T_gr, T_hi);
    finish();
    return;
  }

  // Bracket by 1% steps away from the guess; the guess is the other end.
  double x_l = T_gr, x_u = T_gr, f_l = f0, f_u = f0;
  if (f0 > 0.0) {
    for (int i = 0; i < 1000; ++i) {
      x_l *= 0.99;
      f_l = func(x_l);
      if (f_l <= 0.0) break;
    }
  } else {
    // func = 0 where the dust has evaporated: the root is where it is gone.
    for (int i = 0; i < 1000; ++i) {
      x_u *= 1.01;
      f_u = func(x_u);
      if (f_u >= 0.0) break;
    }
  }

  if (f_u == 0.0) {
    T_gr = std::min(x_u, T_hi);
    finish();
    return;
  }
  if (f_l == 0.0) {
    T_gr = std::min(x_l, T_hi);
    finish();
    return;
  }
  if (f_u * f_l >= 0.0) {
    // bracketing failed — return initial guess (as grtemp does)
    T_gr = std::min(T_gr, T_hi);
    finish();
    return;
  }
  // The root is above the bound: T_gr is the bound (as the clamp below would give).
  if (x_l >= T_hi) {
    T_gr = T_hi;
    finish();
    return;
  }

  // Illinois false position on [x_l, x_u]: func changes sign across it.
  double a = x_l, fa = f_l, b = x_u, fb = f_u;
  int side = 0;
  for (int j = 0; j < 200; ++j) {
    if (std::abs(b - a) < 1.0e-12 * std::max(std::abs(a), std::abs(b))) break;
    // The bracket lies above the bound: the clamp below gives T_hi whatever root
    // is left in it.
    if (std::min(a, b) >= T_hi) break;
    double c = (a * fb - b * fa) / (fb - fa);
    if (!(c > std::min(a, b) && c < std::max(a, b))) c = 0.5 * (a + b);
    const double fc = func(c);
    if (fc == 0.0) {
      a = b = c;
      fa = fb = 0.0;
      break;
    }
    if ((fc > 0.0) == (fb > 0.0)) {
      b = c;
      fb = fc;
      if (side == -1) fa *= 0.5;
      side = -1;
    } else {
      a = c;
      fa = fc;
      if (side == +1) fb *= 0.5;
      side = +1;
    }
  }
  T_gr = std::min(fa <= 0.0 ? a : b, T_hi);
  finish();
}

void legacy_solve(double nH, double T_K, double T_rad, double column,
                  double Z_metal, bool zero_fact, double& T_gr_K, double& k_gr,
                  double& k_gas, double& Lambda_gr, double& Lambda_gas,
                  double& Lambda_cnt, double& tau, double& esc) {
  const double mH = arche::kMassPerHConstant;
  double rho = nH * (mH * arche::phys::m_p);
  k_gas = arche::detail::eval_opacity(T_K, rho);
  double esc_fact = 0.0;
  legacy_grtemp_consistent(nH, T_K, column, k_gas, Z_metal, T_rad, mH, zero_fact,
                           T_gr_K, tau, esc, esc_fact);
  k_gr = arche::detail::kp_gr(rho, T_gr_K) * Z_metal *
         arche::dust_per_gram_factor(mH);

  double T_r4 = T_rad * T_rad * T_rad * T_rad;
  double T_K4 = T_K * T_K * T_K * T_K;

  Lambda_gr =
      arche::grain_term(nH, rho, T_K, T_rad, Z_metal, mH, T_gr_K, k_gr, esc);
  Lambda_gas = 4.0 * arche::phys::sigma_B * (T_K4 - T_r4) * k_gas * esc;
  Lambda_cnt = Lambda_gr + Lambda_gas;
}

// The two solves are the same expressions in different places.  A build that contracts
// a * b + c into FMA instructions (g++ with -march=native) may contract them differently,
// so there the comparison is the grain temperature within the solve's two bracket widths;
// every other build compares all eight outputs bit for bit.
#ifdef __FP_FAST_FMA
constexpr const char* kSameSolveRule = "T_gr within 2e-12 (FMA build)";
#else
constexpr const char* kSameSolveRule = "bit for bit";
#endif

bool same_solve(const std::array<double, 8>& a, const std::array<double, 8>& b,
                double& worst) {
  const double rel = std::abs(a[0] - b[0]) / std::max(b[0], 1.0e-300);
  worst = std::max(worst, rel);
#ifdef __FP_FAST_FMA
  return rel <= 2.0 * kBisect;
#else
  bool same = true;
  for (int i = 0; i < 8; ++i) same = same && bit_eq(a[i], b[i]);
  return same;
#endif
}

void check_legacy() {
  constexpr std::array<double, 6> nHs = {1.0e4, 1.0e8, 1.0e11,
                                         1.0e13, 1.0e16, 1.0e19};
  constexpr std::array<double, 5> Ts = {30.0, 200.0, 600.0, 1500.0, 3000.0};
  constexpr std::array<double, 7> taus = {0.0, 1.0e-6, 1.0e-3,
                                          1.000001e-3, 0.3, 2.0, 50.0};
  long n = 0, bad_t = 0, bad_o = 0, differ = 0, above = 0;
  long thick = 0, thick_clamped = 0, thick_evaporated = 0;
  double gap_min = 1.0e300, gap_max = 0.0;  // (T - T_gr) / T, omukai2005
  double worst_t = 0.0, worst_o = 0.0;      // largest |dT_gr| / T_gr against the copy
  for (double nH : nHs)
    for (double T : Ts)
      for (double tau : taus)
        for (double Z : {1.0e-5, 1.0e-3}) {
          // The column that gives this depth at the seed T_gr = 10 K (the
          // returned depth differs where T_gr moves kappa).
          const double rho = nH * (1.0 + 4.0 * kYHe) * arche::phys::m_p;
          const double column = tau / (arche::detail::eval_opacity(T, rho) +
                                       Z * arche::detail::kp_gr(rho, 10.0));
          std::array<double, 8> a{}, b{};
          // TgasField vs legacy
          a[0] = b[0] = 10.0;
          arche::cnt_cool_metal_consistent_solve(
              nH, T, kTRad, column, Z, arche::kMassPerHConstant, GrainBalance::TgasField, a[0], a[1], a[2],
              a[3], a[4], a[5], a[6], a[7]);
          legacy_solve(nH, T, kTRad, column, Z, false, b[0], b[1], b[2], b[3],
                       b[4], b[5], b[6], b[7]);
          if (!same_solve(a, b, worst_t)) ++bad_t;
          const double Tgr_t = a[0], tau_t = a[6];
          // Omukai2005 vs legacy without the T_gas^4 term
          a[0] = b[0] = 10.0;
          arche::cnt_cool_metal_consistent_solve(
              nH, T, kTRad, column, Z, arche::kMassPerHConstant, GrainBalance::Omukai2005, a[0], a[1],
              a[2], a[3], a[4], a[5], a[6], a[7]);
          legacy_solve(nH, T, kTRad, column, Z, true, b[0], b[1], b[2], b[3],
                       b[4], b[5], b[6], b[7]);
          if (!same_solve(a, b, worst_o)) ++bad_o;
          // Each solve stops with a bracket of 1e-12 T_gr, so two equal roots can come
          // out in either order by up to twice that.
          if (a[0] > Tgr_t * (1.0 + 2.0 * kBisect)) ++above;
          if (!bit_eq(a[0], Tgr_t)) ++differ;
          // beta < 1 - exp(-tau) at the returned depth: tgas_field has no root
          // below T_gas
          if (tau_t >= 2.0) {
            ++thick;
            if (Tgr_t == T) ++thick_clamped;
            // The grains have evaporated at the returned T_gr (kp_gr = 0): the
            // balance is identically 0 there and the search returns where it
            // became so, below T_gas; tau is the gas depth alone.
            else if (arche::detail::kp_gr(rho, Tgr_t) == 0.0) ++thick_evaporated;
            const double gap = (T - a[0]) / T;
            gap_min = std::min(gap_min, gap);
            gap_max = std::max(gap_max, gap);
          }
          ++n;
        }
  char buf_d[200];
  std::snprintf(buf_d, sizeof buf_d,
                "TgasField == the solve without the choice, %s (%ld points, %ld "
                "differing, largest |dT_gr| / T_gr %.3e)",
                kSameSolveRule, n, bad_t, worst_t);
  check(bad_t == 0, buf_d);
  std::snprintf(buf_d, sizeof buf_d,
                "Omukai2005 == the same solve without the T_gas^4 term, %s (%ld "
                "differing, largest |dT_gr| / T_gr %.3e)",
                kSameSolveRule, bad_o, worst_o);
  check(bad_o == 0, buf_d);
  check(above == 0, "omukai2005 T_gr <= tgas_field T_gr (1 + 2e-12, the two "
                    "bracket widths) at every point of this grid (single-root "
                    "points)");
  check(differ > 0, "the two balances differ somewhere on the grid (" +
                        std::to_string(differ) + " of " + std::to_string(n) +
                        " points)");
  char buf[320];
  std::snprintf(buf, sizeof buf,
                "returned tau >= 2 (beta < 1 - e^-tau): tgas_field clamps T_gr at "
                "T_gas at %ld of %ld points, the other %ld have no grains left "
                "(kp_gr(T_gr) = 0); omukai2005 (T - T_gr)/T in [%.3e, %.3e]",
                thick_clamped, thick, thick_evaporated, gap_min, gap_max);
  check(thick > 0 && thick_clamped > 0 &&
            thick_clamped + thick_evaporated == thick,
        buf);
}

// [e] continuum_at and chem_full_step against the solve with the same inputs.
// continuum_at goes through the library's out-of-line copy of the solve
// (cooling/cooling_memo.cc), the reference is the inline solve compiled in this test.
// The library is built with ARCHE_MARCH and the tests are not, so the two copies may
// be contracted into FMA differently, and no macro in this file can tell: g++ with
// ARCHE_MARCH=x86-64-v3 differs by one rounding in Lambda_gr (1.1e-16 relative).  The
// four outputs (T_gr, Lambda_gr, kappa_gr, tau) are therefore compared within
// kWiringTol relative: 50 times the two bracket widths of the T_gr search (room for a
// search that ends in the other bracket, carried into Lambda_gr ~ T_gr^n with
// n <= 6).  It is a safety margin, not a bound on FMA differences: 8.8e5 times the
// measured one, and ten decades below the difference between the two balances
// (omukai2005 T_gr is half of tgas_field's here).
constexpr double kWiringTol = 50.0 * 2.0 * kBisect;

bool same_wiring(const std::array<double, 4>& got,
                 const std::array<double, 4>& want, double& worst) {
  bool same = true;
  for (int i = 0; i < 4; ++i) {
    const double rel =
        std::abs(got[i] - want[i]) / std::max(std::abs(want[i]), 1.0e-300);
    worst = std::max(worst, rel);
    same = same && rel <= kWiringTol;
  }
  return same;
}

constexpr double kShortDt = 1.0e-3;  // [s], leaves the gas temperature in place
constexpr double kShortTol = 1.0e-9;

template <class Model, class Table>
void check_wiring(const char* name, const Table& tbl) {
  using Sp = typename Model::Sp;
  constexpr double nH = 1.0e11, T = 600.0, Z = 1.0e-4, T_gr0 = 50.0;
  const double column =
      column_for(GrainBalance::TgasField, nH, T, 0.05, Z, kTRad, T_gr0);
  double Tgr[2] = {0.0, 0.0};
  bool same = true;
  double worst = 0.0;
  double worst_rel = 0.0;
  for (int k = 0; k < 2; ++k) {
    const GrainBalance b = k == 0 ? GrainBalance::TgasField
                                  : GrainBalance::Omukai2005;
    ChemParams p{};
    p.T_rad = kTRad;
    p.T_gr_K = T_gr0;
    p.Z_metal = Z;
    p.grain_balance = b;
    arche::ChemShielding sh{};
    sh.cnt_column = column;
    const Out d = run_column(b, nH, T, column, Z, kTRad, T_gr0);
    arche::integ::Radiative rad;
    arche::integ::continuum_at<Model>(nH, T, p, sh, rad);
    same = same && same_wiring({rad.T_gr, rad.gr, rad.k_gr, rad.tau},
                               {d.T_gr, d.L_gr, d.k_gr, d.tau}, worst_rel);
    Tgr[k] = rad.T_gr;
    if (!arche::grain_balance_valid(b)) continue;  // chem_full_step refuses it
    auto cell = std::make_unique<arche::ChemCell<Model>>();
    cell->state.nH = nH;
    cell->state.T_K = T;
    cell->state.mu = 2.27;
    // A little ionisation: a cell with no charged species at all has nothing for the
    // charge row to act on once rounding creates an electron, and the step is refused
    // at zeta = 0.
    cell->state.y[Sp::H] = 1.0e-3 - 1.0e-8;
    cell->state.y[Sp::H2] = 0.4995;
    cell->state.y[Sp::Hp] = 1.0e-8;
    cell->state.y[Sp::e] = 1.0e-8;
    cell->state.y[Sp::He] = kYHe;
    const arche::ChemFullRates r =
        arche::chem_full_step<Model>(*cell, kShortDt, p, sh, tbl);
    worst = std::max({worst, std::abs(r.T_gr_K - d.T_gr) / d.T_gr,
                      std::abs(r.Lambda_gr - d.L_gr) / std::abs(d.L_gr)});
    Tgr[k] = r.T_gr_K;
  }
  char buf[220];
  std::snprintf(buf, sizeof buf,
                "%s: continuum_at == the solve within %.0e relative (largest "
                "%.3e), both balances",
                name, kWiringTol, worst_rel);
  check(same, buf);
  std::snprintf(buf, sizeof buf,
                "%s: chem_full_step (dt = %.0e s) T_gr_K and Lambda_gr within "
                "%.3e <= %.0e of the solve, every balance that can be chosen",
                name, kShortDt, worst, kShortTol);
  check(worst <= kShortTol, buf);
  check(Tgr[1] < Tgr[0], std::string(name) + ": omukai2005 T_gr " +
                             std::to_string(Tgr[1]) + " K < tgas_field " +
                             std::to_string(Tgr[0]) + " K");
}

// [e2] both integrators over an interval that BDF2 takes over. The density,
// temperature and column are those of check_wiring. The atomic hydrogen
// fraction limits the initial adsorption transient. The long interval takes at
// least three backward-Euler attempts, the hand-over condition of solve/bdf.h.
// The caller keeps its gas temperature, so
// the check is on the returned end-state T_gr_K: per integrator, each balance
// other than tgas_field moves it from tgas_field's by more than 1e-6 (relative),
// and the two integrators agree on it per balance to within a tenth of that move.
constexpr double kLongDt = 1.0e10;  // [s]
constexpr double kAtomicH = 1.0e-4;  // H and H+ per H nucleus

template <class Model>
std::array<double, Model::N_sp> integrator_abundances(double atomic_h = kAtomicH) {
  using Sp = typename Model::Sp;
  std::array<double, Model::N_sp> y{};
  y[Sp::Hp] = y[Sp::e] = 1.0e-8;
  y[Sp::H] = atomic_h - y[Sp::Hp];
  y[Sp::H2] = (1.0 - atomic_h) / 2.0;
  y[Sp::He] = kYHe;
  return y;
}

// One BDF chord step (bdf::solve_step, the step of Integrator::BackwardEulerBDF2
// after the hand-over) from the integrator fixture, first order, width h,
// with the parameters p.  The inputs other than p are the same for every call.
template <class Model, class Table>
arche::bdf::NewtonResult<Model> bdf_chord_step(const Table& tbl,
                                               const ChemParams& p,
                                               const arche::ChemShielding& sh,
                                               double h,
                                               double atomic_h = kAtomicH) {
  const auto y = integrator_abundances<Model>(atomic_h);
  constexpr double nH = 1.0e11, T = 600.0;
  arche::bdf::StageBase<Model> base;
  base.y = y;
  base.e = arche::integ::eos_energy<Model>(y, T, p.mass_factor_per_h_nucleus);
  const arche::integ::Tolerance tol{p.rtol * arche::bdf::kTolFactor, p.atol,
                                    p.rtol_T * arche::bdf::kTolFactor};
  auto lu = std::make_unique<arche::integ::DenseLU<Model::N_sp + 1>>();
  bool lu_valid = false;
  return arche::bdf::solve_step<Model>(nH, T, y, T, h, base, p, sh,
                                       arche::integ::EscOf<Model>{}, tbl, tol,
                                       arche::bdf::kKappa, nullptr, *lu, lu_valid);
}

// Seed an LU at the same width so the BDF reuse criterion would permit it.
void check_bdf_reused_lu(const arche::MetalGrainTable& tbl, ChemParams p,
                         const arche::ChemShielding& sh) {
  using Model = arche::Nakauchi2021;
  using arche::SolveFailure;
  p.grain_balance = GrainBalance::EmitterField;
  p.photo_reverse_field = arche::PhotoReverseField::Mix;
  constexpr double nH = 1.0e11, T = 600.0, h = 1000.0;  // [cm^-3], [K], [s]
  const arche::integ::Tolerance tol{p.rtol * arche::bdf::kTolFactor, p.atol,
                                    p.rtol_T * arche::bdf::kTolFactor};
  auto lu = std::make_unique<arche::integ::DenseLU<Model::N_sp + 1>>();
  bool lu_valid = false;
  auto solve = [&](double t, double scale, double atomic_h) {
    const auto guess = integrator_abundances<Model>(atomic_h);
    const arche::bdf::StageBase<Model> base{
        guess, arche::integ::eos_energy<Model>(guess, t, p.mass_factor_per_h_nucleus)};
    return arche::bdf::solve_step<Model>(
        nH, scale, guess, t, h, base, p, sh, arche::integ::EscOf<Model>{}, tbl, tol,
        arche::bdf::kKappa, nullptr, *lu, lu_valid);
  };

  const auto warm = solve(T, T, kAtomicH);
  check(warm.ok && lu_valid, "warm BDF solve seeds an LU at 1000 s");
  const auto reused = solve(T, T, 1.0e-3);
  check(reused.ok && lu_valid && reused.lu_built && reused.lu_refreshes == 1,
        "1000 s BDF chord refreshes an inherited LU and converges");

  lu_valid = false;
  constexpr double cold_T = 50.0;  // [K]
  const auto cold = solve(cold_T, cold_T, 3.0e-4);
  check(cold.ok && lu_valid, "cold BDF solve seeds an LU at 1000 s");
  // After the refresh, a correction whose matrix was factorised at an earlier iterate
  // is tried at full length alone: the failed solve stops long before kMaxBacktracks
  // residual evaluations.
  const auto stalled = solve(T, T, 1.0e-3);
  char buf[240];
  std::snprintf(buf, sizeof buf,
                "cold LU at the warm predictor: line search fails after refresh "
                "(%d residual evaluations, %d LU solves)",
                stalled.evaluations, stalled.newton);
  check(!stalled.ok && stalled.reason == SolveFailure::line_search &&
            stalled.lu_refreshes == 1 &&
            stalled.evaluations < arche::integ::kMaxBacktracks,
        buf);
  lu_valid = false;
  const auto restarted = solve(T, T, 1.0e-3);
  check(restarted.ok && lu_valid,
        "restarting the same warm predictor with a fresh matrix converges");

  // A zero temperature scale makes the rebuilt matrix's temperature column zero.
  const auto singular = solve(T, 0.0, 1.0e-3);
  check(!singular.ok && singular.reason == SolveFailure::singular_jacobian &&
            singular.lu_refreshes == 1 && !singular.lu_built && !lu_valid,
        "a singular refresh clears the inherited LU");
}

void check_integrators(const arche::MetalGrainTable& tbl) {
  using Model = arche::Nakauchi2021;
  constexpr double nH = 1.0e11, T = 600.0, Z = 1.0e-4, T_gr0 = 50.0;
  const double column =
      column_for(GrainBalance::TgasField, nH, T, 0.05, Z, kTRad, T_gr0);
  arche::ChemShielding sh{};
  sh.cnt_column = column;
  const GrainBalance bals[3] = {GrainBalance::TgasField, GrainBalance::Omukai2005,
                                GrainBalance::EmitterField};
  double Tgr[2][3] = {};
  bool ok = true, handed = true;
  for (int ii = 0; ii < 2; ++ii) {
    const arche::Integrator integ = ii == 0 ? arche::Integrator::BackwardEuler
                                            : arche::Integrator::BackwardEulerBDF2;
    for (int ib = 0; ib < 3; ++ib) {
      if (!arche::grain_balance_valid(bals[ib])) continue;
      ChemParams p{};
      p.T_rad = kTRad;
      p.T_gr_K = T_gr0;
      p.Z_metal = Z;
      p.grain_balance = bals[ib];
      p.integrator = integ;
      auto cell = std::make_unique<arche::ChemCell<Model>>();
      cell->state.nH = nH;
      cell->state.T_K = T;
      cell->state.mu = 2.27;
      cell->state.y = integrator_abundances<Model>();
      const arche::ChemFullRates r =
          arche::chem_full_step<Model>(*cell, kLongDt, p, sh, tbl);
      ok = ok && !r.solver_failed;
      if (ii == 1) handed = handed && r.status.bdf_handovers == 1 && r.status.bdf_steps > 0;
      Tgr[ii][ib] = r.T_gr_K;
      std::printf("    %-4s %-13s dt = %.0e s: T_gr_K = %.9g K, bdf_handovers %d, "
                  "bdf_steps %d\n",
                  ii == 0 ? "be" : "bdf2", arche::grain_balance_name(bals[ib]),
                  kLongDt, r.T_gr_K, r.status.bdf_handovers, r.status.bdf_steps);
    }
  }
  check(ok && handed, "every call solved; with bdf2 each accepted a BDF step");

  // The BDF chord step itself: its end-state grain temperature with each balance
  // (repeated tgas_field bit-identical, each other balance different from it).
  constexpr double kChordH = 10.0;  // [s], resolves the initial surface transient
  double Tc[3] = {};
  bool chord_ok = true;
  for (int ib = 0; ib < 3; ++ib) {
    ChemParams p{};
    p.T_rad = kTRad;
    p.T_gr_K = T_gr0;
    p.Z_metal = Z;
    p.grain_balance = bals[ib];
    const auto r = bdf_chord_step<Model>(tbl, p, sh, kChordH);
    chord_ok = chord_ok && r.ok;
    Tc[ib] = r.rad_end.T_gr;
  }
  ChemParams p0{};
  p0.T_rad = kTRad;
  p0.T_gr_K = T_gr0;
  p0.Z_metal = Z;
  p0.grain_balance = GrainBalance::TgasField;  // the earlier default, as Tc[0]
  const auto again = bdf_chord_step<Model>(tbl, p0, sh, kChordH);
  char cbuf[260];
  std::snprintf(cbuf, sizeof cbuf,
                "bdf::solve_step (h = %.0e s): end-state T_gr %.6f (tgas_field, "
                "repeated bit for bit), %.6f (omukai2005), %.6f (emitter_field) K",
                kChordH, Tc[0], Tc[1], Tc[2]);
  check(chord_ok && again.ok && bit_eq(again.rad_end.T_gr, Tc[0]) &&
            std::abs(Tc[1] - Tc[0]) > 1.0e-6 * Tc[0] &&
            std::abs(Tc[2] - Tc[0]) > 1.0e-6 * Tc[0],
        cbuf);

  // Oxygen-free gas with no ice and a larger initial atomic H abundance.
  // At this width the initial chord oscillates in chemisorbed H coverage.
  constexpr double h_transient = 1000.0;  // [s]
  for (const auto balance : bals) {
    p0.grain_balance = balance;
    for (const auto field : {arche::PhotoReverseField::Tgas,
                             arche::PhotoReverseField::Mix}) {
      p0.photo_reverse_field = field;
      const auto r = bdf_chord_step<Model>(tbl, p0, sh, h_transient, 1.0e-3);
      std::snprintf(cbuf, sizeof cbuf,
                    "oxygen-free 1000 s BDF chord (%s, %s): solved %d, refreshes %d, "
                    "residual evaluations %d, LU solves %d",
                    arche::grain_balance_name(balance),
                    field == arche::PhotoReverseField::Tgas ? "tgas" : "mix",
                    int(r.ok), r.lu_refreshes, r.evaluations, r.newton);
      // Residual evaluations: the guess, the first correction's iterate and one
      // backtracking trial (alpha = 1). LU solves: two chord corrections, the first
      // after the refresh, and the trial's correction, reused as the next one.
      check(r.ok && r.lu_refreshes == 1 && r.evaluations == 3 && r.newton == 4, cbuf);
    }
  }
  check_bdf_reused_lu(tbl, p0, sh);
  for (int ib = 1; ib < 3; ++ib) {
    if (!arche::grain_balance_valid(bals[ib])) continue;
    const double move_be = std::abs(Tgr[0][ib] - Tgr[0][0]) / Tgr[0][0];
    const double move_bdf = std::abs(Tgr[1][ib] - Tgr[1][0]) / Tgr[1][0];
    const double gap = std::abs(Tgr[1][ib] - Tgr[0][ib]) / Tgr[0][ib];
    char buf[260];
    std::snprintf(buf, sizeof buf,
                  "%s: moves T_gr_K from tgas_field's by %.3e (be) and %.3e "
                  "(bdf2) > 1e-6; be vs bdf2 %.3e < 0.1 x the move",
                  arche::grain_balance_name(bals[ib]), move_be, move_bdf, gap);
    check(move_be > 1.0e-6 && move_bdf > 1.0e-6 && gap < 0.1 * move_bdf, buf);
  }
}

void check_invalid(const arche::MetalGrainTable& mt) {
  GrainBalance out = GrainBalance::Omukai2005;
  bool rejected = true;
  for (const char* bad : {"", "tgas", "omukai2000", "omukai_2005", "Tgas-Field",
                          " omukai2005", "1",
                          "omukai2005", "Omukai2005"})  // omukai2005 disabled
    rejected = rejected && !arche::parse_grain_balance(bad, out);
  check(rejected && out == GrainBalance::Omukai2005,
        "parse_grain_balance rejects unknown names and leaves the output "
        "unchanged");
  bool accepted = arche::parse_grain_balance("TGAS_FIELD", out) &&
                  out == GrainBalance::TgasField &&
                  // omukai2005 disabled
                  // arche::parse_grain_balance("Omukai2005", out) &&
                  // out == GrainBalance::Omukai2005 &&
                  arche::parse_grain_balance("Emitter_Field", out) &&
                  out == GrainBalance::EmitterField;
  check(accepted, "parse_grain_balance accepts the two names, "
                  "case-insensitive");
  bool round = true;
  for (const GrainBalance b :
       {GrainBalance::TgasField,
        // GrainBalance::Omukai2005,  // omukai2005 disabled
        GrainBalance::EmitterField}) {
    GrainBalance r = GrainBalance::Omukai2005;
    round = round && arche::grain_balance_valid(b) &&
            arche::parse_grain_balance(arche::grain_balance_name(b), r) &&
            r == b;
  }
  check(round, "name -> parse round trip for both values");

  const GrainBalance cast = static_cast<GrainBalance>(7);
  check(!arche::grain_balance_valid(cast) &&
            std::string(arche::grain_balance_name(cast)) == "invalid",
        "a value made by a cast is not valid");
  check(!arche::grain_balance_valid(GrainBalance::Omukai2005),
        "omukai2005 is disabled as a choice");
  using Model = arche::Nakauchi2021;
  auto cell = std::make_unique<arche::ChemCell<Model>>();
  cell->state.nH = 1.0e8;
  cell->state.T_K = 300.0;
  cell->state.mu = 1.22;
  cell->state.y[Model::Sp::H] = 0.95;
  cell->state.y[Model::Sp::H2] = 0.02;
  cell->state.y[Model::Sp::He] = kYHe;
  ChemParams p{};
  p.T_rad = kTRad;
  p.T_gr_K = 20.0;
  p.Z_metal = 1.0e-4;
  arche::ChemShielding sh{};
  bool threw = true;
  for (const GrainBalance bad : {cast, GrainBalance::Omukai2005}) {
    p.grain_balance = bad;
    try {
      (void)arche::chem_full_step<Model>(*cell, 1.0e6, p, sh, mt);
      threw = false;
    } catch (const std::invalid_argument&) {
    }
  }
  check(threw, "chem_full_step throws std::invalid_argument for a cast value and "
               "for the disabled omukai2005");
}

}  // namespace

int main() {
  const std::string h5 = "data/metal_grain.h5";
  try {
    std::printf("[a] default\n");
    check(ChemParams{}.grain_balance == GrainBalance::EmitterField,
          "ChemParams{}.grain_balance == EmitterField");

    std::printf("[b] energy identity\n");
    check_identity();

    std::printf("[b2] clamped tgas_field\n");
    check_clamped();

    std::printf("[d] TgasField (the earlier default) bit-identical to the pre-change function\n");
    check_legacy();

    std::printf("[e] wiring through chem_full_step\n");
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table(h5));
    check_wiring<arche::Nakauchi2021>("Nakauchi2021", *mt);
    {
      const auto mn =
          std::make_unique<arche::metal_grain_minimal::MinimalTable>(
              arche::make_metal_minimal_table(*mt));
      check_wiring<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *mn);
    }

    std::printf("[e2] both integrators\n");
    check_integrators(*mt);

    std::printf("[f] invalid values\n");
    check_invalid(*mt);
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL",
              g_failures, g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
