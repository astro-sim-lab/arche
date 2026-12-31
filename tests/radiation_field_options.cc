// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// radiation_field_options.cc — CTest gate for the internal radiation field
// made by what emits in the model:
//   * GrainBalance::EmitterField, the grain energy balance whose field is
//     made by the gas (kappa_g at T) and the grains (kappa_d at T_gr) and
//     diluted by 1 - beta (cnt_cool_metal_consistent_solve,
//     cooling/cooling_grain.h; grtemp_consistent, cooling/grain.h);
//   * PhotoReverseField::Mix, the same source function, diluted by
//     1 - exp(-tau), in the reverse of the photon-emitting reactions
//     (apply_photo_reverse_mix, models/rate_kernel.h).
// Notation: Z the grain amount, kappa = kp_gr per unit Z, kappa_d = kappa Z,
// w_g = kappa_g / (kappa_g + kappa_d) = 1 - w_d, S4 = w_g T^4 + w_d T_gr^4,
// e1 = 1 - exp(-tau), beta = min(1, tau^-2), L the collisional transfer of
// Omukai 2000 eq. 19 (written out below), fluxes in erg g^-1 s^-1.  The depth tau
// = (kappa_g + kappa_d) x column is an output of the solve; a point names the
// depth it aims at, and the checks use the depth returned.
//
//   [a] defaults, names and the rejection of invalid values.
//   [b] emitter_field energy identities at T_gr < T (tau from 1e-4 to 50,
//       T_rad 2.725 and 57 K), within the grey single-field approximation:
//         Lambda_gr = 4 sigma [Z n_H L(T_gr) + (1 - beta) kappa_g kappa_d /
//                     (kappa_g + kappa_d) (T^4 - T_gr^4)]
//           (collisional transfer plus net radiative exchange), and
//         Lambda_gr + Lambda_gas = 4 sigma Z n_H L(T_gr)
//                     + 4 sigma kappa_g (T^4 - J4),  J4 = (1 - beta) S4
//                     + beta T_rad^4
//           (what the gas loses: collisions plus its emission minus its
//           absorption of the field).
//       Tolerance: each identity's residual is 4 sigma Z F(T_gr) with F the
//       balance's root function, and the solve stops at |dT_gr / T_gr|
//       < 1e-12, so the residual is bounded by 4 sigma Z |dF/dT_gr| 1e-12
//       T_gr; the test allows 10 times that bound relative to the right-hand
//       side, with a floor of 1e-9.
//   [c] conservation: the gas emission absorbed by the grains,
//       kappa_d (1 - beta) w_g T^4, never exceeds (1 - beta) kappa_g T^4 with
//       emitter_field; the tgas_field absorption kappa_d e1 T^4 exceeds the
//       gas emission kappa_g T^4 at the dust-dominated points.
//   [d] limits: tau = 0 and tau <= 1 at z = 0 (emitter_field == omukai2005
//       to 1e-10 and 1e-6), kappa_g = 0 (independent bisection of
//       kappa beta (T_gr^4 - T_rad^4) = n_H L).
//   [e] photon reverse field: Mix leaves every coefficient other than the
//       photon reverses bit-identical, leaves everything bit-identical when
//       T_gr == T, and gives, for T_gr < T and T_gr > T,
//         k_rev = (1 - w_d) k_rev(tgas) + w_d X,
//         X = e1 k_f(T_gr) K(T_gr), bounded by k_rev(tgas) where T_gr < T,
//       with k_f(T_gr) K(T_gr) taken from an independent compute_base_rates
//       call at T = T_gr (its reverse divided by its own e1), to 1e-12; all
//       coefficients finite and non-negative on a grid of (nH, T, T_gr), and
//       the number of times the bound is reached on that grid;
//       the compact model gathers the full model's photon reverses bit for
//       bit.  The cap and the zero term, which that grid does not reach, at a
//       fixed reaction and state each (check_mix_branches).
//   [f] wiring of emitter_field for every model with grains: integ::continuum_at
//       == the solve within 1e-10 relative (the library and this test may
//       contract it into FMA differently), chem_full_step over a very short step within
//       1e-9 (the step advances its own temperature); mix through chem_full_step
//       for Nakauchi2021 and its compact form; over an interval that
//       Integrator::BackwardEulerBDF2 accepts a BDF step, mix changes the end
//       state with either integrator, and one BDF chord step (bdf::solve_step)
//       with mix differs from the same step with tgas (which repeats bit for
//       bit); invalid values refused.
// Reads data/metal_grain.h5 (run from the source root).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "half_jeans_column.h"
#include "cooling/cooling_grain.h"
#include "kinetics/photo_reverse_field.h"
#include "solve/chemistry.h"

namespace {

using arche::ChemParams;
using arche::GrainBalance;
using arche::PhotoReverseField;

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
constexpr double kTol = 1.0e-9;     // relative tolerance floor
constexpr double kBisect = 1.0e-12; // bracket width the solve stops at, |dx / T_gr|
constexpr double kSig4 = 4.0 * arche::phys::sigma_B;

double e1_of(double tau) {
  return tau <= 1.0e-3 ? tau - 0.5 * tau * tau : 1.0 - std::exp(-tau);
}
double p4(double x) { return x * x * x * x; }

// Omukai 2000 eq. 19 per unit Z and per hydrogen nucleus, divided by
// 4 sigma_SB (coefficient 1.1e-5, printed 1.1e5 in eq. 19 and corrected in
// Omukai et al. 2005 footnote 6).  vol_gr is the kernel's.
double funcL(double rho, double T, double Td) {
  return 4.9e-2 * arche::detail::vol_gr(rho, Td) * std::sqrt(T / 1000.0) *
         (1.0 - 0.8 * std::exp(-75.0 / T)) * (T - Td);
}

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

double rho_of(double nH) { return nH * (1.0 + 4.0 * kYHe) * arche::phys::m_p; }

// Root function of emitter_field (per unit Z, divided by 4 sigma), with tau and
// beta at Td, written out independently of the kernel's form.
double F_ef(double nH, double T, double column, double Z, double T_rad, double k_g,
            double Td) {
  const double rho = rho_of(nH);
  const double kp = arche::detail::kp_gr(rho, Td);
  const double kd = kp * Z;
  const double wg = (k_g + kd) > 0.0 ? k_g / (k_g + kd) : 1.0;
  const double tau = (k_g + kd) * column;
  const double b = tau > 1.0 ? 1.0 / (tau * tau) : 1.0;
  const double J4 = (1.0 - b) * (wg * p4(T) + (1.0 - wg) * p4(Td)) +
                    b * p4(T_rad);
  return kp * p4(Td) - nH * funcL(rho, T, Td) - kp * J4;
}

// |dF/dT_gr| by a central difference.
template <class F>
double dF(const F& f, double Td) {
  const double h = 1.0e-6 * Td;
  return std::abs(f(Td + h) - f(Td - h)) / (2.0 * h);
}

// Plain bisection on [lo, hi] (independent of grtemp_consistent).
template <class F>
double bisect(const F& f, double lo, double hi) {
  double flo = f(lo);
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (lo + hi);
    const double fm = f(mid);
    if ((fm < 0.0) == (flo < 0.0)) {
      lo = mid;
      flo = fm;
    } else {
      hi = mid;
    }
  }
  return 0.5 * (lo + hi);
}

struct Point {
  double nH, T, tau, Z, T_rad;
};

// tau <= 1 (both balances have a root below T) ...
constexpr std::array<Point, 13> kThin = {{
    {1.0e8, 300.0, 1.0e-4, 1.0e-4, kTRad},
    {1.0e9, 244.0, 5.0e-4, 1.0e-3, kTRad},
    {1.0e10, 469.0, 1.0e-3, 1.0e-4, kTRad},
    {1.0e11, 617.0, 0.03, 1.0e-4, kTRad},
    {1.0e12, 546.0, 0.1, 1.0e-4, kTRad},
    {1.0e12, 1164.0, 0.13, 1.0e-4, kTRad},
    {1.0e13, 365.0, 0.5, 1.0e-4, kTRad},
    {1.0e11, 300.0, 0.5, 1.0e-3, kTRad},
    {1.0e14, 1500.0, 1.0, 1.0e-5, kTRad},
    {1.0e11, 1100.0, 4.0e-3, 1.0e-6, kTRad},
    {1.0e8, 300.0, 1.0e-4, 1.0e-4, 57.0},
    {1.0e11, 300.0, 0.5, 1.0e-3, 57.0},
    {1.0e12, 546.0, 0.1, 1.0e-4, 57.0},
}};
// ... and tau > 1 (tgas_field clamps above tau = 1.197, emitter_field does
// not).
constexpr std::array<Point, 7> kThick = {{
    {1.0e13, 400.0, 2.0, 1.0e-4, kTRad},
    {1.0e15, 450.0, 2.0, 1.0e-4, kTRad},
    {1.0e14, 1500.0, 5.0, 1.0e-5, kTRad},
    {1.0e16, 950.0, 5.0, 1.0e-4, kTRad},
    {1.0e16, 1200.0, 50.0, 1.0e-4, kTRad},
    {1.0e13, 400.0, 2.0, 1.0e-4, 57.0},
    {1.0e15, 950.0, 5.0, 1.0e-4, 57.0},
}};

// [a]
void check_names() {
  // The defaults (Tgas and TgasField before the switch).
  check(ChemParams{}.photo_reverse_field == PhotoReverseField::Mix,
        "ChemParams{}.photo_reverse_field == Mix");
  check(ChemParams{}.grain_balance == GrainBalance::EmitterField,
        "ChemParams{}.grain_balance == EmitterField");
  bool round = true;
  for (const GrainBalance b : arche::kGrainBalanceAll) {
    GrainBalance r = GrainBalance::TgasField;
    round = round && arche::grain_balance_valid(b) &&
            arche::parse_grain_balance(arche::grain_balance_name(b), r) &&
            r == b;
  }
  check(round, "the grain balances that can be chosen: valid, name -> parse round trip");
  GrainBalance gb = GrainBalance::Omukai2005;
  check(arche::parse_grain_balance("EMITTER_FIELD", gb) &&
            gb == GrainBalance::EmitterField,
        "parse_grain_balance is case-insensitive for emitter_field");
  gb = GrainBalance::Omukai2005;
  check(!arche::parse_grain_balance("emitter", gb) &&
            !arche::parse_grain_balance("emitter_field_beta", gb) &&
            gb == GrainBalance::Omukai2005,
        "parse_grain_balance rejects near misses and leaves the output");
  PhotoReverseField pr = PhotoReverseField::Mix;
  bool pr_ok = arche::parse_photo_reverse_field("TGAS", pr) &&
               pr == PhotoReverseField::Tgas &&
               arche::parse_photo_reverse_field("Mix", pr) &&
               pr == PhotoReverseField::Mix;
  check(pr_ok, "parse_photo_reverse_field accepts tgas, mix "
               "(case-insensitive)");
  pr = PhotoReverseField::Mix;
  check(!arche::parse_photo_reverse_field("", pr) &&
            !arche::parse_photo_reverse_field("tgr", pr) &&
            !arche::parse_photo_reverse_field("mixed", pr) &&
            pr == PhotoReverseField::Mix,
        "parse_photo_reverse_field rejects other names and leaves the "
        "output");
  const auto cast = static_cast<PhotoReverseField>(5);
  check(!arche::photo_reverse_field_valid(cast) &&
            std::string(arche::photo_reverse_field_name(cast)) == "invalid",
        "a cast value is invalid");
}

// [b] emitter_field
void check_ef_identity() {
  bool all_below = true, ok1 = true, ok2 = true;
  double worst = 0.0, bound_max = 0.0, xfrac_max = 0.0;
  std::printf("    %-7s %-5s %-6s %-5s %-5s | %-9s %-8s %-8s %-8s %-9s\n",
              "nH", "T", "tau", "Z", "T_rad", "T_gr", "rel(1)", "rel(2)",
              "bound", "Xnet/Lgr");
  auto one = [&](const Point& q) {
    const double column = column_for(GrainBalance::EmitterField, q.nH, q.T, q.tau,
                                     q.Z, q.T_rad, q.T_rad);
    const Out o = run_column(GrainBalance::EmitterField, q.nH, q.T, column, q.Z,
                             q.T_rad, q.T_rad);
    const double rho = rho_of(q.nH);
    const double b = o.beta;
    const double kd = arche::detail::kp_gr(rho, o.T_gr) * q.Z;
    const double kg = o.k_gas;
    const double coll = kSig4 * q.Z * q.nH * funcL(rho, q.T, o.T_gr);
    const double xnet =
        kSig4 * (1.0 - b) * kg * kd / (kg + kd) * (p4(q.T) - p4(o.T_gr));
    const double rhs1 = coll + xnet;
    const double wg = kg / (kg + kd);
    const double J4 = (1.0 - b) * (wg * p4(q.T) + (1.0 - wg) * p4(o.T_gr)) +
                      b * p4(q.T_rad);
    const double rhs2 = coll + kSig4 * kg * (p4(q.T) - J4);
    const double rel1 = std::abs(o.L_gr - rhs1) / std::abs(rhs1);
    const double rel2 = std::abs(o.L_cnt - rhs2) / std::abs(rhs2);
    auto f = [&](double Td) {
      return F_ef(q.nH, q.T, column, q.Z, q.T_rad, kg, Td);
    };
    const double bound = kSig4 * q.Z * dF(f, o.T_gr) * kBisect * o.T_gr;
    const double tol1 = std::max(kTol, 10.0 * bound / std::abs(rhs1));
    const double tol2 = std::max(kTol, 10.0 * bound / std::abs(rhs2));
    all_below = all_below && o.T_gr < q.T;
    ok1 = ok1 && rel1 <= tol1;
    ok2 = ok2 && rel2 <= tol2;
    worst = std::max({worst, rel1 / tol1, rel2 / tol2});
    bound_max = std::max(bound_max, bound / std::abs(rhs1));
    xfrac_max = std::max(xfrac_max, std::abs(xnet / o.L_gr));
    std::printf("    %-7.0e %-5.0f %-6.0e %-5.0e %-5.1f | %-9.3f %-8.1e "
                "%-8.1e %-8.1e %-9.2e\n",
                q.nH, q.T, o.tau, q.Z, q.T_rad, o.T_gr, rel1, rel2,
                bound / std::abs(rhs1), xnet / o.L_gr);
  };
  for (const Point& q : kThin) one(q);
  for (const Point& q : kThick) one(q);
  char buf[240];
  check(all_below, "emitter_field: T_gr < T at all 20 points, tau aimed up "
                   "to 50 (no clamp)");
  check(ok1, "Lambda_gr == 4 sigma [Z n_H L + (1 - beta) kg kd / (kg + kd) "
             "(T^4 - T_gr^4)] within max(1e-9, 10 x bound)");
  check(ok2, "Lambda_gr + Lambda_gas == 4 sigma Z n_H L + 4 sigma kg (T^4 - "
             "J4) within max(1e-9, 10 x bound)");
  std::snprintf(buf, sizeof buf,
                "max rel / tolerance %.3e, max bound %.3e, max |exchange| / "
                "Lambda_gr %.3e",
                worst, bound_max, xfrac_max);
  check(worst <= 1.0, buf);
}

// [c] conservation of the gas emission absorbed by the grains
void check_conservation() {
  bool ef_ok = true;
  int tgf_exceeds = 0, n = 0;
  double ef_max = 0.0;
  for (const Point& q : kThin) {
    const Out o = run(GrainBalance::EmitterField, q.nH, q.T, q.tau, q.Z,
                      q.T_rad, q.T_rad);
    const double b = o.beta;
    const double kd = arche::detail::kp_gr(rho_of(q.nH), o.T_gr) * q.Z;
    const double kg = o.k_gas;
    const double wg = kg / (kg + kd);
    // grains' absorption of the gas emission against the gas emission
    // (both per T^4); compared as products so that kg = 0 is allowed
    const double absorbed = kd * (1.0 - b) * wg;
    ef_ok = ef_ok && absorbed <= (1.0 - b) * kg * (1.0 + 1.0e-12);
    if (kg > 0.0) ef_max = std::max(ef_max, absorbed / kg);
    const Out t = run(GrainBalance::TgasField, q.nH, q.T, q.tau, q.Z, q.T_rad,
                      q.T_rad);
    const double kd_t = arche::detail::kp_gr(rho_of(q.nH), t.T_gr) * q.Z;
    if (kd_t * e1_of(t.tau) > t.k_gas) ++tgf_exceeds;
    ++n;
  }
  for (const Point& q : kThick) {
    const Out o = run(GrainBalance::EmitterField, q.nH, q.T, q.tau, q.Z,
                      q.T_rad, q.T_rad);
    const double b = o.beta;
    const double kd = arche::detail::kp_gr(rho_of(q.nH), o.T_gr) * q.Z;
    const double wg = o.k_gas / (o.k_gas + kd);
    const double absorbed = kd * (1.0 - b) * wg;
    ef_ok = ef_ok && absorbed <= (1.0 - b) * o.k_gas * (1.0 + 1.0e-12);
    if (o.k_gas > 0.0) ef_max = std::max(ef_max, absorbed / o.k_gas);
  }
  char buf[240];
  std::snprintf(buf, sizeof buf,
                "emitter_field: grain absorption of gas emission <= (1 - beta) "
                "x gas emission at all 20 points (max absorbed / emitted %.3e)",
                ef_max);
  check(ef_ok, buf);
  std::snprintf(buf, sizeof buf,
                "tgas_field: kappa_d e1 > kappa_g (grains absorb more than the "
                "gas emits) at %d of %d points with tau <= 1",
                tgf_exceeds, n);
  check(tgf_exceeds > 0, buf);
}

// [d]
void check_limits() {
  char buf[240];
  // tau = 0: beta = 1, emitter_field reduces to kappa (T_gr^4 - T_rad^4) =
  // n_H L, the omukai2005 balance at tau = 0 written differently.
  double tau0_rel = 0.0;
  for (const Point& q : kThin) {
    const Out a = run(GrainBalance::EmitterField, q.nH, q.T, 0.0, q.Z,
                      q.T_rad, q.T_rad);
    const Out o = run(GrainBalance::Omukai2005, q.nH, q.T, 0.0, q.Z, q.T_rad,
                      q.T_rad);
    tau0_rel = std::max({tau0_rel, std::abs(a.T_gr - o.T_gr) / o.T_gr,
                         std::abs(a.L_gr - o.L_gr) / std::abs(o.L_gr)});
  }
  std::snprintf(buf, sizeof buf,
                "tau = 0: emitter_field == omukai2005 in T_gr and Lambda_gr "
                "(max rel %.3e <= 1e-10, 13 points)",
                tau0_rel);
  check(tau0_rel <= 1.0e-10, buf);

  // kappa_g = 0: kappa beta (T_gr^4 - T_rad^4) = n_H L (Omukai 2000 eq. 20
  // with the CMB of Omukai et al. 2005 eq. 5 weighted by beta).
  double kg0_rel = 0.0;
  for (const Point& q : kThin) {
    const double rho = rho_of(q.nH);
    const double column =
        q.tau / (q.Z * arche::detail::kp_gr(rho, q.T_rad));  // depth at the seed
    double c = q.T_rad, tau_c = 0.0, esc_c = 0.0, fact_c = 0.0;
    arche::grtemp_consistent(q.nH, q.T, column, 0.0, q.Z, q.T_rad, arche::kMassPerHConstant,
                             GrainBalance::EmitterField, c, tau_c, esc_c, fact_c);
    auto fc = [&](double Td) {
      const double kp = arche::detail::kp_gr(rho, Td);
      const double tau = q.Z * kp * column;
      const double beta = tau > 1.0 ? 1.0 / (tau * tau) : 1.0;
      return kp * beta * (p4(Td) - p4(q.T_rad)) - q.nH * funcL(rho, q.T, Td);
    };
    const double rc = bisect(fc, 0.5 * q.T_rad, q.T);
    kg0_rel = std::max(kg0_rel, std::abs(c - rc) / rc);
  }
  std::snprintf(buf, sizeof buf,
                "kappa_gas = 0: emitter_field == independent bisection of "
                "kappa beta (T_gr^4 - T_rad^4) = n_H L (max rel %.3e <= 1e-10)",
                kg0_rel);
  check(kg0_rel <= 1.0e-10, buf);

  // emitter_field vs omukai2005 at tau <= 1, z = 0.
  double rel_bo = 0.0;
  for (const Point& q : kThin) {
    if (q.T_rad != kTRad) continue;
    const Out a = run(GrainBalance::EmitterField, q.nH, q.T, q.tau, q.Z,
                      q.T_rad, q.T_rad);
    const Out o = run(GrainBalance::Omukai2005, q.nH, q.T, q.tau, q.Z,
                      q.T_rad, q.T_rad);
    rel_bo = std::max(rel_bo, std::abs(a.T_gr - o.T_gr) / o.T_gr);
  }
  std::snprintf(buf, sizeof buf,
                "tau <= 1, T_rad = 2.725 K: emitter_field T_gr == omukai2005 "
                "T_gr to %.3e <= 1e-6 (they differ by the CMB weight)",
                rel_bo);
  check(rel_bo <= 1.0e-6, buf);
}

// [e] photon reverse field
template <class Model, class Table>
std::vector<double> base_rates(const Table& tbl, double nH, double T,
                               double T_gr, double Z, PhotoReverseField f) {
  ChemParams p{};
  p.T_rad = kTRad;
  p.T_gr_K = T_gr;
  p.Z_metal = Z;
  p.H = 1.0e-3;
  p.H2 = 0.999;
  p.He = kYHe;
  p.photo_reverse_field = f;
  // The mix formula below is that of the reverse loop's coefficients; the
  // level weights of PhotoReverseLevels::populations act after it
  // (tests/photo_reverse_levels.cc).
  p.photo_reverse_levels = arche::PhotoReverseLevels::lte;
  auto k = std::make_unique<std::array<double, 2 * Model::N_react>>();
  arche::compute_base_rates<Model>(nH, T, 2.27, p, tbl, *k,
                                   half_jeans_column(nH, T, 2.27));
  return std::vector<double>(k->begin(), k->end());
}

// The kernel's reaction-side tau on the column that base_rates passes (rho lambda_J / 2)
// and the grain weight w_d of its two opacities (MassPerH::Constant, so the dust factor
// per gram is 1).
double kernel_tau(double nH, double T, double T_gr, double Z, double& w_d) {
  using namespace arche::phys;
  const double rho = nH * arche::kMassPerHConstant * m_p;
  const double lmbd = std::sqrt(pi * k_B * T / (G * 2.27 * m_p * rho));
  const double kg = arche::detail::eval_opacity(T, rho);
  const double kd = arche::detail::kp_gr(rho, T_gr) * Z;
  w_d = kd / (kg + kd);
  return (kg + kd) * rho * (0.5 * lmbd);
}

template <class Model, class Table>
void check_mix_model(const char* name, const Table& tbl) {
  constexpr int N = Model::N_react;
  constexpr int IDX_PH = arche::ReactionTable<Model::N_sp, N>::IDX_PHOTON;
  std::vector<int> photon;
  for (int ire = 0; ire < arche::metal_grain::loop::n_std; ++ire)
    if (tbl.reactions[ire].products[2] == IDX_PH)
      photon.push_back(tbl.reactions[ire].num - 1);
  std::vector<char> is_ph(2 * N, 0);
  for (int n : photon) is_ph[n + N] = 1;

  struct Q {
    double nH, T, T_gr, Z;
  };
  const Q pts[] = {{1.0, 700.0, 10.0, 1.0e-4},   {1.0e4, 300.0, 15.0, 1.0e-3},
                   {1.0e10, 500.0, 40.0, 1.0e-4}, {1.0e11, 1100.0, 280.0, 1.0e-6},
                   {1.0e12, 1200.0, 900.0, 1.0e-4}, {1.0e14, 1500.0, 1400.0, 1.0e-3},
                   // T_gr > T (grains above the gas)
                   {1.0e12, 100.0, 200.0, 1.0e-4},  {1.0e14, 300.0, 600.0, 1.0e-3}};
  bool others = true, formula = true, changed = false, hot_changed = false;
  double worst = 0.0;
  long n_cmp = 0, n_skip = 0, n_bound = 0;
  for (const Q& q : pts) {
    const auto kt = base_rates<Model>(tbl, q.nH, q.T, q.T_gr, q.Z,
                                      PhotoReverseField::Tgas);
    const auto km = base_rates<Model>(tbl, q.nH, q.T, q.T_gr, q.Z,
                                      PhotoReverseField::Mix);
    // independent: the photon reverses of a call at T = T_gr
    const auto ki = base_rates<Model>(tbl, q.nH, q.T_gr, q.T_gr, q.Z,
                                      PhotoReverseField::Tgas);
    double w_d = 0.0, w_i = 0.0;
    const double e1 = e1_of(kernel_tau(q.nH, q.T, q.T_gr, q.Z, w_d));
    const double tau_i = kernel_tau(q.nH, q.T_gr, q.T_gr, q.Z, w_i);
    const double e1i = e1_of(tau_i);
    if (tau_i <= 0.0) {  // the call at T_gr has no photon reverse
      ++n_skip;
      continue;
    }
    for (int i = 0; i < 2 * N; ++i)
      if (!is_ph[i]) others = others && bit_eq(kt[i], km[i]);
    for (int n : photon) {
      if (kt[n] == 0.0) {
        formula = formula && km[n + N] == 0.0;
        continue;
      }
      const double kfK_r = (ki[n] > 0.0) ? ki[n + N] / e1i : 0.0;
      double X = e1 * kfK_r;
      if (q.T_gr < q.T && X > kt[n + N]) {
        X = kt[n + N];
        ++n_bound;
      }
      const double expect = (1.0 - w_d) * kt[n + N] + w_d * X;
      const double scale = std::max(std::abs(expect), 1.0e-300);
      const double rel = std::abs(km[n + N] - expect) / scale;
      if (km[n + N] != kt[n + N]) {
        changed = true;
        if (q.T_gr > q.T) hot_changed = true;
      }
      if (expect > 0.0) {
        worst = std::max(worst, rel);
        formula = formula && rel <= 1.0e-12;
        ++n_cmp;
      } else {
        formula = formula && km[n + N] <= 1.0e-300;
      }
    }
  }
  char buf[260];
  check(others, std::string(name) +
                    ": mix leaves every non-photon-reverse coefficient bit "
                    "for bit (8 states, 2 with T_gr > T)");
  std::snprintf(buf, sizeof buf,
                "%s: photon reverses == (1 - w_d) k(tgas) + w_d e1 k_f(T_gr) "
                "K(T_gr) from a call at T = T_gr (%zu reactions, %ld "
                "comparisons, %ld states skipped, bound reached %ld times, "
                "max rel %.3e <= 1e-12)",
                name, photon.size(), n_cmp, n_skip, n_bound, worst);
  check(formula && changed, buf);
  check(hot_changed, std::string(name) +
                         ": T_gr > T: mix changes the photon reverses (the "
                         "formula applies)");

  // T_gr == T: nothing changes.
  const auto a = base_rates<Model>(tbl, 1.0e15, 1300.0, 1300.0, 1.0e-4,
                                   PhotoReverseField::Tgas);
  const auto b = base_rates<Model>(tbl, 1.0e15, 1300.0, 1300.0, 1.0e-4,
                                   PhotoReverseField::Mix);
  bool same = true;
  for (int i = 0; i < 2 * N; ++i) same = same && bit_eq(a[i], b[i]);
  check(same, std::string(name) + ": T_gr == T: mix == tgas bit for bit");
}

template <class Model, class Table>
void check_mix_grid(const char* name, const Table& tbl) {
  constexpr int N = Model::N_react;
  long n = 0, bad = 0, guard = 0, bound = 0;
  constexpr int IDX_PH = arche::ReactionTable<Model::N_sp, N>::IDX_PHOTON;
  for (double nH : {1.0, 1.0e4, 1.0e8, 1.0e12, 1.0e16})
    for (double T : {120.0, 300.0, 700.0, 1500.0, 5000.0})
      for (double T_gr : {2.73, 5.0, 10.0, 30.0, 100.0, 299.0, 1000.0}) {
        if (T_gr >= T) continue;
        const auto k = base_rates<Model>(tbl, nH, T, T_gr, 1.0e-4,
                                         PhotoReverseField::Mix);
        const auto ki = base_rates<Model>(tbl, nH, T_gr, T_gr, 1.0e-4,
                                          PhotoReverseField::Tgas);
        const auto kt = base_rates<Model>(tbl, nH, T, T_gr, 1.0e-4,
                                          PhotoReverseField::Tgas);
        double w_unused = 0.0;
        const double tau_t = kernel_tau(nH, T, T_gr, 1.0e-4, w_unused);
        const double tau_i = kernel_tau(nH, T_gr, T_gr, 1.0e-4, w_unused);
        for (double v : k) {
          ++n;
          if (!std::isfinite(v) || v < 0.0) ++bad;
        }
        // forward photon coefficients at T_gr that the guard would drop
        for (int ire = 0; ire < arche::metal_grain::loop::n_std; ++ire)
          if (tbl.reactions[ire].products[2] == IDX_PH) {
            const int r = tbl.reactions[ire].num - 1;
            const double kf = ki[r];
            if (!std::isfinite(kf) || kf < 0.0) ++guard;
            // k_f(T_gr) K(T_gr) > k_f(T) K(T): the monotone bound would act
            if (tau_t > 0.0 && tau_i > 0.0 && kt[r] > 0.0 &&
                ki[r + N] / e1_of(tau_i) >
                    kt[r + N] / e1_of(tau_t) * (1.0 + 1.0e-12))
              ++bound;
          }
      }
  char buf[320];
  std::snprintf(buf, sizeof buf,
                "%s: mix coefficients finite and >= 0 on the (nH, T, T_gr) "
                "grid (%ld values, %ld bad); forward photon coefficients at "
                "T_gr not finite or < 0: %ld; monotone bound reached: %ld",
                name, n, bad, guard, bound);
  check(bad == 0, buf);
}

void check_minimal_gather(const arche::MetalGrainTable& mt) {
  const auto mn = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(mt));
  constexpr int Nf = arche::metal_grain::N_react;
  constexpr int Nc = arche::Nakauchi2021_Minimal::N_react;
  const auto full = base_rates<arche::Nakauchi2021>(mt, 1.0e11, 800.0, 50.0,
                                                    1.0e-4,
                                                    PhotoReverseField::Mix);
  const auto comp = base_rates<arche::Nakauchi2021_Minimal>(
      *mn, 1.0e11, 800.0, 50.0, 1.0e-4, PhotoReverseField::Mix);
  bool gath = true;
  int s = 0;
  for (int full_num : arche::metal_grain::net::kMetalMinimalKeep) {
    gath = gath && bit_eq(comp[s + Nc], full[full_num - 1 + Nf]);
    ++s;
  }
  check(gath, "Nakauchi2021_Minimal gathers the full model's mix reverses "
              "bit for bit");
}

// The two branches of the grain term that the grids above do not reach, each at a
// fixed reaction and state of the full model (Z, the column rho lambda_J / 2):
//   cap  — row 812, Li + H -> LiH + photon (k_f = 1.4e-20 T^-0.9 exp(-T / 7000 K)
//          cm^3 s^-1, falling with T), n_H = 1e16 cm^-3, T = 2e4 K, T_gr = 1400 K,
//          Z = 1: the uncapped e1 k_f(T_gr) K(T_gr) exceeds the Tgas reverse
//          e1 k_f(T) K(T), so the term is the Tgas reverse and
//          k_rev(mix) = (1 - w_d) k_rev(tgas) + w_d k_rev(tgas);
//   zero — row 54, D + H -> HD + photon, n_H = 1e12 cm^-3, T = 5000 K, T_gr = 10 K,
//          Z = 1e-3: k_f(T_gr) = 0 (the call at T = T_gr returns 0), so the term is 0
//          and k_rev(mix) = (1 - w_d) k_rev(tgas).
// The grain weight is w_d = 0.094 and 0.39 (both opacities positive), so the checks
// also test the weighting.  The uncapped value is taken from an independent call at T =
// T_gr (its reverse divided by its own e1), as in check_mix_model.  The compact
// model gathers the full model's reverses bit for bit at both states.
void check_mix_branches(const arche::MetalGrainTable& mt) {
  using Model = arche::Nakauchi2021;
  constexpr int N = Model::N_react;
  char buf[320];
  {  // cap
    constexpr double nH = 1.0e16, T = 2.0e4, T_gr = 1400.0, Z = 1.0;
    constexpr int r = 812 - 1;
    const auto kt = base_rates<Model>(mt, nH, T, T_gr, Z, PhotoReverseField::Tgas);
    const auto km = base_rates<Model>(mt, nH, T, T_gr, Z, PhotoReverseField::Mix);
    const auto ki = base_rates<Model>(mt, nH, T_gr, T_gr, Z, PhotoReverseField::Tgas);
    double w_d = 0.0, w_i = 0.0;
    const double e1 = e1_of(kernel_tau(nH, T, T_gr, Z, w_d));
    const double e1i = e1_of(kernel_tau(nH, T_gr, T_gr, Z, w_i));
    const double X = e1 * ki[r + N] / e1i;  // uncapped e1 k_f(T_gr) K(T_gr)
    const double capped = (1.0 - w_d) * kt[r + N] + w_d * kt[r + N];
    const double uncapped = (1.0 - w_d) * kt[r + N] + w_d * X;
    const double rel = std::abs(km[r + N] - capped) / capped;
    std::snprintf(buf, sizeof buf,
                  "cap, row 812 (n_H = %.0e, T = %.0f K, T_gr = %.0f K, w_d = %.6f): "
                  "uncapped term / Tgas reverse = %.4f > 1.001; mix == capped "
                  "within %.3e <= 1e-12; uncapped mix would differ by %.3e",
                  nH, T, T_gr, w_d, X / kt[r + N], rel,
                  std::abs(uncapped - capped) / capped);
    check(kt[r] > 0.0 && kt[r + N] > 0.0 && X > 1.001 * kt[r + N] && w_d > 0.01 &&
              w_d < 0.99 && rel <= 1.0e-12,
          buf);
  }
  {  // zero
    constexpr double nH = 1.0e12, T = 5000.0, T_gr = 10.0, Z = 1.0e-3;
    constexpr int r = 54 - 1;
    const auto kt = base_rates<Model>(mt, nH, T, T_gr, Z, PhotoReverseField::Tgas);
    const auto km = base_rates<Model>(mt, nH, T, T_gr, Z, PhotoReverseField::Mix);
    const auto ki = base_rates<Model>(mt, nH, T_gr, T_gr, Z, PhotoReverseField::Tgas);
    double w_d = 0.0;
    const double tau = kernel_tau(nH, T, T_gr, Z, w_d);
    const double expect = (1.0 - w_d) * kt[r + N];
    const double scale = std::max(kt[r + N], 1.0e-300);
    std::snprintf(buf, sizeof buf,
                  "zero, row 54 (n_H = %.0e, T = %.0f K, T_gr = %.0f K, tau = %.3e, "
                  "w_d = %.6f): k_f(T) = %.3e, k_f(T_gr) = %.3e; mix reverse %.3e == "
                  "(1 - w_d) x Tgas reverse %.3e (|diff| / Tgas = %.3e <= 1e-12)",
                  nH, T, T_gr, tau, w_d, kt[r], ki[r], km[r + N], expect,
                  std::abs(km[r + N] - expect) / scale);
    check(kt[r] > 0.0 && ki[r] == 0.0 && kt[r + N] > 0.0 && tau > 0.0 &&
              w_d > 0.01 && w_d < 0.99 &&
              std::abs(km[r + N] - expect) <= 1.0e-12 * scale,
          buf);
  }
  // The compact model at the two states.
  const auto mn = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(mt));
  constexpr int Nc = arche::Nakauchi2021_Minimal::N_react;
  struct S {
    double nH, T, T_gr, Z;
  };
  bool gath = true;
  for (const S& q : {S{1.0e16, 2.0e4, 1400.0, 1.0}, S{1.0e12, 5000.0, 10.0, 1.0e-3}}) {
    const auto full = base_rates<Model>(mt, q.nH, q.T, q.T_gr, q.Z,
                                        PhotoReverseField::Mix);
    const auto comp = base_rates<arche::Nakauchi2021_Minimal>(
        *mn, q.nH, q.T, q.T_gr, q.Z, PhotoReverseField::Mix);
    int s = 0;
    for (int full_num : arche::metal_grain::net::kMetalMinimalKeep) {
      gath = gath && bit_eq(comp[s + Nc], full[full_num - 1 + N]);
      ++s;
    }
  }
  check(gath, "Nakauchi2021_Minimal gathers the full model's mix reverses bit for "
              "bit at the cap and zero states");
}

// [f]
constexpr double kShortDt = 1.0e-3;  // [s], leaves the gas temperature in place
constexpr double kShortTol = 1.0e-9;
// The smaller atomic fraction limits the initial adsorption transient in the
// BDF fixture. It counts H and H+ per H nucleus.
constexpr double kAtomicH = 1.0e-4;

template <class Model>
std::array<double, Model::N_sp> wiring_abundances(double atomic_h) {
  using Sp = typename Model::Sp;
  std::array<double, Model::N_sp> y{};
  // A little ionisation: a cell with no charged species at all has nothing for the
  // charge row to act on once rounding creates an electron, and the step is refused
  // at zeta = 0.
  y[Sp::Hp] = y[Sp::e] = 1.0e-8;
  y[Sp::H] = atomic_h - y[Sp::Hp];
  y[Sp::H2] = (1.0 - atomic_h) / 2.0;
  y[Sp::He] = kYHe;
  return y;
}

template <class Model>
std::unique_ptr<arche::ChemCell<Model>> wiring_cell(double atomic_h) {
  auto cell = std::make_unique<arche::ChemCell<Model>>();
  cell->state.nH = 1.0e11;
  cell->state.T_K = 600.0;
  cell->state.mu = 2.27;
  cell->state.y = wiring_abundances<Model>(atomic_h);
  return cell;
}

template <class Model, class Table>
void check_wiring(const char* name, const Table& tbl, PhotoReverseField field) {
  constexpr double nH = 1.0e11, T = 600.0, Z = 1.0e-4, T_gr0 = 50.0;
  const GrainBalance b = GrainBalance::EmitterField;
  const double column = column_for(b, nH, T, 0.05, Z, kTRad, T_gr0);
  ChemParams p{};
  p.T_rad = kTRad;
  p.T_gr_K = T_gr0;
  p.Z_metal = Z;
  p.grain_balance = b;
  p.photo_reverse_field = field;
  arche::ChemShielding sh{};
  sh.cnt_column = column;
  const Out d = run_column(b, nH, T, column, Z, kTRad, T_gr0);
  arche::integ::Radiative rad;
  arche::integ::continuum_at<Model>(nH, T, p, sh, rad);
  // continuum_at goes through the library's out-of-line copy of the solve and the
  // reference is the inline solve compiled here; the library is built with
  // ARCHE_MARCH and the tests are not, so the two may be contracted into FMA
  // differently (grain_balance_option.cc [e]).  Compared within 1e-10 relative.
  constexpr double kWiringTol = 50.0 * 2.0 * kBisect;
  bool same_cnt = true;
  double worst_cnt = 0.0;
  const double got[3] = {rad.T_gr, rad.gr, rad.tau};
  const double want[3] = {d.T_gr, d.L_gr, d.tau};
  for (int i = 0; i < 3; ++i) {
    const double rel =
        std::abs(got[i] - want[i]) / std::max(std::abs(want[i]), 1.0e-300);
    worst_cnt = std::max(worst_cnt, rel);
    same_cnt = same_cnt && rel <= kWiringTol;
  }
  char cbuf[200];
  std::snprintf(cbuf, sizeof cbuf,
                "%s: continuum_at == the solve within %.0e relative (largest "
                "%.3e), emitter_field",
                name, kWiringTol, worst_cnt);
  check(same_cnt, cbuf);
  auto cell = wiring_cell<Model>(1.0e-3);
  const arche::ChemFullRates r =
      arche::chem_full_step<Model>(*cell, kShortDt, p, sh, tbl);
  const double worst =
      std::max(std::abs(r.T_gr_K - d.T_gr) / d.T_gr,
               std::abs(r.Lambda_gr - d.L_gr) / std::abs(d.L_gr));
  char buf[240];
  std::snprintf(buf, sizeof buf,
                "%s: chem_full_step (dt = %.0e s, emitter_field%s) T_gr_K and "
                "Lambda_gr within %.3e <= %.0e of the solve",
                name, kShortDt,
                field == PhotoReverseField::Mix ? ", mix" : "", worst, kShortTol);
  check(!r.solver_failed && worst <= kShortTol, buf);
}

// Mix over an interval that BDF2 takes over (dt long enough that backward Euler
// makes at least three attempts, the hand-over condition of solve/bdf.h): with each
// integrator, the end state with mix differs from the one with tgas, and with BDF2
// both calls accepted a BDF step.
// One BDF chord step (bdf::solve_step, the step of Integrator::BackwardEulerBDF2
// after the hand-over) from the state of the wiring cell, first order, width h,
// with the parameters p.  The inputs other than p are the same for every call.
template <class Model, class Table>
arche::bdf::NewtonResult<Model> bdf_chord_step(const Table& tbl,
                                               const ChemParams& p,
                                               const arche::ChemShielding& sh,
                                               double h) {
  const auto y = wiring_abundances<Model>(kAtomicH);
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

template <class Model, class Table>
void check_mix_integrators(const char* name, const Table& tbl) {
  constexpr double nH = 1.0e11, T = 600.0, Z = 1.0e-4, T_gr0 = 50.0;
  constexpr double kLongDt = 1.0e10;  // [s]
  const double column =
      column_for(GrainBalance::TgasField, nH, T, 0.05, Z, kTRad, T_gr0);
  arche::ChemShielding sh{};
  sh.cnt_column = column;
  for (const arche::Integrator integ :
       {arche::Integrator::BackwardEuler, arche::Integrator::BackwardEulerBDF2}) {
    const bool bdf2 = integ == arche::Integrator::BackwardEulerBDF2;
    double dy_max = 0.0;
    std::vector<double> y0;
    bool ok = true;
    int handovers[2] = {0, 0};
    int bdf_steps[2] = {0, 0};
    for (int k = 0; k < 2; ++k) {
      ChemParams p{};
      p.T_rad = kTRad;
      p.T_gr_K = T_gr0;
      p.Z_metal = Z;
      p.integrator = integ;
      p.grain_balance = GrainBalance::TgasField;  // the balance of `column`
      p.photo_reverse_field =
          k == 0 ? PhotoReverseField::Tgas : PhotoReverseField::Mix;
      auto cell = wiring_cell<Model>(kAtomicH);
      const arche::ChemFullRates r =
          arche::chem_full_step<Model>(*cell, kLongDt, p, sh, tbl);
      ok = ok && !r.solver_failed;
      handovers[k] = r.status.bdf_handovers;
      bdf_steps[k] = r.status.bdf_steps;
      if (k == 0) {
        y0.assign(cell->state.y.begin(), cell->state.y.end());
      } else {
        for (std::size_t i = 0; i < y0.size(); ++i) {
          const double a = y0[i], b = cell->state.y[i];
          if (a > 1.0e-20 || b > 1.0e-20)
            dy_max = std::max(dy_max, std::abs(b - a) / std::max(a, b));
        }
      }
    }
    char buf[300];
    std::snprintf(buf, sizeof buf,
                  "%s, %s (dt = %.0e s, BDF handovers %d / %d, steps %d / %d): mix changes the end "
                  "state (max relative |dy| %.3e > 1e-9 over y > 1e-20)",
                  name, bdf2 ? "bdf2" : "be", kLongDt, handovers[0], handovers[1],
                  bdf_steps[0], bdf_steps[1], dy_max);
    check(ok && dy_max > 1.0e-9 &&
              (!bdf2 || (handovers[0] == 1 && handovers[1] == 1 &&
                         bdf_steps[0] > 0 && bdf_steps[1] > 0)),
          buf);
  }

  // The BDF chord step itself (bdf::solve_step) with tgas twice and with mix: the
  // repeated tgas step is bit for bit the same, the mix step differs in y.
  constexpr double kChordH = 10.0;  // [s], resolves the initial surface transient
  ChemParams p{};
  p.T_rad = kTRad;
  p.T_gr_K = T_gr0;
  p.Z_metal = Z;
  p.grain_balance = GrainBalance::TgasField;
  p.photo_reverse_field = PhotoReverseField::Tgas;
  const auto a = bdf_chord_step<Model>(tbl, p, sh, kChordH);
  const auto a2 = bdf_chord_step<Model>(tbl, p, sh, kChordH);
  p.photo_reverse_field = PhotoReverseField::Mix;
  const auto m = bdf_chord_step<Model>(tbl, p, sh, kChordH);
  bool same = a.ok && a2.ok && bit_eq(a.T, a2.T);
  // A relative change of 1e-9 is over four million double-precision epsilons.
  // The abundance floor keeps roundoff in trace species out of the comparison.
  constexpr double kMinChordChange = 1.0e-9;
  double dy_max = 0.0;
  for (int i = 0; i < Model::N_sp; ++i) {
    same = same && bit_eq(a.y[i], a2.y[i]);
    const double scale = std::max(a.y[i], m.y[i]);
    if (scale > 1.0e-20)
      dy_max = std::max(dy_max, std::abs(m.y[i] - a.y[i]) / scale);
  }
  char cbuf[240];
  std::snprintf(cbuf, sizeof cbuf,
                "%s: bdf::solve_step (h = %.0e s, solved %d %d %d): tgas repeated "
                "bit for bit, mix changes y (max relative |dy| %.3e > %.0e over y > 1e-20)",
                name, kChordH, int(a.ok), int(a2.ok), int(m.ok), dy_max, kMinChordChange);
  check(same && m.ok && dy_max > kMinChordChange, cbuf);
}

template <class Model, class Table>
void check_invalid_photo(const char* name, const Table& tbl) {
  using Sp = typename Model::Sp;
  auto cell = std::make_unique<arche::ChemCell<Model>>();
  cell->state.nH = 1.0e4;
  cell->state.T_K = 100.0;
  cell->state.mu = 2.27;
  cell->state.y[Sp::H] = 0.999;
  cell->state.y[Sp::He] = kYHe;
  ChemParams p{};
  p.T_rad = kTRad;
  p.T_gr_K = 10.0;
  p.Z_metal = 1.0e-4;
  p.photo_reverse_field = static_cast<PhotoReverseField>(5);
  bool threw = false;
  try {
    arche::chem_full_step<Model>(*cell, 1.0e3, p, arche::ChemShielding{}, tbl);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  check(threw, std::string(name) + ": chem_full_step rejects a cast "
                                   "photo_reverse_field");
}

}  // namespace

int main() {
  const std::string h5 = "data/metal_grain.h5";
  try {
    std::printf("[a] defaults, names, invalid values\n");
    check_names();

    std::printf("[b] emitter_field energy identities\n");
    check_ef_identity();

    std::printf("[c] conservation of the absorbed gas emission\n");
    check_conservation();

    std::printf("[d] limits\n");
    check_limits();

    std::printf("[e] photon reverse field\n");
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table(h5));
    check_mix_model<arche::Nakauchi2021>("Nakauchi2021", *mt);
    check_mix_grid<arche::Nakauchi2021>("Nakauchi2021", *mt);
    check_minimal_gather(*mt);
    check_mix_branches(*mt);

    std::printf("[f] wiring and invalid values through the kernel\n");
    check_wiring<arche::Nakauchi2021>("Nakauchi2021", *mt,
                                      PhotoReverseField::Mix);
    check_mix_integrators<arche::Nakauchi2021>("Nakauchi2021", *mt);
    {
      const auto mn =
          std::make_unique<arche::metal_grain_minimal::MinimalTable>(
              arche::make_metal_minimal_table(*mt));
      check_wiring<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *mn,
                                                PhotoReverseField::Mix);
      check_mix_integrators<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal",
                                                         *mn);
    }
    check_invalid_photo<arche::Nakauchi2021>("Nakauchi2021", *mt);
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL",
              g_failures, g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
