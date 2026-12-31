// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// integrator.h — error-controlled backward Euler for the species AND the internal
// energy (the model's equations are unchanged; only their discretisation lives here).
//
// One step solves, for x = (y, tau = T/T_in),
//   F_i = y_i - y0_i - h r_i(y, T)                                        (i < N)
//   F_N = [ e(y,T) - e0 + h (L_chem + (L_rad(x0) + L_rad(x))/2 - Gamma_CR) ] / e0
// with one damped Newton (Deuflhard's natural monotonicity test: the simplified Newton
// correction at the trial point, measured with the current Jacobian, must shrink; a
// residual-norm line search stalls at nH >~ 1e17, where three-body rates make the
// species residual strongly nonlinear in y). e(y,T) is the EOS specific internal energy
// (thermo::specific_internal_energy), so a host inverting e0 - h*Lambda_net with the same
// EOS recovers T. L_rad (line + continuum) enters as the mean of its start- and end-state
// values: at the highest densities the fully implicit and the explicit forms err by a
// couple of percent in opposite directions, the mean by a few tenths of one.
// Except across T_rad. Every radiative term but Ly-alpha (lines against the background
// occupation, continua against T_rad^4) vanishes at T = T_rad and has the sign of
// T - T_rad, so radiation alone moves T towards T_rad and never across it. Ly-alpha
// (cooling_molecular.h, no background term) is positive at T_rad, but its factor
// exp(-1.18348e5 K / T) is 0 in double precision at T_rad = 57 K (z = 20), 1e-57 at 902 K
// (z = 330) and 7e-18 at 3e3 K, where the term is at most 2.1e-12 y_e y_H n_H erg g^-1
// s^-1 (n_H in cm^-3, zero above 1e10): for T_rad <~ 3e3 K it shifts the zero of L_rad
// below T_rad by a negligible amount, and it enters with the other lines. The exception
// is GrainBalance::Omukai2005, whose grain term keeps the CMB remainder
// kappa T_rad^4 (exp(-tau) - beta) < 0 (cooling/cooling_grain.h): it heats the gas at
// T_rad, so the zero of L_rad lies above T_rad and radiation may carry T across it.
// The mean is not L-stable. With s = dL_rad/dT and a = h s / (2 de/dT) on the start's
// side of T_rad (a0) and on the other side (a1), L_rad alone and linear on each side, a
// step ends at
//   T - T_rad = (T0 - T_rad) (1 - a0) / (1 + a1),
// which lies across T_rad where a0 > 1. The step-doubling estimate refuses only a part of
// these steps. Where a0, a1 >> 1 the end is at -(s0/s1) (T0 - T_rad) for every h, but the
// second half step returns to the start's side, so the pair differs from the full step by
// more than the crossing. Where a0 >> 1 >> a1 the end is at -a0 (T0 - T_rad), and the
// pair goes half as far. A crossing small enough for the tolerance passes in both cases.
// A large one passes where L_rad is flat just beyond T_rad and steep further away, for
// the h at which the full step and the pair both stop at the steep part.
// GrainBalance::TgasField at tau_cnt >~ 1 has this form: T_gr = T_gas above T_rad,
// T_gr = T_rad just below it (s = 4e2 and 8e-3 erg g^-1 s^-1 K^-1 at n_H = 7e5 cm^-3,
// T_rad = 57 K) and T_gr < T_rad from T_rad - 0.83 K down, where steps from
// T_rad + 0.007 K ended.
// A step whose end lies on the other side of T_rad than its start is therefore solved
// again with L_rad at the end state alone (backward Euler, L-stable; with L_rad(T_rad) =
// 0 and the energy increasing in T its radiative part cannot cross T_rad), in be_step
// and saha_step. Chemistry heat and CR heating, which enter at the end state anyway,
// may still carry T across T_rad. When that re-solve fails, the attempt is refused and
// shortened like any failed solve, rather than kept with the mean's end state, which lies
// across T_rad. SolveStatus counts the re-solves and their failures.
// The test sees only T_rad. Where heating puts the equilibrium T_eq of the step above
// T_rad, the mean can overshoot T_eq by the same mechanism without crossing T_rad; that
// costs accuracy in T (as it always did), not the bound T >= T_rad of radiation alone.
// Everything the right-hand side depends on is evaluated at the iterate: the rate
// coefficients' LTE mix (p_loc), the UV-shielding inputs of the grain models and the
// mean molecular weight come from the iterate's y; the continuum channel from its T
// (and, with ChemParams::cont_emission = abundances or abundances_tau, the gas
// continuum emission from its y as well: lines_at).
// The continuum depth follows the iterate's T through the column mass
// ChemShielding::cnt_column (tau = k_gas(T) * column for gas-only models, with k_gas
// the table's or, under abundances_tau, sqrt(kappa_P kappa_R) at the iterate's y times
// the thin-side weight cont_thin_weight, 0 where the bound of the depth is below
// kTauThin0 (cooling/gas_opacity.h, evaluated in lines_at); for grain
// models tau and the grain temperature are solved together, grtemp_consistent); a zero
// column is optically thin. The grain temperature T_gr(T) -- which the grain rate
// coefficients and the grain continuum read -- depends on T and not on y, so the
// Jacobian's temperature column carries it. The metal fine-structure lines' escape
// probabilities are solved at the iterate (cooling/cooling_molecular.h), each evaluation
// warm-started from the escape state at the step's start, so the residual is a function
// of the iterate only.
//
// Convergence: the weighted RMS of the Newton correction,
//   w = sqrt( (sum_i (dy_i/(atol + rtol|y_i|))^2 + (dT/(rtol_T T))^2) / (N+1) ),
// is at most kNewtonKappa. After a damped update the full correction is the simplified
// Newton correction at the trial point: the damped update's own size says nothing about
// the distance to the root. There is no absolute threshold: an absolute one cannot
// resolve abundances spread over 50 decades. The correction is measured before the
// positivity clamp (a component the correction would make negative goes to 0.1 of its
// value instead): the clamped update is short, but the iterate is no closer to a root
// -- a component at 0 stays at 0 under the clamp, even where the root is positive -- so
// a clamp alone never makes a solve converge. Such a solve fails and the step is
// shortened, rather than ending on a state that is not a root.
// The same holds where the line search stalls (no damped update reduces the residual, so
// the iterate has not moved): the iterate is accepted only if the full correction at it,
// measured before the clamp, is at most kNewtonKappa; otherwise the solve fails with
// SolveFailure::line_search (see the stall branch in coupled_step).
// A correction measures the distance to a root only while the residual keeps the slope
// its matrix was built with. The grain-surface coefficients have kinks at one monolayer
// (coverage_side), so a correction converges a solve only if both its ends and the point
// of its matrix lie on the same side of each kink; otherwise the matrix is built again at
// the correction's end, and after kMaxKinkCrossings of them the solve fails with
// SolveFailure::line_search. Without this rule the last monolayer of water ice, whose
// desorption is slow above the kink and fast below it, was held where no root is.
//
// Error control: step doubling. Each attempt solves one step of width h and two of h/2
// from the same start; the pair's end state is kept and its local error is taken as the
// weighted RMS of the difference (backward Euler's local error is C h^2, so the pair's
// error is the difference). Both paths are L-stable and land on the quasi-steady state of
// the fast species, so the estimate stays small where the true error is small -- which
// the Taylor-based (filtered) estimate does not do: at high density it exceeds the true
// error by more than 1e7. h_new = h * clamp(0.9/sqrt(err), .2, 5).
//
// The option ChemParams::integrator = BackwardEulerBDF2 continues a call that backward
// Euler does not finish in a few attempts with variable-step BDF: solve/bdf.h. It uses
// this file's residual, Jacobian and Newton matrix (Context, evaluate,
// assemble_newton_matrix).
//
// Fallback: where the coupled Newton fails -- in particular across a temperature at
// which the model's right-hand side jumps (rate laws gated at 1000 K, fits switched
// piecewise), so that the coupled system has no root -- the step is solved with the
// species at a fixed trial temperature and the energy equation as a bracketed root in T
// (fixed_T_step). The same step-doubling estimate applies to it. Where the bracket closes
// on such a jump and the right-hand sides on its two sides point at it, the step ends on
// the jump with the composition that mixes the two one-sided solutions so that the energy
// equation holds (bracketed_T_step).
//
// Lyman-Werner photodissociation / photodetachment (ChemShielding::J_LW21 > 0): in the
// network steps, first-order sinks in the rates and the Jacobian (add_lw_sinks), at
// fixed specific internal energy -- their part of dy does not enter the chemistry heat.
//
// Per accepted step: the element/charge projection (conservation::project), then the
// operator-split photo channels: X-ray, and LW after a Saha step (whose composition is
// the Saha state). The split channels change y at fixed specific internal energy (plus
// X-ray heating), so the step's end temperature is re-derived from the EOS afterwards;
// the returned Lambda_net is the interval mean the caller's e update needs.
//
// Grain evaporation (grain models; solve/grain_evaporation.h): the interval's release
// enters each step as constant rates (the part of dy that is not chemistry) and as
// first-order sinks of the grain species (in the rates and the Jacobian).
//
// Saha regime (above ChemParams::saha_threshold_nH and kSahaMinT; with non-thermal
// ionisation, only as ChemParams::saha_nonthermal_tol allows): the composition is the
// model's Saha state at T and the step solves the same energy equation for T alone
// (saha_step).
//
// Scope: every model. Continuum from the opacity table: grain + gas
// (cnt_cool_metal_consistent) for the grain models, gas (cnt_cool) otherwise; at the
// cell's abundances (ContEmission): grain_continuum and cnt_cool_abund. Lines:
// H2/HD/Ly-alpha from line_cool, and for the metal models the metal lines and
// Ly-alpha from line_cool_metal.
// ---------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <type_traits>

#ifdef ARCHE_USE_EIGEN
#include <Eigen/Dense>
#endif

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "cooling/cooling.h"
#include "cooling/cooling_grain.h"      // cnt_cool_metal(_consistent)
#include "cooling/cooling_molecular.h"  // line_cool_metal, EscapeState
#include "cooling/gas_opacity.h"        // gas_mean_opacity_abund
#include "core/state.h"
#include "kinetics/rates.h"   // detail::eval_opacity
#include "solve/chemreact.h"  // compute_chemistry_cooling, saha_nonthermal_shift
#include "solve/conservation.h"
#include "solve/grain_evaporation.h"
#include "thermo/eos.h"

namespace arche {
namespace integ {

constexpr int kMaxNewton = 50;
constexpr int kMaxBacktracks = 30;
constexpr double kMaxRelativeTStep = 0.2;  // |dT|/T per Newton iteration
constexpr double kNewtonKappa = 0.1;  // weighted RMS of a converged correction
constexpr double kFdT = 1.0e-6;       // relative temperature FD step
constexpr double kFdYRel = 1.0e-7;    // relative abundance FD step (energy row)
constexpr double kFdYFloor =
    1.0e-12;  // absolute floor of the abundance FD scale
constexpr double kSafety = 0.9;
constexpr double kGrowMax = 5.0;
constexpr double kShrinkMin = 0.2;
constexpr double kShrinkFail = 0.25;  // after a failed solve
constexpr double kRootRelTol =
    1.0e-14;  // bracketed temperature root: relative width
constexpr double kJumpResidual =
    1.0e-10;  // energy residual / e0 that marks a jump

struct Tolerance {
  double rtol, atol, rtol_T;
};

// mH: m_H / m_p of the call (ChemParams::mass_factor_per_h_nucleus).
template <class Model>
double eos_energy(const std::array<double, Model::N_sp>& y, double T,
                  double mH) {
  return thermo::specific_internal_energy(
      thermo::make_eos_composition<Model>(y, mH), T);
}

// CR ionisation heating [erg g^-1 s^-1] from the reaction-rate cache of compute_rates.
template <class Model>
double cr_heating(const std::array<double, 2 * Model::N_react>& var,
                  double mH) {
  double rate_CR = 0.0;
  for (int i = Model::cr_heat_var_begin; i < Model::cr_heat_var_end; ++i)
    rate_CR += var[i];
  return 3.4 * phys::eV_to_erg * rate_CR / (mH * phys::m_p);
}

// Dense LU with partial pivoting, kept so several right-hand sides can reuse it.
// factor() is false where a pivot is zero or not finite.  With ARCHE_USE_EIGEN it is
// Eigen's PartialPivLU (the same pivoting rule, a blocked factorisation); otherwise the
// loops below, which swap WHOLE rows (multipliers included, as LAPACK's getrf does), so
// solve() applies the row interchanges to b first, in order, and only then the
// unit-lower forward substitution.
// alignas(64): with M odd the Eigen matrix is not a fixed-size vectorisable type, so
// its storage gets no alignment of its own and Eigen's kernels choose their loop split
// (hence the order of their sums) from the run-time address. Aligned here, that address
// is the same modulo 64 in every run, whatever the stack layout.
template <int M>
class alignas(64) DenseLU {
 public:
  // coverage_side at the point a Newton matrix was built at, set by the code that builds
  // it: kept here so that it stays with a matrix that later steps reuse.
  unsigned side = 0;

  bool factor(const std::array<double, M * M>& A) {
#ifdef ARCHE_USE_EIGEN
    lu_.compute(Eigen::Map<const Eigen::Matrix<double, M, M, Eigen::RowMajor>>(
        A.data()));
    const auto& lu = lu_.matrixLU();
    for (int i = 0; i < M; ++i)
      if (!(std::abs(lu(i, i)) > 0.0) || !arche::is_finite(lu(i, i))) return false;
    return true;
#else
    A_ = A;
    for (int c = 0; c < M; ++c) {
      int p = c;
      for (int r = c + 1; r < M; ++r)
        if (std::abs(A_[r * M + c]) > std::abs(A_[p * M + c])) p = r;
      piv_[c] = p;
      if (!(std::abs(A_[p * M + c]) > 0.0) || !arche::is_finite(A_[p * M + c]))
        return false;
      if (p != c)
        for (int k = 0; k < M; ++k) std::swap(A_[c * M + k], A_[p * M + k]);
      for (int r = c + 1; r < M; ++r) {
        A_[r * M + c] /= A_[c * M + c];
        const double f = A_[r * M + c];
        if (f == 0.0) continue;
        for (int k = c + 1; k < M; ++k) A_[r * M + k] -= f * A_[c * M + k];
      }
    }
    return true;
#endif
  }

  // `b` is overwritten with the solution.
  void solve(std::array<double, M>& b) const {
#ifdef ARCHE_USE_EIGEN
    Eigen::Map<Eigen::Matrix<double, M, 1>> x(b.data());
    const Eigen::Matrix<double, M, 1> rhs = x;
    x = lu_.solve(rhs);
#else
    for (int c = 0; c < M; ++c)
      if (piv_[c] != c) std::swap(b[c], b[piv_[c]]);
    for (int c = 0; c < M; ++c)
      for (int r = c + 1; r < M; ++r) b[r] -= A_[r * M + c] * b[c];
    for (int r = M - 1; r >= 0; --r) {
      double s = b[r];
      for (int k = r + 1; k < M; ++k) s -= A_[r * M + k] * b[k];
      b[r] = s / A_[r * M + r];
    }
#endif
  }

 private:
#ifdef ARCHE_USE_EIGEN
  Eigen::PartialPivLU<Eigen::Matrix<double, M, M>> lu_;
#else
  std::array<double, M * M> A_{};
  std::array<int, M> piv_{};
#endif
};

// Weighted RMS of b - a (abundances and temperature).
template <int N>
double weighted_rms(const std::array<double, N>& ya, double Ta,
                    const std::array<double, N>& yb, double Tb,
                    const Tolerance& tol) {
  double s = 0.0;
  for (int i = 0; i < N; ++i) {
    const double w =
        tol.atol + tol.rtol * std::max(std::abs(ya[i]), std::abs(yb[i]));
    const double d = (yb[i] - ya[i]) / w;
    s += d * d;
  }
  const double dT =
      (Tb - Ta) / (tol.rtol_T * std::max(std::abs(Ta), std::abs(Tb)));
  s += dT * dT;
  return std::sqrt(s / (N + 1));
}

// Lyman-Werner rate coefficients [s^-1] at (nH, T) for J_LW21 at 12.4 eV:
//   H2: 1.38e-12 J_LW21 f_sh (Glover & Jappsen 2007, eq. 48), f_sh of Wolcott-Green &
//       Haiman 2019 (WG19) eqs. 7-8, the exponent held at its 8000 K value above 8000 K.
//   HD: 1.5e-12 J_LW21 f_sh (Glover & Jappsen 2007, eq. 51), f_sh of Wolcott-Green &
//       Haiman 2011 (WG11) eq. 8, a fit for molecules in the (v, J) = (0, 0) level.
//   H-: 1.1e-10 J_LW21 Hm_photodetach, no shielding (flat J_nu from 0.74 to 13.6 eV with
//       the cross section of Tegmark et al. 1997, App. A, when Hm_photodetach = 1).
// Cross-shielding (ChemParams::lw_cross_shield = LwCrossShield::wg11, the default):
// k_H2 also x f_HI(N_H) (WG11 eq. 13), k_HD also x f_HI(N_H) f_H2(N_H2) (WG11 eq. 11),
// with f_i of WG11 eq. 12 and Table 1 (lw_cross_shield_factor). WG11 fit the product
// for N_HD <~ 1e20, N_H2 <~ 1e22, N_HI <~ 1e24 cm^-2 and T <~ 1e3 K to a factor of two;
// they apply f_HI to H2 with their eq.-8 self-shielding, here it multiplies WG19's, so
// the product is not the one they fitted. No cap beyond the fitted ranges.
// LwCrossShield::none: each f_sh takes the column of its own species only.
struct LwRates {
  double H2 = 0.0, HD = 0.0, Hm = 0.0;
};

// WG11 eq. 12: f_i = exp(-alpha_i x_i) / (1 + x_i)^delta_i, x_i = N_i / zeta_i, with
// Table 1: H I alpha = 0.149, delta = 1.62, zeta = 2.85e23 cm^-2; H2 alpha = 0.00520,
// delta = 0.238, zeta = 2.34e19 cm^-2. N = 0 gives 1 exactly.
inline double lw_cross_shield_factor(double N, double alpha, double delta,
                                     double zeta) {
  if (!(N > 0.0)) return 1.0;
  const double x = N / zeta;
  return std::exp(-alpha * x) / std::pow(1.0 + x, delta);
}
inline double lw_shield_by_HI(double N_HI) {
  return lw_cross_shield_factor(N_HI, 0.149, 1.62, 2.85e23);
}
inline double lw_shield_by_H2(double N_H2) {
  return lw_cross_shield_factor(N_H2, 0.00520, 0.238, 2.34e19);
}

inline LwRates lw_rates(double nH, double T_K, const ChemShielding& shield,
                        LwCrossShield cross) {
  const double b5_H2 = std::sqrt(phys::k_B * T_K / phys::m_p) / 1.0e5;
  const double b5_HD = std::sqrt(phys::k_B * T_K / (1.5 * phys::m_p)) / 1.0e5;

  const double log10_nH = std::log10(nH > 0.0 ? nH : 1.0);
  // The WG19 exponent is fitted for T <= 8000 K; its linear extrapolation in log T
  // turns negative at high density from T ~ 1.1e4 K, where f_sh would exceed 1 and grow
  // with the column. Above 8000 K the exponent keeps its 8000 K value (alpha >= 0.1298 at
  // every density, so f_sh <= 1), continuous in T; b5 follows the actual T.
  const double log10_TK = std::log10(T_K > 0.0 ? std::min(T_K, 8000.0) : 1.0);
  const double A1_H2 = 0.8711 * log10_TK - 1.928;
  const double A2_H2 = -0.9639 * log10_TK + 3.892;
  // dexp of WG19 eq. 8 is the natural exponential: it reproduces the fit drawn in their
  // Fig. 2, a power of ten does not (tests/lw_rates.cc [j]).
  const double alpha_H2 = A1_H2 * std::exp(-0.2856 * log10_nH) + A2_H2;
  const double x_H2 = shield.Nc_H2 / 5.0e14;
  const double fsh_H2 =
      0.965 / std::pow(1.0 + x_H2 / b5_H2, alpha_H2) +
      0.035 / std::sqrt(1.0 + x_H2) * std::exp(-8.5e-4 * std::sqrt(1.0 + x_H2));

  // WG11 eq. 8 (0.9725 at N_HD = 0, as fitted).
  const double x_HD = shield.Nc_HD / 8.465e13;
  const double fsh_HD =
      0.9379 / std::pow(1.0 + x_HD / b5_HD, 1.879) +
      0.03465 / std::pow(1.0 + x_HD, 0.473) *
          std::exp(-2.293e-4 * std::sqrt(1.0 + x_HD));

  LwRates k;
  k.H2 = 1.38e-12 * shield.J_LW21 * fsh_H2;
  k.HD = 1.5e-12 * shield.J_LW21 * fsh_HD;
  if (cross == LwCrossShield::wg11) {
    const double f_HI = lw_shield_by_HI(shield.Nc_H);
    k.H2 *= f_HI;
    k.HD *= f_HI * lw_shield_by_H2(shield.Nc_H2);
  }
  k.Hm = 1.1e-10 * shield.J_LW21 * shield.Hm_photodetach;
  return k;
}

// The Lyman-Werner channels' derivatives (rate coefficients k), added to J.
template <class Model>
void add_lw_jacobian(const LwRates& k,
                     std::array<double, Model::N_sp * Model::N_sp>& A) {
  using Sp = typename Model::Sp;
  constexpr int N = Model::N_sp;
  A[Sp::H2 * N + Sp::H2] -= k.H2;
  A[Sp::H * N + Sp::H2] += 2.0 * k.H2;
  A[Sp::HD * N + Sp::HD] -= k.HD;
  A[Sp::H * N + Sp::HD] += k.HD;
  A[Sp::D * N + Sp::HD] += k.HD;
  A[Sp::Hm * N + Sp::Hm] -= k.Hm;
  A[Sp::H * N + Sp::Hm] += k.Hm;
  A[Sp::e * N + Sp::Hm] += k.Hm;
}

// The Lyman-Werner channels as first-order sinks at y with the rate coefficients k:
// their rates are added to rp and, when J is given, their derivatives to J.
//   H2 + hv(LW) -> H + H,  HD + hv(LW) -> H + D,  H- + hv -> H + e-
template <class Model>
void add_lw_sinks(const LwRates& k, const std::array<double, Model::N_sp>& y,
                  std::array<double, Model::N_sp>& rp,
                  std::array<double, Model::N_sp * Model::N_sp>* J) {
  using Sp = typename Model::Sp;
  const double d_H2 = k.H2 * y[Sp::H2];
  const double d_HD = k.HD * y[Sp::HD];
  const double d_Hm = k.Hm * y[Sp::Hm];
  rp[Sp::H2] -= d_H2;
  rp[Sp::HD] -= d_HD;
  rp[Sp::Hm] -= d_Hm;
  rp[Sp::H] += 2.0 * d_H2 + d_HD + d_Hm;
  rp[Sp::D] += d_HD;
  rp[Sp::e] += d_Hm;
  if (J) add_lw_jacobian<Model>(k, *J);
}

// The same at (y, T).
template <class Model>
void add_lw_sinks(double nH, double T, const ChemShielding& shield,
                  LwCrossShield cross, const std::array<double, Model::N_sp>& y,
                  std::array<double, Model::N_sp>& rp,
                  std::array<double, Model::N_sp * Model::N_sp>* J) {
  add_lw_sinks<Model>(lw_rates(nH, T, shield, cross), y, rp, J);
}

// The escape-probability state the metal lines carry (none for the other models).
struct NoEscape {};
template <class Model>
using EscOf = std::conditional_t<Model::has_escape, EscapeState, NoEscape>;

// Radiative (line + continuum) channel at one state, with the depth and grain
// temperature it used.
struct Radiative {
  double line = 0.0, H2 = 0.0, HD = 0.0, Lya = 0.0;
  double CO = 0.0, OH = 0.0, H2O = 0.0, CII = 0.0, CI = 0.0,
         OI = 0.0;                        // metal lines
  double gr = 0.0, gas = 0.0, cnt = 0.0;  // continuum: grain, gas, total
  double k_gas = 0.0, k_gr = 0.0;
  double T_gr =
      0.0;  // grain temperature (grain models; else the caller's T_gr_K)
  double tau = 0.0, esc = 1.0;
  ContinuumPhotons photons;
  // Line cooling per unit abundance of the species whose own abundance enters the line
  // cooling only linearly (as the emitter): its exact derivative with respect to that
  // abundance.  HD for every model; C (CI), C+ (CII), O (OI), OH, CO, H2O for the metal
  // models.
  double per_HD = 0.0;
  double per_CI = 0.0, per_CII = 0.0, per_OI = 0.0;
  double per_OH = 0.0, per_CO = 0.0, per_H2O = 0.0;
  double total() const { return line + cnt; }
};

// The start/end mean the energy equation uses, field by field (rates only).
inline Radiative mean_rates(const Radiative& a, const Radiative& b) {
  auto m = [](double u, double v) { return 0.5 * (u + v); };
  Radiative r;
  r.line = m(a.line, b.line);
  r.H2 = m(a.H2, b.H2);
  r.HD = m(a.HD, b.HD);
  r.Lya = m(a.Lya, b.Lya);
  r.CO = m(a.CO, b.CO);
  r.OH = m(a.OH, b.OH);
  r.H2O = m(a.H2O, b.H2O);
  r.CII = m(a.CII, b.CII);
  r.CI = m(a.CI, b.CI);
  r.OI = m(a.OI, b.OI);
  r.gr = m(a.gr, b.gr);
  r.gas = m(a.gas, b.gas);
  r.cnt = m(a.cnt, b.cnt);
  return r;
}

// The combination (1 - w) a + w b, field by field (rates, depth, grain temperature).
inline Radiative mix_rates(const Radiative& a, const Radiative& b, double w) {
  auto m = [w](double u, double v) { return (1.0 - w) * u + w * v; };
  Radiative r;
  r.line = m(a.line, b.line);
  r.H2 = m(a.H2, b.H2);
  r.HD = m(a.HD, b.HD);
  r.Lya = m(a.Lya, b.Lya);
  r.CO = m(a.CO, b.CO);
  r.OH = m(a.OH, b.OH);
  r.H2O = m(a.H2O, b.H2O);
  r.CII = m(a.CII, b.CII);
  r.CI = m(a.CI, b.CI);
  r.OI = m(a.OI, b.OI);
  r.gr = m(a.gr, b.gr);
  r.gas = m(a.gas, b.gas);
  r.cnt = m(a.cnt, b.cnt);
  r.k_gas = m(a.k_gas, b.k_gas);
  r.k_gr = m(a.k_gr, b.k_gr);
  r.T_gr = m(a.T_gr, b.T_gr);
  r.tau = m(a.tau, b.tau);
  r.esc = m(a.esc, b.esc);
  return r;
}

// Continuum escape fraction beta_cont at depth tau (ContEscape, core/state.h), for the
// models without grains (continuum_at).
//   step:   1 for tau <= 1, tau^-2 above (the expression used before the option,
//           unchanged bit for bit).
//   smooth, model_default (the default): 1 / [(1 + tau)(1 + tau/10)] (Hirano & Yoshida
//           2013, eq. 6).
// For tau >= 0 both lie in (0, 1]; tau = 0 gives 1.
inline double cont_escape_fraction(double tau, ContEscape law) {
  if (law != ContEscape::step) return 1.0 / ((1.0 + tau) * (1.0 + 0.1 * tau));
  return tau > 1.0 ? 1.0 / (tau * tau) : 1.0;
}

// Continuum channel at T: the depth from the column mass, and for grain models the grain
// temperature (seeded from p.T_gr_K) solved together with it; for the models without
// grains the escape fraction follows p.cont_escape. None of it depends on the
// abundances. With ContEmission::abundances (models without grains) lines_at replaces
// the gas emission r.gas / r.cnt by the one at the abundances, on this depth. With
// abundances_tau the depth depends on y too: continuum_at leaves the gas channel thin
// and empty (tau 0, esc 1, emission 0) and lines_at fills it from y.
template <class Model>
void continuum_at(double nH, double T, const ChemParams& p,
                  const ChemShielding& in, Radiative& r) {
  if constexpr (Model::has_grain) {
    double T_gr = p.T_gr_K;
    cnt_cool_metal_consistent(nH, T, p.T_rad, in.cnt_column, p.Z_metal,
                              p.mass_factor_per_h_nucleus, p.grain_balance,
                              T_gr, r.k_gr, r.k_gas, r.gr, r.gas, r.cnt, r.tau,
                              r.esc);
    r.T_gr = T_gr;
  } else if (cont_tau_at_abundances(p.cont_emission, false)) {
    r.k_gas = 0.0;
    r.tau = 0.0;
    r.esc = 1.0;
    r.gas = 0.0;
    r.cnt = 0.0;
    r.T_gr = p.T_gr_K;
  } else {
    const double rho = nH * (p.mass_factor_per_h_nucleus * phys::m_p);
    r.tau = detail::eval_opacity(T, rho) * in.cnt_column;
    r.esc = cont_escape_fraction(r.tau, p.cont_escape);
    cnt_cool(nH, T, p.T_rad, r.esc, p.mass_factor_per_h_nucleus, r.k_gas,
             r.gas, r.cnt);
    r.T_gr = p.T_gr_K;
  }
}

template <class Model>
bool uses_grain_continuum(const ChemParams& p) {
  return Model::has_grain && cont_tau_at_abundances(p.cont_emission, true);
}

template <class Model>
void continuum_at(const std::array<double, Model::N_sp>& y, double nH, double T,
                  const ChemParams& p, const ChemShielding& in, Radiative& r) {
  if constexpr (Model::has_grain) {
    if (uses_grain_continuum<Model>(p)) {
      using Sp = typename Model::Sp;
      const auto thin = cnt_thin_abund<Sp, Model::N_sp>(
          y, nH, T, p.mass_factor_per_h_nucleus);
      const auto field = grain_continuum(
          nH, T, p.T_rad, in.cnt_column, p.Z_metal, p.mass_factor_per_h_nucleus,
          p.T_gr_K, {y[Sp::H] * nH, y[Sp::Hp] * nH, y[Sp::e] * nH,
                     y[Sp::Hm] * nH, y[Sp::H2] * nH, y[Sp::He] * nH},
          thin.total(), p.cont_escape);
      r.T_gr = field.T_gr;
      r.k_gr = field.k_gr;
      r.k_gas = field.k_gas;
      r.gr = field.gr;
      r.gas = field.gas;
      r.cnt = r.gr + r.gas;
      r.tau = field.tau;
      r.esc = field.escape;
      r.photons = field.photons;
      return;
    }
  }
  continuum_at<Model>(nH, T, p, in, r);
}

// Line cooling at (y, T) on the depth r.tau that continuum_at put into r, and with
// ContEmission::abundances (models without grains) the gas continuum emission at y on
// the escape fraction r.esc (cnt_cool_abund). With abundances_tau (models without
// grains) the depth first: r.k_gas = w sqrt(kappa_P kappa_R) at y (kappa_P from
// gas_planck_means, kappa_R from gas_mean_opacity, w = cont_thin_weight of the bound
// sqrt(kappa_P kappa_A) x column, so r.k_gas = 0 on the thin side), r.tau = r.k_gas x
// column, r.esc from p.cont_escape; then the lines and the emission
// on it. For the metal
// models: H2/HD from line_cool, the metal lines and Ly-alpha from line_cool_metal, whose
// escape probabilities are solved from (and written back to) `es`.
// slopes = true also fills the per-abundance line cooling (Radiative::per_*).
template <class Model>
void lines_at(const std::array<double, Model::N_sp>& y, double nH, double T,
              const ChemParams& p, const ChemShielding& in, EscOf<Model>& es,
              Radiative& r, bool slopes = false) {
  using Sp = typename Model::Sp;
  if constexpr (!Model::has_grain) {
    if (cont_tau_at_abundances(p.cont_emission, false)) {
      // kappa_P from the tables; the Rosseland mean only where the bound of the depth
      // exceeds kTauThin0, weighted by cont_thin_weight (cooling/gas_opacity.h); below
      // it tau = 0 and k_gas = 0 (k_gas = tau / column throughout).
      const double rho = nH * (p.mass_factor_per_h_nucleus * phys::m_p);
      const double n_H = y[Sp::H] * nH, n_Hp = y[Sp::Hp] * nH, n_e = y[Sp::e] * nH,
                   n_Hm = y[Sp::Hm] * nH, n_H2 = y[Sp::H2] * nH, n_He = y[Sp::He] * nH;
      const double kP = gas_planck_means(T, rho, n_H, n_Hp, n_e, n_Hm, n_H2, n_He).kP;
      const double kA = gas_rosseland_bound(T, rho, n_H, n_Hp, n_e, n_Hm, n_H2, n_He);
      const double w = cont_thin_weight(std::sqrt(kP * kA) * in.cnt_column);
      if (w > 0.0) {
        const double kR = gas_mean_opacity(T, rho, n_H, n_Hp, n_e, n_Hm, n_H2, n_He).kR;
        r.k_gas = w * std::sqrt(kP * kR);
      } else {
        r.k_gas = 0.0;
      }
      r.tau = r.k_gas * in.cnt_column;
      r.esc = cont_escape_fraction(r.tau, p.cont_escape);
    }
  }
  line_cool<Sp, Model::N_sp>(y, in.Nc_H2, in.Nc_HD, nH, T, p.T_rad, r.tau,
                             p.mass_factor_per_h_nucleus, r.line, r.H2, r.HD,
                             r.Lya, p.hd_cooling);
  if constexpr (!Model::has_grain) {
    if (cont_emission_at_abundances(p.cont_emission, false)) {
      double k_eff = 0.0;  // the emission's Planck mean [cm^2 g^-1]; r.k_gas keeps
                           // the depth's value (table or abundances_tau)
      cnt_cool_abund<Sp, Model::N_sp>(y, nH, T, p.T_rad, r.esc,
                                      p.mass_factor_per_h_nucleus, k_eff, r.gas,
                                      r.cnt);
    }
  }
  if (slopes) {
    const double rho = nH * (p.mass_factor_per_h_nucleus * phys::m_p);
    r.per_HD = hd_cooling(nH, T, rho, 1.0, in.Nc_HD, r.tau, p.hd_cooling) -
               hd_cooling(nH, p.T_rad, rho, 1.0, in.Nc_HD, r.tau, p.hd_cooling);
  }
  if constexpr (Model::has_escape) {
    LineCoolRates m{};
    m.H2 = r.H2;
    m.HD = r.HD;
    m.Lya = r.Lya;
    line_cool_metal(nH, T, p.T_rad, y[Sp::H], y[Sp::H2], y[Sp::e], y[Sp::Hp],
                    y[Sp::He], y[Sp::C], y[Sp::Cp], y[Sp::O], y[Sp::OH],
                    y[Sp::CO], y[Sp::H2O], r.tau, in.Nc_CO, in.Nc_OH, in.Nc_H2O,
                    in.Nc_CII, in.Nc_CI, in.Nc_OI, p.mass_factor_per_h_nucleus,
                    es, m, p.fs_coef);
    r.Lya = m.Lya;
    r.CO = m.CO;
    r.OH = m.OH;
    r.H2O = m.H2O;
    r.CII = m.CII;
    r.CI = m.CI;
    r.OI = m.OI;
    r.line = m.total();
    r.per_CO = m.per_CO;
    r.per_OH = m.per_OH;
    r.per_H2O = m.per_H2O;
    r.per_CII = m.per_CII;
    r.per_CI = m.per_CI;
    r.per_OI = m.per_OI;
  } else {
    (void)es;
  }
}

template <class Model>
Radiative radiative_at(const std::array<double, Model::N_sp>& y, double nH,
                       double T, const ChemParams& p, const ChemShielding& in,
                       EscOf<Model>& es) {
  Radiative r;
  continuum_at<Model>(y, nH, T, p, in, r);
  lines_at<Model>(y, nH, T, p, in, es, r);
  return r;
}

// The species the line cooling reads (line_cool, and line_cool_metal for the metal
// models). They include every species of the gas continuum at the abundances
// (cnt_cool_abund: H, H+, e, H2, He), which lines_at evaluates with the lines, and of
// its depth under abundances_tau except H- (reads_radiative below).
template <class Model>
constexpr bool enters_line_cooling(int j) {
  using Sp = typename Model::Sp;
  if (j == Sp::H || j == Sp::H2 || j == Sp::e || j == Sp::Hp || j == Sp::He ||
      j == Sp::HD)
    return true;
  if constexpr (Model::has_escape)
    return j == Sp::C || j == Sp::Cp || j == Sp::O || j == Sp::OH ||
           j == Sp::CO || j == Sp::H2O;
  return false;
}

// The species lines_at reads under p: enters_line_cooling, and H- for the depth of
// ContEmission::abundances_tau (gas_mean_opacity reads n(H-)).
template <class Model>
bool reads_radiative(int j, const ChemParams& p) {
  if (enters_line_cooling<Model>(j)) return true;
  return j == Model::Sp::Hm &&
         cont_tau_at_abundances(p.cont_emission, Model::has_grain);
}

// The line cooling's exact derivative with respect to y[j] where y[j] enters it only as
// an emitter's abundance (linearly); NaN for every other species.
template <class Model>
double line_slope(int j, const Radiative& r) {
  using Sp = typename Model::Sp;
  if (j == Sp::HD) return r.per_HD;
  if constexpr (Model::has_escape) {
    if (j == Sp::C) return r.per_CI;
    if (j == Sp::Cp) return r.per_CII;
    if (j == Sp::O) return r.per_OI;
    if (j == Sp::OH) return r.per_OH;
    if (j == Sp::CO) return r.per_CO;
    if (j == Sp::H2O) return r.per_H2O;
  }
  return std::numeric_limits<double>::quiet_NaN();
}

// The species the energy row (energy_row) reads at a fixed temperature: the EOS (H, e,
// H+, He, He+, He++, H2), the chemistry heat (compute_chemistry_cooling, through y and
// through dy, whose Lyman-Werner part reads H2, HD and H-; without the surface species
// the grain H2 formation heat also reads D; with h2heat_ncr = cascade the formation
// heat also reads e, H+ and He, which the line cooling reads too) and the line cooling.
// A change of any other abundance leaves every input of the row, hence its value, as
// it was.
template <class Model>
constexpr bool enters_energy_row(int j) {
  using Sp = typename Model::Sp;
  if (enters_line_cooling<Model>(j)) return true;
  if (j == Sp::Hm || j == Sp::H2p) return true;
  if constexpr (Model::cooling::has_he_ion)
    if (j == Sp::Hep) return true;
  if constexpr (Model::cooling::has_he_pp)
    if (j == Sp::Hepp) return true;
  if constexpr (Model::has_grain) {
    if constexpr (Model::cooling::grain_H2::has_surface) {
      if (j == Sp::H_p || j == Sp::H_c) return true;
    } else {
      if (j == Sp::D) return true;  // grain H2 formation heat (grain_h2_hd)
    }
  }
  return false;
}

// The part of one residual evaluation that depends on the point (y, T) alone -- not on
// the step's width or start -- shared by the steps of one attempt: the full step and the
// first half step start at the same point (and take the same Jacobian there), and the
// second half step starts where the first one ended. The rate coefficients are the bulk
// of an evaluation (the metal kernels: ~70% of a one-zone run), so these are worth
// keeping. Keyed by the exact bits of (y, T); for grain models an entry may come from a
// step whose grain-temperature and escape-probability solves were seeded differently,
// which changes their results only within those solvers' tolerances.
// The Jacobian J is kept once a step has needed it at the point (has_J).
// (Members are left uninitialised: an entry is written whole before it is read, and
// zeroing ~100 kB per entry for the metal network would cost a visible fraction.)
template <class Model>
struct PointEval {
  static constexpr int N = Model::N_sp;
  std::array<double, N> y;
  double T;
  std::array<double, N> r;
  bool has_J;
  std::array<double, N * N> J;
  std::array<double, 2 * Model::N_react> k;
  std::array<double, 2 * Model::N_react> var;
  double Gamma;
  Radiative rad;
  EscOf<Model> es;
};

template <class Model>
class PointCache {
 public:
  static constexpr int kSize = 6;
  PointCache() {}  // user-provided: make_unique must not zero the entries
  PointEval<Model>* find(const std::array<double, Model::N_sp>& y, double T) {
    for (int i = 0; i < n_; ++i) {
      PointEval<Model>& e = entry_[i];
      if (e.T == T && e.y == y) return &e;
    }
    return nullptr;
  }
  PointEval<Model>& slot() {  // the entry to overwrite next (oldest first)
    PointEval<Model>& e = entry_[next_];
    next_ = (next_ + 1) % kSize;
    n_ = std::min(n_ + 1, kSize);
    return e;
  }
  void clear() {
    n_ = next_ = 0;
    n_rad_ = next_rad_ = 0;
  }

  // Radiative results the steps of one attempt share besides the point evaluations:
  // make_context's start state (radiative_at at y0, T0 from es0; the full step and the
  // first half step start there) and the line cooling the energy row re-evaluates
  // (lines_at at y, T from the warm start es and the depth r of its base; the first
  // Newton matrices of those two steps are taken at that start).  An entry is keyed by
  // the exact bits of every input that varies within an attempt: the parameters'
  // address (an attempt's step parameters do not change while the cache holds them;
  // clear() at each attempt) and grain-temperature seed, y, T, es and r.
  struct RadEntry {
    int kind;  // 0: radiative_at, 1: lines_at
    const ChemParams* p;
    double T_gr_seed;
    std::array<double, Model::N_sp> y;
    double T;
    EscOf<Model> es_in;
    Radiative r_in;
    Radiative r_out;
  };
  static constexpr int kRadSize = 16;
  const Radiative* find_rad(int kind, const ChemParams& p,
                            const std::array<double, Model::N_sp>& y, double T,
                            const EscOf<Model>& es, const Radiative& r) const {
    for (int i = 0; i < n_rad_; ++i) {
      const RadEntry& e = rad_[i];
      if (e.kind == kind && e.p == &p && same_bits(e.T_gr_seed, p.T_gr_K) &&
          same_bits(e.T, T) &&
          std::memcmp(e.y.data(), y.data(), sizeof(double) * Model::N_sp) == 0 &&
          same_esc(e.es_in, es) &&
          std::memcmp(&e.r_in, &r, sizeof(Radiative)) == 0)
        return &e.r_out;
    }
    return nullptr;
  }
  void keep_rad(int kind, const ChemParams& p,
                const std::array<double, Model::N_sp>& y, double T,
                const EscOf<Model>& es, const Radiative& r, const Radiative& out) {
    RadEntry& e = rad_[next_rad_];
    next_rad_ = (next_rad_ + 1) % kRadSize;
    n_rad_ = std::min(n_rad_ + 1, kRadSize);
    e.kind = kind;
    e.p = &p;
    e.T_gr_seed = p.T_gr_K;
    e.y = y;
    e.T = T;
    e.es_in = es;
    e.r_in = r;
    e.r_out = out;
  }

 private:
  static bool same_bits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
  }
  static bool same_esc(const EscOf<Model>& a, const EscOf<Model>& b) {
    if constexpr (Model::has_escape)
      return std::memcmp(&a, &b, sizeof(EscOf<Model>)) == 0;
    return true;
  }
  std::array<PointEval<Model>, kSize> entry_;
  int n_ = 0, next_ = 0;
  std::array<RadEntry, kRadSize> rad_;
  int n_rad_ = 0, next_rad_ = 0;
};

// Fixed context of one step. p->T_gr_K is the grain temperature at the step's start
// (the seed of every grain-temperature solve in it); es0 the escape state there.
template <class Model>
struct Context {
  static constexpr int N = Model::N_sp;
  double nH = 0.0, h = 0.0, T_in = 0.0, e0 = 0.0;
  std::array<double, N> y0{};
  const ChemParams* p = nullptr;
  const ChemShielding* shield = nullptr;
  const ReactionTable<Model::N_sp, Model::N_react>* tbl = nullptr;
  Radiative rad_start;
  EscOf<Model> es0{};
  PointCache<Model>* cache =
      nullptr;  // optional (chem_integrate_adaptive's attempt)
  const GrainRelease<Model>* release =
      nullptr;      // grain evaporation of the call, or none
  bool lw = false;  // the Lyman-Werner channels are part of this step's rates
  // L_rad enters at the end state alone (backward Euler), not as the start/end mean:
  // a step re-solved after its mean carried T across T_rad (be_step, saha_step).
  bool rad_implicit = false;
  // The radiative term of the energy equation for an end-state value `end`.
  double rad_term(double end) const {
    return rad_implicit ? end : 0.5 * (rad_start.total() + end);
  }
  // The rates the energy equation used, for an end-state channel `end`.
  Radiative rad_used(const Radiative& end) const {
    return rad_implicit ? end : mean_rates(rad_start, end);
  }
};

// Whether a step from T0 to T1 ends on the other side of T_rad (the temperature at which
// every radiative term vanishes) than it started.
inline bool crosses_T_rad(double T0, double T1, double T_rad) {
  return (T0 > T_rad && T1 < T_rad) || (T0 < T_rad && T1 > T_rad);
}

// The context of a step from (y0, T0); false when its start energy is not usable.
template <class Model>
bool make_context(double nH, const std::array<double, Model::N_sp>& y0,
                  double T0, double h, const ChemParams& p,
                  const ChemShielding& shield,
                  const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                  const EscOf<Model>& es0, PointCache<Model>* cache,
                  Context<Model>& c,
                  const GrainRelease<Model>* release = nullptr,
                  bool lw = true, bool rad_implicit = false) {
  c.nH = nH;
  c.h = h;
  c.T_in = T0;
  c.y0 = y0;
  c.e0 = eos_energy<Model>(y0, T0, p.mass_factor_per_h_nucleus);
  c.p = &p;
  c.shield = &shield;
  c.tbl = &tbl;
  c.es0 = es0;
  c.cache = cache;
  c.release = release;
  c.lw = lw && shield.J_LW21 > 0.0;
  c.rad_implicit = rad_implicit;
  const Radiative* kept =
      cache ? cache->find_rad(0, p, y0, T0, es0, Radiative{}) : nullptr;
  if (kept) {
    c.rad_start = *kept;
  } else {
    EscOf<Model> es = es0;
    c.rad_start = radiative_at<Model>(y0, nH, T0, p, shield, es);
    if (cache) cache->keep_rad(0, p, y0, T0, es0, Radiative{}, c.rad_start);
  }
  return arche::is_finite(c.e0) && c.e0 > 0.0;
}

// One residual evaluation. J, the Jacobian of r, is filled only on demand
// (ensure_jacobian; has_J).
// J, k and var are left uninitialised, and a copy takes J only when has_J: evaluate
// writes k and var whole, ensure_jacobian J, before any of them is read, and zeroing
// or copying them (up to ~110 kB for the full metal network) would cost a visible
// fraction of an evaluation.  A member added here must be added to the copy too.
template <class Model>
struct Eval {
  static constexpr int N = Model::N_sp;
  std::array<double, N + 1> F{};
  std::array<double, N> r{};
  bool has_J = false;
  std::array<double, N * N> J;
  LwRates lw;  // the Lyman-Werner rate coefficients at T (when Context::lw)
  std::array<double, 2 * Model::N_react> k;
  std::array<double, 2 * Model::N_react> var;
  double L_chem = 0.0, Gamma = 0.0;
  Radiative rad_end;
  EscOf<Model> es_end{};

  Eval() {}  // user-provided: value-initialisation must not zero J, k and var
  Eval(const Eval& o) { *this = o; }
  Eval& operator=(const Eval& o) {
    F = o.F;
    r = o.r;
    has_J = o.has_J;
    if (o.has_J) J = o.J;
    lw = o.lw;
    k = o.k;
    var = o.var;
    L_chem = o.L_chem;
    Gamma = o.Gamma;
    rad_end = o.rad_end;
    es_end = o.es_end;
    return *this;
  }
};

// Rate coefficients at (y, T): LTE mix, UV-shielding inputs and mean molecular weight of
// this y, grain temperature T_gr (grain models).
template <class Model>
void base_rates(const Context<Model>& c,
                const std::array<double, Model::N_sp>& y, double T, const Radiative& rad,
                std::array<double, 2 * Model::N_react>& k) {
  using Sp = typename Model::Sp;
  ChemParams pl = *c.p;
  pl.electron_fraction = y[Sp::e];
  pl.Hm = y[Sp::Hm];
  pl.Hp = y[Sp::Hp];
  pl.H = y[Sp::H];
  pl.H2 = 2.0 * y[Sp::H2];
  pl.He = y[Sp::He];
  if constexpr (Model::has_uv_shield) {
    pl.J_H2 = y[Sp::H2_p];
    pl.J_H2O = y[Sp::H2O_p];
    pl.J_tot = y[Sp::H_c] + y[Sp::D_c];
  }
  if constexpr (Model::has_grain) pl.T_gr_K = rad.T_gr;
  const double mu =
      thermo::mean_molecular_weight(thermo::make_eos_composition<Model>(
          y, c.p->mass_factor_per_h_nucleus));
  compute_base_rates<Model>(c.nH, T, mu, pl, *c.tbl, k, c.shield->cnt_column,
                             uses_grain_continuum<Model>(pl) ? &rad.photons : nullptr);
}

// What the coverage of the grain surface is computed from, per H nucleus: H2O(p), H2(p)
// and the sum H(c) + D(c) (models with has_uv_shield).
template <class Model>
std::array<double, 3> coverage_abundances(const std::array<double, Model::N_sp>& y) {
  using Sp = typename Model::Sp;
  return {y[Sp::H2O_p], y[Sp::H2_p], y[Sp::H_c] + y[Sp::D_c]};
}

// Density of surface sites n_s [cm^-3]: one monolayer.
template <class Model>
double monolayer_density(const Context<Model>& c, double T_gr) {
  const double rho = c.nH * c.p->mass_factor_per_h_nucleus * phys::m_p;
  return surface_site_density(c.nH, grain_cross_section(c.p->Z_metal, rho, T_gr));
}

// The coefficients of base_rates at the coverage abundances q (coverage_abundances) from
// k, those at another q and the same T, T_gr and other abundances: of all the
// coefficients only the grain-surface block reads q (compute_grain_surface_rates; the
// mean molecular weight does not), so that block is evaluated again, with the
// expressions of compute_base_rates, and the rest of k kept.
template <class Model>
void coverage_rates(const Context<Model>& c, const std::array<double, 3>& q, double T,
                    double T_gr, std::array<double, 2 * Model::N_react>& k) {
  static_assert(Model::has_uv_shield && !Model::is_compact_metal,
                "the full metal_grain network");
  const ChemParams& p = *c.p;
  const double rho = c.nH * p.mass_factor_per_h_nucleus * phys::m_p;
  DirectRates<Model::N_react> kr{k};
  compute_grain_surface_rates(kr, T, T_gr, rho, c.nH, p.Z_metal, q[1], q[0],
                              q[2], p.zeta, p.T_cr_desorp,
                              p.mass_factor_per_h_nucleus);
}

// The side of each kink of the surface coverage on which the abundances y lie, one bit
// per kink. The coefficients of compute_grain_surface_rates read min(1, n[H2O(p)]/n_s),
// min(1, n[H2(p)]/n_s) and max(0, 1 - n[H(c), D(c)]/n_s), whose slopes jump where the
// species reaches n_s, one monolayer. 0 for the models without these coefficients.
template <class Model>
unsigned coverage_side(const Context<Model>& c,
                       const std::array<double, Model::N_sp>& y, double T_gr) {
  if constexpr (Model::has_uv_shield) {
    const std::array<double, 3> q = coverage_abundances<Model>(y);
    const double n_s = monolayer_density<Model>(c, T_gr);
    return (q[0] * c.nH < n_s ? 1u : 0u) | (q[1] * c.nH < n_s ? 2u : 0u) |
           (q[2] * c.nH < n_s ? 4u : 0u);
  } else {
    (void)c;
    (void)y;
    (void)T_gr;
    return 0u;
  }
}

// Whether the correction from ya to yb leaves the side of a coverage kink on which its
// matrix was built (Convergence, above).
template <class Model>
bool crosses_kink(const Context<Model>& c, const std::array<double, Model::N_sp>& ya,
                  const std::array<double, Model::N_sp>& yb, double T_gr,
                  unsigned matrix_side) {
  return coverage_side<Model>(c, ya, T_gr) != matrix_side ||
         coverage_side<Model>(c, yb, T_gr) != matrix_side;
}

// Number of corrections within the tolerance that cross a coverage kink at which a solve
// fails: the first may lead to a root just beyond the kink, a second one means that the
// iteration alternates between the two sides.
constexpr int kMaxKinkCrossings = 2;

// The sinks' part of the Jacobian (grain evaporation, then Lyman-Werner), added to the
// reactions' part in ev.J.
template <class Model>
void add_sink_jacobians(const Context<Model>& c, Eval<Model>& ev) {
  if (c.release) add_grain_sink_jacobian<Model>(*c.release, ev.J);
  if (c.lw) add_lw_jacobian<Model>(ev.lw, ev.J);
}

// Residual and rates at (y, T) into ev; its Jacobian only where the cache holds it
// (ensure_jacobian provides it when a step needs it).
template <class Model>
void evaluate(const Context<Model>& c, const std::array<double, Model::N_sp>& y,
              double T, Eval<Model>* ev) {
  constexpr int N = Model::N_sp;
  const PointEval<Model>* hit = c.cache ? c.cache->find(y, T) : nullptr;
  if (hit) {
    ev->r = hit->r;
    ev->has_J = hit->has_J;
    if (hit->has_J) ev->J = hit->J;
    ev->k = hit->k;
    ev->var = hit->var;
    ev->Gamma = hit->Gamma;
    ev->rad_end = hit->rad;
    ev->es_end = hit->es;
  } else {
    Radiative rad;
    continuum_at<Model>(y, c.nH, T, *c.p, *c.shield, rad);
    base_rates<Model>(c, y, T, rad, ev->k);
    compute_rhs<Model>(ev->k, c.nH, y, *c.tbl, ev->r, ev->var);  // zeroes var first
    ev->has_J = false;
    ev->Gamma = cr_heating<Model>(ev->var, c.p->mass_factor_per_h_nucleus);
    ev->es_end = c.es0;
    lines_at<Model>(y, c.nH, T, *c.p, *c.shield, ev->es_end, rad, true);
    ev->rad_end = rad;
    if (c.cache) {
      PointEval<Model>& e = c.cache->slot();
      e.y = y;
      e.T = T;
      e.r = ev->r;
      e.has_J = false;
      e.k = ev->k;
      e.var = ev->var;
      e.Gamma = ev->Gamma;
      e.rad = ev->rad_end;
      e.es = ev->es_end;
    }
  }
  // Grain evaporation: the grains' first-order sinks join the rates; the constant
  // rates are the part of dy that is not chemistry.
  if (c.release) add_grain_sink_rates<Model>(*c.release, y, ev->r);
  // Lyman-Werner: first-order sinks in the rates and the Jacobian. They change y at
  // fixed specific internal energy, so their part of dy stays out of the chemistry heat.
  std::array<double, N> rp{};
  if (c.lw) {
    ev->lw = lw_rates(c.nH, T, *c.shield, c.p->lw_cross_shield);
    add_lw_sinks<Model>(ev->lw, y, rp, nullptr);
    for (int i = 0; i < N; ++i) ev->r[i] += rp[i];
  }
  if (ev->has_J) add_sink_jacobians<Model>(c, *ev);
  std::array<double, N> dy{};
  for (int i = 0; i < N; ++i) {
    dy[i] = y[i] - c.y0[i];
    if (c.release) dy[i] -= c.h * c.release->src[i];
    ev->F[i] = dy[i] - c.h * ev->r[i];
  }
  if (c.lw)
    for (int i = 0; i < N; ++i) dy[i] -= c.h * rp[i];
  compute_chemistry_cooling<Model>(y, dy, ev->k, c.nH, T, c.h,
                                   c.p->h2heat_ncr, &c.p->h2heat_cascade,
                                   c.p->mass_factor_per_h_nucleus, ev->L_chem,
                                   cont_emission_at_abundances(c.p->cont_emission,
                                                               Model::has_grain));
  const double L_rad = c.rad_term(ev->rad_end.total());
  ev->F[N] = (eos_energy<Model>(y, T, c.p->mass_factor_per_h_nucleus) - c.e0 +
              c.h * (ev->L_chem + L_rad - ev->Gamma)) /
             c.e0;
}

// The coefficients' share of the Jacobian. compute_jacobian differentiates the
// mass-action terms at fixed rate coefficients, but in the models with grain-surface
// coverage (has_uv_shield) the grain-surface coefficients read the abundances of the
// physisorbed H2 and H2O and of the chemisorbed H and D (base_rates). The H2 desorption
// coefficient, for one, changes from exp(-300/T_gr) on a bare surface to exp(-100/T_gr)
// on an H2-covered one, so the desorption rate grows faster than linearly in the
// physisorbed H2; without its share the Newton step for that species can overshoot by
// a factor of two and oscillate. This adds to J, for each of those species j, the change
// of the rates at fixed y when y_j moves the coefficients alone: a difference of the
// coefficients with the step of the energy row's abundance columns. The coefficients
// read H(c) and D(c) only through their sum, so one difference in the sum gives both
// columns. A reaction whose coefficient does not change contributes exactly zero.
// The difference is a forward one, except where its step would cross a coverage kink
// (coverage_side) from below. A difference across the kink mixes the slopes of the two
// sides, and a solve can then fail near a root that lies closer below the kink than the
// step, as where cosmic-ray desorption of H2O(p) balances H2(p) + OH(p) -> H2O(p) at a
// relative distance of 1e-8 (tests/coverage_kink_root.cc). There the second point is
// the farther one of
//   - a full step backward, or 0 if the abundance is smaller than the step;
//   - the kink itself, where the coefficients have the limit of the lower side.
// Both lie on the side of y at abundances >= 0, and the farther one is at least a full
// step or half a monolayer away. From the kink on, the forward step stays above it.
// Not covered: where one monolayer is less than about the smallest step (kFdYRel *
// kFdYFloor = 1e-19 per H nucleus: hardly any dust, or grains almost evaporated) the
// difference spans a good part of the monolayer. It is then the mean slope of the lower
// side, exact only for the coefficients linear in the coverage, as those in H(c) + D(c).
// T_gr is held fixed here; the differences in T and in the continuum species
// (add_continuum_jacobian) move n_s through T_gr where the grains evaporate, and can
// still cross a kink.
template <class Model>
void add_coverage_jacobian(const Context<Model>& c,
                           const std::array<double, Model::N_sp>& y, double T,
                           double T_gr,
                           const std::array<double, 2 * Model::N_react>& k,
                           std::array<double, Model::N_sp * Model::N_sp>& J) {
  if constexpr (Model::has_uv_shield) {
    using Sp = typename Model::Sp;
    constexpr int N = Model::N_sp;
    // compute_rhs writes r and var whole; k1 is set from k for each difference
    std::array<double, N> r0, r1;
    std::array<double, 2 * Model::N_react> var, k1;
    compute_rhs<Model>(k, c.nH, y, *c.tbl, r0, var);
    const std::array<double, 3> q = coverage_abundances<Model>(y);
    const double n_s = monolayer_density<Model>(c, T_gr);
    // of each entry of q, the species it holds
    const int species[3][2] = {{Sp::H2O_p, -1}, {Sp::H2_p, -1}, {Sp::H_c, Sp::D_c}};
    for (int m = 0; m < 3; ++m) {
      double dq = kFdYRel * std::max(std::abs(q[m]), kFdYFloor);
      if (q[m] * c.nH < n_s && (q[m] + dq) * c.nH >= n_s) {
        const double up = n_s / c.nH - q[m], down = std::min(dq, q[m]);
        dq = up > down ? up : -down;
      }
      std::array<double, 3> q1 = q;
      q1[m] += dq;
      k1 = k;
      coverage_rates<Model>(c, q1, T, T_gr, k1);
      if (k1 == k) continue;
      compute_rhs<Model>(k1, c.nH, y, *c.tbl, r1, var);
      for (int i = 0; i < N; ++i) {
        const double slope = (r1[i] - r0[i]) / dq;
        for (int j : species[m])
          if (j >= 0) J[i * N + j] += slope;
      }
    }
  } else {
    (void)c;
    (void)y;
    (void)T;
    (void)T_gr;
    (void)k;
    (void)J;
  }
}

// Dependence of the photon and grain-surface coefficients on the gas
// abundances in the mixture opacity and source functions. The finite difference
// also includes the composition dependence of mu in the recomputed rates.
template <class Model>
constexpr auto continuum_species() {
  using Sp = typename Model::Sp;
  return std::array<int, 6>{Sp::H, Sp::Hp, Sp::e, Sp::Hm, Sp::H2, Sp::He};
}

template <class Model>
void add_continuum_jacobian(
    const Context<Model>& c, const std::array<double, Model::N_sp>& y, double T,
    const Radiative& rad, const std::array<double, 2 * Model::N_react>& k,
    std::array<double, Model::N_sp * Model::N_sp>& J) {
  if constexpr (Model::has_grain) {
    if (!uses_grain_continuum<Model>(*c.p)) return;
    constexpr int N = Model::N_sp;
    std::array<double, N> r0, r1;
    std::array<double, 2 * Model::N_react> var, k1;
    compute_rhs<Model>(k, c.nH, y, *c.tbl, r0, var);
    for (int j : continuum_species<Model>()) {
      auto trial = y;
      const double dy = kFdYRel * std::max(std::abs(y[j]), kFdYFloor);
      trial[j] += dy;
      Radiative perturbed;
      continuum_at<Model>(trial, c.nH, T, *c.p, *c.shield, perturbed);
      if (perturbed.T_gr == rad.T_gr && perturbed.photons.tau == rad.photons.tau &&
          perturbed.photons.gas == rad.photons.gas &&
          perturbed.photons.dust == rad.photons.dust)
        continue;
      base_rates<Model>(c, trial, T, perturbed, k1);
      compute_rhs<Model>(k1, c.nH, y, *c.tbl, r1, var);
      for (int i = 0; i < N; ++i) J[i * N + j] += (r1[i] - r0[i]) / dy;
    }
  }
}

// The Jacobian at (y, T) of the evaluation ev made there: the reactions' part from ev's
// rate coefficients -- taken from the cache where the point's entry already has it, and
// kept there otherwise -- plus the sinks'. Most evaluations never need it (the
// temperature difference, rejected trial points, every point of a bracketed root).
template <class Model>
void ensure_jacobian(const Context<Model>& c,
                     const std::array<double, Model::N_sp>& y, double T,
                     Eval<Model>& ev) {
  if (ev.has_J) return;
  PointEval<Model>* e = c.cache ? c.cache->find(y, T) : nullptr;
  if (e && !(e->k == ev.k)) e = nullptr;  // an entry from another evaluation
  if (e && e->has_J) {
    ev.J = e->J;
  } else {
    compute_jacobian<Model>(ev.k, c.nH, y, *c.tbl, ev.J);
    add_coverage_jacobian<Model>(c, y, T, ev.rad_end.T_gr, ev.k, ev.J);
    add_continuum_jacobian<Model>(c, y, T, ev.rad_end, ev.k, ev.J);
    if (e) {
      e->J = ev.J;
      e->has_J = true;
    }
  }
  add_sink_jacobians<Model>(c, ev);
  ev.has_J = true;
}

// What the energy row's columns at one temperature share: the Lyman-Werner rate
// coefficients and the chemistry heat's factors that depend on T alone.
struct RowTerms {
  LwRates lw;
  ChemCoolingTerms cool;
};

// Energy row at abundances y and the temperature of `base`, reusing base's rate
// coefficients, CR heating and continuum channel (Jacobian only: the residual stays
// exact).  The line cooling is base's plus line_shift, or re-evaluated at y when
// with_line (together with the gas continuum, which lines_at re-evaluates at y under
// ContEmission::abundances and leaves at base's otherwise).
template <class Model>
double energy_row(const Context<Model>& c,
                  const std::array<double, Model::N_sp>& y, double T,
                  const Eval<Model>& base, const RowTerms& tt, bool with_line,
                  double line_shift = 0.0) {
  constexpr int N = Model::N_sp;
  std::array<double, N> dy{};
  for (int i = 0; i < N; ++i) {
    dy[i] = y[i] - c.y0[i];
    if (c.release) dy[i] -= c.h * c.release->src[i];
  }
  if (c.lw) {  // the Lyman-Werner part of dy, as in evaluate
    std::array<double, N> rp{};
    add_lw_sinks<Model>(tt.lw, y, rp, nullptr);
    for (int i = 0; i < N; ++i) dy[i] -= c.h * rp[i];
  }
  double L_chem = 0.0;
  compute_chemistry_cooling<Model>(y, dy, base.k, c.nH, c.h, tt.cool,
                                   c.p->mass_factor_per_h_nucleus, L_chem);
  double line = base.rad_end.line + line_shift;
  double cnt = base.rad_end.cnt;
  if (with_line) {
    const Radiative* kept =
        c.cache ? c.cache->find_rad(1, *c.p, y, T, base.es_end, base.rad_end)
                : nullptr;
    Radiative r = base.rad_end;
    if (kept) {
      r = *kept;
    } else {
      EscOf<Model> es = base.es_end;  // warm: the base evaluation's solution
      if (uses_grain_continuum<Model>(*c.p))
        continuum_at<Model>(y, c.nH, T, *c.p, *c.shield, r);
      lines_at<Model>(y, c.nH, T, *c.p, *c.shield, es, r);
      if (c.cache) c.cache->keep_rad(1, *c.p, y, T, base.es_end, base.rad_end, r);
    }
    line = r.line;
    cnt = r.cnt;
  }
  // The mean keeps its left-to-right sum (start + line) + cnt, so its matrix rounds as
  // it did before the end-state form was added.
  const double L_rad = c.rad_implicit
                           ? line + cnt
                           : 0.5 * (c.rad_start.total() + line + cnt);
  return (eos_energy<Model>(y, T, c.p->mass_factor_per_h_nucleus) - c.e0 +
          c.h * (L_chem + L_rad - base.Gamma)) /
         c.e0;
}

// The Newton matrix of the step residual F (coupled_step; bdf::solve_step) at (x, T),
// where ev holds the evaluation at that point (its Jacobian is filled on demand): the
// species block I - h J, the temperature column by a forward difference in T (scaled by
// T0, the unknown being T / T0), and the energy row by forward differences in y at the
// rate coefficients of ev.
template <class Model>
void assemble_newton_matrix(
    const Context<Model>& c, const std::array<double, Model::N_sp>& x, double T,
    double T0, double h, Eval<Model>& ev,
    std::array<double, (Model::N_sp + 1) * (Model::N_sp + 1)>& A) {
  constexpr int N = Model::N_sp;
  constexpr int M = N + 1;
  ensure_jacobian<Model>(c, x, T, ev);
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
      A[i * M + j] = (i == j ? 1.0 : 0.0) - h * ev.J[i * N + j];
  const double dT = kFdT * T;
  Eval<Model> e2;
  evaluate<Model>(c, x, T + dT, &e2);
  for (int i = 0; i < M; ++i) A[i * M + N] = (e2.F[i] - ev.F[i]) / dT * T0;
  RowTerms tt;
  if (c.lw) tt.lw = ev.lw;
  tt.cool = chemistry_cooling_terms(
      c.nH, T, c.p->h2heat_ncr, &c.p->h2heat_cascade,
      cont_emission_at_abundances(c.p->cont_emission, Model::has_grain));
  const double f0 = energy_row<Model>(c, x, T, ev, tt, false);
  const auto continuum_columns = continuum_species<Model>();
  const bool mixture = uses_grain_continuum<Model>(*c.p);
  // Finite differences, except that an emitter-only species shifts the line
  // cooling by its exact slope times the step instead of re-evaluating it, and
  // that a species the row does not read leaves it at f0.
  for (int j = 0; j < N; ++j) {
    const double dy = kFdYRel * std::max(std::abs(x[j]), kFdYFloor);
    if (!enters_energy_row<Model>(j)) {
      A[N * M + j] = (f0 - f0) / dy;
      continue;
    }
    std::array<double, N> x2 = x;
    x2[j] += dy;
    if (mixture && std::find(continuum_columns.begin(), continuum_columns.end(), j)
                       != continuum_columns.end()) {
      // Dust heating and the reverse rates both respond to the changed field.
      evaluate<Model>(c, x2, T, &e2);
      A[N * M + j] = (e2.F[N] - ev.F[N]) / dy;
      continue;
    }
    const double slope = line_slope<Model>(j, ev.rad_end);
    const double row =
        arche::is_nan(slope)
            ? energy_row<Model>(c, x2, T, ev, tt,
                                reads_radiative<Model>(j, *c.p))
            : energy_row<Model>(c, x2, T, ev, tt, false,
                                slope * (x2[j] - x[j]));
    A[N * M + j] = (row - f0) / dy;
  }
}

// The result of one step of width h from (y0, T0).
template <class Model>
struct StepResult {
  bool ok = false;
  SolveFailure reason = SolveFailure::max_iterations;
  int newton = 0;
  std::array<double, Model::N_sp> y{};
  double T = 0.0;
  // The reaction-rate cache of the end state, written only by a step that ends ok and
  // read only from such a step (cell.var, StepResult::ok), so a default-constructed
  // result leaves it uninitialised (19 kB for the full metal network, and a step
  // result is made three times per attempt); StepResult{} still zeroes it.
  std::array<double, 2 * Model::N_react> var;
  double L_chem = 0.0, Gamma = 0.0;
  Radiative rad_mean;  // the rates the energy equation used (Context::rad_used)
  Radiative rad_end;   // the end state's channel, depth and grain temperature
  EscOf<Model> es_end{};
  bool fallback = false;  // solved by fixed_T_step (the coupled Newton failed)
  // Solved again with L_rad at the end state because the mean carried T across T_rad
  // (be_step, saha_step); ok then says whether that re-solve succeeded.
  bool rad_resolved = false;
  // The coupled Newton ended with a factorised matrix in the caller's LU workspace
  // (StepGuess): a following step of the same width may start from it.
  bool lu_valid = false;
  // saha_step failed (ok false) and its search asked for a temperature at which the Saha
  // composition was not found (saha_at): a shorter step need not help, the network does.
  bool no_saha_state = false;
};

// What a step may start from instead of its start state, all of it optional: an
// initial Newton iterate (y, T) -- e.g. the full step's end for the second half step,
// which ends at the same time -- the Newton matrix already factorised in the LU
// workspace by a previous step of the same width (lu), and the temperature at which a
// bracketed temperature root starts its search (T_seed; 0 = the start temperature).
// They change where the iteration starts, not the equations it solves.
template <class Model>
struct StepGuess {
  const std::array<double, Model::N_sp>* y = nullptr;
  double T = 0.0;
  bool lu = false;
  double T_seed = 0.0;
};

template <class Model>
StepResult<Model> coupled_step(
    double nH, const std::array<double, Model::N_sp>& y0, double T0, double h,
    const ChemParams& p, const ChemShielding& shield, const EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl, const Tolerance& tol,
    PointCache<Model>* cache = nullptr, bool end_rates = true,
    const GrainRelease<Model>* release = nullptr,
    const StepGuess<Model>* guess = nullptr,
    DenseLU<Model::N_sp + 1>* lu_work = nullptr, bool rad_implicit = false) {
  constexpr int N = Model::N_sp;
  constexpr int M = N + 1;
  StepResult<Model> out;

  Context<Model> c;
  if (!make_context<Model>(nH, y0, T0, h, p, shield, tbl, es0, cache, c,
                           release, true, rad_implicit)) {
    out.reason = SolveFailure::nonfinite;
    return out;
  }

  auto wnorm_step = [&](const std::array<double, N>& xa, double Ta,
                        const std::array<double, N>& xb, double Tb) {
    return weighted_rms<N>(xa, Ta, xb, Tb, tol);
  };
  auto norm2 = [](const std::array<double, M>& v) {
    double s = 0.0;
    for (double a : v) s += a * a;
    return std::sqrt(s);
  };

  std::array<double, N> x = y0;
  double T = T0;
  if (guess && guess->y) {
    x = *guess->y;
    T = guess->T;
  }
  Eval<Model> ev;
  evaluate<Model>(c, x, T, &ev);
  bool converged = false;
  bool ev_at_x = true;  // ev was evaluated at the current iterate (x, T)

  // A is written whole by assemble_newton_matrix before lu.factor reads it (the only
  // reader), so it is not zeroed (74 kB for the full metal network, once per step).
  std::array<double, M * M> A;
  // The factorisation lives here and is copied from / to lu_work: Eigen's vectorised
  // kernels for a matrix whose size is not a multiple of the vector width depend on
  // the storage's alignment, so solving in place in the workspace would change the
  // rounding.
  DenseLU<M> lu;
  bool have_jacobian = false, jacobian_fresh = false, have_direction = false;
  // A matrix factorised by an earlier step is used as a chord: its first correction is
  // taken only through the damped trial below, which tests that it contracts.
  bool inherited = guess && guess->lu && lu_work;
  if (inherited) {
    lu = *lu_work;
    have_jacobian = true;
  }
  auto crosses = [&](const std::array<double, N>& xa, const std::array<double, N>& xb,
                     double T_gr) {
    return crosses_kink<Model>(c, xa, xb, T_gr, lu.side);
  };
  int crossings = 0;
  std::array<double, M> d{};

  for (int it = 0; it < kMaxNewton; ++it) {
    bool finite = arche::is_finite(ev.F[N]);
    for (int i = 0; i < N && finite; ++i) finite = arche::is_finite(ev.F[i]);
    if (!finite) {
      out.reason = SolveFailure::nonfinite;
      break;
    }
    out.newton = it + 1;
    if (!have_jacobian) {
      assemble_newton_matrix<Model>(c, x, T, T0, h, ev, A);
      if (!lu.factor(A)) {
        out.reason = SolveFailure::singular_jacobian;
        break;
      }
      have_jacobian = jacobian_fresh = true;
      have_direction = false;
      inherited = false;
      lu.side = coverage_side<Model>(c, x, ev.rad_end.T_gr);
    }
    if (!have_direction) {
      for (int i = 0; i < M; ++i) d[i] = -ev.F[i];
      lu.solve(d);
    }
    // The full (undamped) correction at the iterate: xu as it is, xf with the positivity
    // clamp. Its weighted RMS is measured on xu (Convergence, above).
    std::array<double, N> xf{}, xu{};
    for (int i = 0; i < N; ++i) {
      xu[i] = x[i] + d[i];
      xf[i] = xu[i] < 0.0 ? 0.1 * x[i] : xu[i];
    }
    const double Tf = T + d[N] * T0;
    const double full_w = Tf > 1.0 ? wnorm_step(x, T, xu, Tf)
                                   : std::numeric_limits<double>::infinity();
    if (!inherited) {  // the full correction is already inside the tolerance: stop
      if (full_w <= kNewtonKappa && crosses(x, xf, ev.rad_end.T_gr)) {
        if (++crossings >= kMaxKinkCrossings) {
          out.reason = SolveFailure::line_search;
          break;
        }
        x = xf;
        T = Tf;
        evaluate<Model>(c, x, T, &ev);
        have_jacobian = have_direction = false;
        continue;
      }
      if (full_w <= kNewtonKappa) {
        if (!end_rates) {  // the caller uses only the end state (y, T)
          x = xf;
          T = Tf;
          ev_at_x = false;
          converged = true;
          break;
        }
        Eval<Model> ef;
        evaluate<Model>(c, xf, Tf, &ef);
        bool fin = arche::is_finite(ef.F[N]);
        for (int i = 0; i < N && fin; ++i) fin = arche::is_finite(ef.F[i]);
        if (fin) {
          x = xf;
          T = Tf;
          ev = ef;
          converged = true;
          break;
        }
      }
    }
    const double dnorm = norm2(d);
    double alpha = 1.0;
    if (std::abs(d[N]) * T0 > kMaxRelativeTStep * T)
      alpha = kMaxRelativeTStep * T / (std::abs(d[N]) * T0);
    bool accepted = false;
    std::array<double, N> xt{};
    double Tt = T;
    Eval<Model> et;
    std::array<double, M> dbar{};
    double dbar_norm = 0.0;
    const int backtracks = jacobian_fresh ? kMaxBacktracks : 1;
    for (int bt = 0; bt < backtracks; ++bt) {
      for (int i = 0; i < N; ++i) {
        const double v = x[i] + alpha * d[i];
        xt[i] = v < 0.0 ? 0.1 * x[i] : v;  // the library's positivity clamp
      }
      Tt = T + alpha * d[N] * T0;
      if (Tt > 1.0) {
        evaluate<Model>(c, xt, Tt, &et);
        bool fin = arche::is_finite(et.F[N]);
        for (int i = 0; i < N && fin; ++i) fin = arche::is_finite(et.F[i]);
        if (fin) {
          for (int i = 0; i < M; ++i) dbar[i] = -et.F[i];
          lu.solve(dbar);
          dbar_norm = norm2(dbar);
          if (dbar_norm <= (1.0 - 0.25 * alpha) * dnorm) {
            accepted = true;
            break;
          }
        }
      }
      alpha *= 0.5;
    }
    if (!accepted) {
      if (!jacobian_fresh) {
        have_jacobian = false;
        --it;
        continue;
      }
      // Damping stalled: no damped update reduced the residual, so the iterate has not
      // moved. It is taken as the root only when the full correction at it is already a
      // converged one (the kNewtonKappa test above, measured before the clamp; that test
      // has already stopped the solve unless the end-state evaluation was non-finite);
      // a larger correction, even one inside the tolerance (kNewtonKappa < full_w <= 1),
      // means the iterate is not a root, and
      // the solve returns failed. be_step then repeats coupled_step without the guess
      // (when one was given) and, if that fails too, falls back to fixed_T_step; the
      // step is shortened only when fixed_T_step also fails. A step solved by the
      // fallback ends at fixed_T_step's root, not at the stalled iterate. (Accepting the
      // stalled iterate makes the full and the half steps return the same unmoved
      // point, so the error estimate is exactly 0 and the step grows instead of
      // shrinking: at the last-monolayer kink of the water-ice coverage the step then
      // cycles without passing it. tests/coupled_step_stall.cc holds such states.)
      if (full_w <= kNewtonKappa)
        converged = true;
      else
        out.reason = SolveFailure::line_search;
      break;
    }
    inherited = false;
    // Convergence is measured by a full correction, never by a damped update (a small
    // damping factor shrinks the update without bringing the iterate closer to the
    // root): an undamped step's own size, or after a damped one the simplified Newton
    // correction dbar at the trial point, with a Jacobian factorised at this iterate.
    bool close_to_root = false, crossed = false;
    if (alpha == 1.0) {
      close_to_root = wnorm_step(x, T, xu, Tt) <= kNewtonKappa;  // before the clamp
      crossed = close_to_root && crosses(x, xt, et.rad_end.T_gr);
    } else if (jacobian_fresh) {
      std::array<double, N> xb{};
      for (int i = 0; i < N; ++i) {
        const double v = xt[i] + dbar[i];
        xb[i] = v < 0.0 ? 0.1 * xt[i] : v;
      }
      const double Tb = Tt + dbar[N] * T0;
      std::array<double, N> xbu{};  // before the clamp
      for (int i = 0; i < N; ++i) xbu[i] = xt[i] + dbar[i];
      close_to_root = Tb > 1.0 && wnorm_step(xt, Tt, xbu, Tb) <= kNewtonKappa;
      crossed = close_to_root && crosses(xt, xbu, et.rad_end.T_gr);
    }
    x = xt;
    T = Tt;
    ev = et;
    if (crossed) {
      if (++crossings >= kMaxKinkCrossings) {
        out.reason = SolveFailure::line_search;
        break;
      }
      have_jacobian = have_direction = false;
      continue;
    }
    if (close_to_root) {
      converged = true;
      break;
    }
    if (alpha == 1.0 && dbar_norm <= 0.25 * dnorm) {  // chord step next
      d = dbar;
      have_direction = true;
      jacobian_fresh = false;
    } else {
      have_jacobian = false;
      have_direction = false;
    }
  }
  if (converged) {
    for (double v : x)
      if (!arche::is_finite(v) || v < 0.0 || v > 1.0e50) converged = false;
    if (!arche::is_finite(T) || !(T > 0.0)) converged = false;
    if (!converged) out.reason = SolveFailure::nonfinite;
  }
  if (!converged) return out;

  out.ok = true;
  out.reason = SolveFailure::none;
  out.y = x;
  out.T = T;
  out.var = ev.var;
  // Carry the energy residual left at convergence into the chemistry heat, as
  // fixed_T_step does, so that e0 - h*Lambda_net is the end state's energy e(y, T).
  // (Without end rates ev is stale, and the caller reads only y and T.)
  out.L_chem = ev_at_x ? ev.L_chem - ev.F[N] * c.e0 / h : ev.L_chem;
  out.Gamma = ev.Gamma;
  out.rad_mean = c.rad_used(ev.rad_end);
  out.rad_end = ev.rad_end;
  out.es_end = ev.es_end;
  if (lu_work && have_jacobian) {
    *lu_work = lu;
    out.lu_valid = true;
  }
  return out;
}

// Species at a fixed temperature T: backward Euler Newton on y alone (undamped, the
// library's positivity clamp), converged when the weighted RMS of the correction is at
// most kNewtonKappa. `y` is the starting guess and receives the solution.
template <class Model>
bool species_at_T(const Context<Model>& c, double T,
                  std::array<double, Model::N_sp>& y, const Tolerance& tol,
                  int& newton) {
  constexpr int N = Model::N_sp;
  std::array<double, 2 * Model::N_react> k{}, var{};
  std::array<double, N> r{};
  std::array<double, N * N> J{}, A{};
  DenseLU<N> lu;
  Radiative rc;
  if (!uses_grain_continuum<Model>(*c.p))
    continuum_at<Model>(c.nH, T, *c.p, *c.shield, rc);
  const LwRates lw =
      c.lw ? lw_rates(c.nH, T, *c.shield, c.p->lw_cross_shield) : LwRates{};
  int crossings = 0;  // of a coverage kink, as in coupled_step
  for (int it = 0; it < kMaxNewton; ++it) {
    ++newton;
    if (uses_grain_continuum<Model>(*c.p))
      continuum_at<Model>(y, c.nH, T, *c.p, *c.shield, rc);
    base_rates<Model>(c, y, T, rc, k);
    compute_rates<Model>(k, c.nH, y, *c.tbl, r, J, var);
    add_coverage_jacobian<Model>(c, y, T, rc.T_gr, k, J);
    add_continuum_jacobian<Model>(c, y, T, rc, k, J);
    if (c.release) add_grain_sinks<Model>(*c.release, y, r, J);
    if (c.lw) add_lw_sinks<Model>(lw, y, r, &J);
    std::array<double, N> d{};
    for (int i = 0; i < N; ++i) {
      d[i] = -(y[i] - c.y0[i] - c.h * r[i]);
      if (c.release) d[i] += c.h * c.release->src[i];
      if (!arche::is_finite(d[i])) return false;
      for (int j = 0; j < N; ++j)
        A[i * N + j] = (i == j ? 1.0 : 0.0) - c.h * J[i * N + j];
    }
    if (!lu.factor(A)) return false;
    lu.solve(d);
    std::array<double, N> yt{}, yu{};  // the update with and before the clamp
    for (int i = 0; i < N; ++i) {
      yu[i] = y[i] + d[i];
      yt[i] = yu[i] < 0.0 ? 0.1 * y[i] : yu[i];
    }
    const double w = weighted_rms<N>(y, T, yu, T, tol);
    const bool crossed = w <= kNewtonKappa &&
                         coverage_side<Model>(c, y, rc.T_gr) !=
                             coverage_side<Model>(c, yt, rc.T_gr);
    y = yt;
    if (!arche::is_finite(w)) return false;
    if (crossed && ++crossings >= kMaxKinkCrossings) return false;
    if (w <= kNewtonKappa && !crossed) {
      for (double v : y)
        if (!arche::is_finite(v) || v < 0.0 || v > 1.0e50) return false;
      return true;
    }
  }
  return false;
}

// Fallback for a step the coupled Newton cannot solve: the species at a fixed trial
// temperature (species_at_T) and the energy equation G(T) = F_N as a bracketed root in T
// (Illinois false position). Across a temperature at which the model's right-hand side
// jumps, G may change sign without a root; the bracket then closes on the jump with a
// residual of opposite sign at its two ends. The step then ends on the jump with the
// convex combination of the two ends, y = (1 - a) y_a + a y_b with a = G_a / (G_a - G_b),
// and the same combination of their chemistry heat, radiative and CR rates: the solution
// that stays on a discontinuity whose two sides both drive the state towards it, the
// fraction a of the step taken under the right-hand side of end b. The specific internal
// energy is linear in y at fixed T, so the combination satisfies the energy equation up
// to the rounding of the two ends' temperatures, and it keeps every element and the
// charge, which both ends keep. The model's equations are not changed.
// The bracketed temperature root shared by fixed_T_step and saha_step: the species at a
// trial temperature come from `species_at(c, T, y)` (y holds a starting guess on entry and
// the composition on exit; false = no composition at this T). lw: the Lyman-Werner
// channels are part of the step's rates (false for the Saha composition).
//
// For the Saha composition (lw = false) the same root to the same bracket width is
// reached with fewer evaluations.  The first bracketing step is |G| of the first point,
// relative in T (G is the energy residual over e0, so it rises about as fast as ln T or
// faster, and that step crosses a nearby root), and the bracket is closed by secant steps
// through the last two points instead of by Illinois false position.  Not for the
// fallback: across the jumps it lands on, the secant has nothing to gain.
template <class Model, class SpeciesAt>
StepResult<Model> bracketed_T_step(
    double nH, const std::array<double, Model::N_sp>& y0, double T0, double h,
    const ChemParams& p, const ChemShielding& shield, const EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl, const Tolerance& tol,
    SpeciesAt species_at, PointCache<Model>* cache = nullptr,
    const GrainRelease<Model>* release = nullptr, bool lw = true,
    double T_seed = 0.0, bool rad_implicit = false) {
  constexpr int N = Model::N_sp;
  StepResult<Model> out;
  Context<Model> c;
  if (!make_context<Model>(nH, y0, T0, h, p, shield, tbl, es0, cache, c,
                           release, lw, rad_implicit)) {
    out.reason = SolveFailure::nonfinite;
    return out;
  }
  std::array<double, N> yw =
      y0;  // warm start carried across trial temperatures
  auto G = [&](double T, std::array<double, N>& y_at, Eval<Model>& ev) {
    y_at = yw;
    if (!species_at(c, T, y_at))
      return std::numeric_limits<double>::quiet_NaN();
    yw = y_at;
    evaluate<Model>(c, y_at, T, &ev);
    return ev.F[N];
  };
  std::array<double, N> ya{}, yb{};
  Eval<Model> ea, eb;
  // A seed (an estimate of the root) starts the search there with a first step of
  // rtol_T, growing fourfold up to the unseeded step; the root is the same.
  bool seeded = T_seed > 0.0 && arche::is_finite(T_seed) && T_seed != T0;
  double Ta = seeded ? T_seed : T0, Ga = G(Ta, ya, ea);
  if (seeded && !arche::is_finite(Ga)) {
    seeded = false;
    Ta = T0;
    Ga = G(Ta, ya, ea);
  }
  if (!arche::is_finite(Ga)) {
    out.reason = SolveFailure::temperature_bracket;
    return out;
  }
  // Bracket: G increases with T (energy and cooling both do), so step away from T0 in the
  // direction that changes the sign of G.
  double Tb = Ta, Gb = Ga;
  const double factor = Ga > 0.0 ? 0.8 : 1.25;
  double rel = tol.rtol_T;  // the seeded step
  // Saha: the first step goes down to below the bracket width, so that a first point at
  // the root closes the bracket with the second.
  const bool secant = !lw;
  if (secant)
    rel = std::max(0.75 * kRootRelTol, std::min(std::abs(Ga), 0.2));
  bool bracketed = (Ga == 0.0);
  for (int k = 0; k < 60 && !bracketed; ++k) {
    if ((secant || seeded) && rel < 0.25) {
      Tb = Ga > 0.0 ? Ta / (1.0 + rel) : Ta * (1.0 + rel);
      rel *= 4.0;
    } else {
      Tb = Ta * factor;
    }
    Gb = G(Tb, yb, eb);
    if (!arche::is_finite(Gb)) {
      out.reason = SolveFailure::temperature_bracket;
      return out;
    }
    if ((Gb > 0.0) != (Ga > 0.0) || Gb == 0.0) {
      bracketed = true;
    } else {
      Ta = Tb;
      Ga = Gb;
      ya = yb;
      ea = eb;
    }
  }
  if (!bracketed) {
    out.reason = SolveFailure::temperature_bracket;
    return out;
  }
  if (Ga == 0.0) {  // T0 is the root: both ends are that evaluation
    Tb = Ta;
    Gb = Ga;
    yb = ya;
    eb = ea;
  }
  // Illinois false position on [Ta, Tb] (either order), to the rounding level of T: the
  // residual left at a smooth root is carried into the chemistry heat, so it must be
  // negligible, and where the composition depends steeply on T (the Saha regime) a
  // bracket of even 1e-5 T leaves a residual that, carried into the heat call after call,
  // drifts the energy.
  const double t_tol = kRootRelTol;
  int side = 0;
  bool closed = (Ga == 0.0 || Gb == 0.0);
  // Saha: the last two points (p, then q) and the bracket width that the next few
  // steps must halve.
  double Tp = Ta, Gp = Ga, Tq = Tb, Gq = Gb;
  double width = std::abs(Tb - Ta);
  int slow = 0;
  for (int it = 0; it < 400 && !closed; ++it) {
    if (std::abs(Tb - Ta) <= t_tol * std::max(Ta, Tb)) {
      closed = true;
      break;
    }
    const double lo = std::min(Ta, Tb), hi = std::max(Ta, Tb);
    double Tc = (Ta * Gb - Tb * Ga) / (Gb - Ga);
    if (secant) {
      const double Ts = Tq - Gq * (Tq - Tp) / (Gq - Gp);
      if (Ts > lo && Ts < hi) Tc = Ts;
      // At least 0.6 of the closing width inside the bracket: a secant that has
      // converged onto one end then steps across the root and closes the bracket.
      const double step = 0.6 * t_tol * hi;
      Tc = std::min(std::max(Tc, lo + step), hi - step);
      if (hi - lo <= 0.5 * width) {
        width = hi - lo;
        slow = 0;
      } else if (++slow > 3) {  // no halving in 3 steps: bisect
        Tc = 0.5 * (lo + hi);
        slow = 0;
      }
    }
    if (!(Tc > lo && Tc < hi)) Tc = 0.5 * (Ta + Tb);
    std::array<double, N> yc{};
    Eval<Model> ec;
    const double Gc = G(Tc, yc, ec);
    if (!arche::is_finite(Gc)) {
      out.reason = SolveFailure::temperature_iterations;
      return out;
    }
    Tp = Tq;
    Gp = Gq;
    Tq = Tc;
    Gq = Gc;
    if ((Gc > 0.0) == (Gb > 0.0)) {
      Tb = Tc;
      Gb = Gc;
      yb = yc;
      eb = ec;
      if (side == -1) Ga *= 0.5;
      side = -1;
    } else {
      Ta = Tc;
      Ga = Gc;
      ya = yc;
      ea = ec;
      if (side == +1) Gb *= 0.5;
      side = +1;
    }
  }
  // An unclosed bracket is neither a root nor a jump: refuse the step (it is shortened).
  if (!closed && !(Ga == 0.0 || Gb == 0.0) &&
      !(std::abs(Tb - Ta) <= t_tol * std::max(Ta, Tb))) {
    out.reason = SolveFailure::temperature_iterations;
    return out;
  }
  // (Ga/Gb carry the Illinois down-weighting; the ends' own residuals are ea/eb.F[N].)
  // A closed bracket whose two ends both keep a residual above kJumpResidual, of opposite
  // sign, lies on a jump of the right-hand side: at a smooth root the ends' residuals are
  // at the rounding level of T. The step then ends on the jump (see above).
  const double Fa = ea.F[N], Fb = eb.F[N];
  if (std::abs(Fa) > kJumpResidual && std::abs(Fb) > kJumpResidual &&
      (Fa > 0.0) != (Fb > 0.0)) {
    const double w = Fa / (Fa - Fb);  // weight of end b, in (0, 1)
    auto mix = [w](double u, double v) { return (1.0 - w) * u + w * v; };
    std::array<double, N> ym{};
    for (int i = 0; i < N; ++i) ym[i] = mix(ya[i], yb[i]);
    const Radiative rm = mix_rates(ea.rad_end, eb.rad_end, w);
    const double Tm = mix(Ta, Tb);
    const double L_chem = mix(ea.L_chem, eb.L_chem);
    const double Gamma = mix(ea.Gamma, eb.Gamma);
    // What the combination leaves of the energy equation: the nonlinearity in T across
    // the rounding-level width of the bracket. Carried into the chemistry heat.
    const double Gm =
        (eos_energy<Model>(ym, Tm, c.p->mass_factor_per_h_nucleus) - c.e0 +
         h * (L_chem + c.rad_term(rm.total()) - Gamma)) /
        c.e0;
    const Eval<Model>& major = w < 0.5 ? ea : eb;
    out.ok = true;
    out.reason = SolveFailure::none;
    out.y = ym;
    out.T = Tm;
    out.var = major.var;
    out.L_chem = L_chem - Gm * c.e0 / h;
    out.Gamma = Gamma;
    out.rad_mean = c.rad_used(rm);
    out.rad_end = rm;
    out.es_end = major.es_end;
    return out;
  }
  // Keep the end with the smaller residual; carry what is left into the chemistry heat.
  const bool take_a = std::abs(Fa) <= std::abs(Fb);
  const double T = take_a ? Ta : Tb;
  const Eval<Model>& ev = take_a ? ea : eb;
  const double Gr = ev.F[N];
  out.ok = true;
  out.reason = SolveFailure::none;
  out.y = take_a ? ya : yb;
  out.T = T;
  out.var = ev.var;
  out.L_chem = ev.L_chem - Gr * c.e0 / h;
  out.Gamma = ev.Gamma;
  out.rad_mean = c.rad_used(ev.rad_end);
  out.rad_end = ev.rad_end;
  out.es_end = ev.es_end;
  return out;
}

template <class Model>
StepResult<Model> fixed_T_step(
    double nH, const std::array<double, Model::N_sp>& y0, double T0, double h,
    const ChemParams& p, const ChemShielding& shield, const EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl, const Tolerance& tol,
    PointCache<Model>* cache = nullptr,
    const GrainRelease<Model>* release = nullptr, double T_seed = 0.0,
    bool rad_implicit = false) {
  int newton = 0;
  auto at = [&](const Context<Model>& c, double T,
                std::array<double, Model::N_sp>& y) {
    return species_at_T<Model>(c, T, y, tol, newton);
  };
  StepResult<Model> out =
      bracketed_T_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, at,
                              cache, release, true, T_seed, rad_implicit);
  out.fallback = true;
  out.newton += newton;
  return out;
}

// Saha composition at T with the element and charge totals of y_in: the model's own
// SahaPolicy. false when it does not return a finite, non-negative composition.
template <class Model>
bool saha_at(double nH, double T, const ChemParams& p,
             const ReactionTable<Model::N_sp, Model::N_react>& tbl,
             const std::array<double, Model::N_sp>& y_in,
             std::array<double, Model::N_sp>& y) {
  y = y_in;
  Model::SahaPolicy::template solve<Model::N_sp, Model::N_react>(nH, T, p, y,
                                                                 tbl);
  for (double v : y)
    if (!arche::is_finite(v) || v < 0.0) return false;
  return true;
}

// A step in the Saha regime: the composition is the Saha state y_S(T) (element totals of
// the step's start state), the unknown is T alone, and the energy equation is the same
// as the network's (bracketed_T_step). The composition is the model's SahaPolicy; the
// temperature follows the EOS energy equation.
template <class Model>
StepResult<Model> saha_step(
    double nH, const std::array<double, Model::N_sp>& y0, double T0, double h,
    const ChemParams& p, const ChemShielding& shield, const EscOf<Model>& es0,
    const ReactionTable<Model::N_sp, Model::N_react>& tbl, const Tolerance& tol,
    PointCache<Model>* cache = nullptr,
    const GrainRelease<Model>* release = nullptr, double T_seed = 0.0) {
  // The Saha totals are those of the start state after the call's grain release over h.
  std::array<double, Model::N_sp> y_start = y0;
  if (release) apply_grain_release_to_start<Model>(*release, h, y_start);
  bool no_state = false;
  auto at = [&](const Context<Model>& c, double T,
                std::array<double, Model::N_sp>& y) {
    const bool found = saha_at<Model>(c.nH, T, p, tbl, y_start, y);
    no_state = no_state || !found;
    return found;
  };
  StepResult<Model> s =
      bracketed_T_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, at,
                              cache, release, false, T_seed);
  if (s.ok && crosses_T_rad(T0, s.T, p.T_rad)) {  // see the header: across T_rad
    const int newton = s.newton;
    no_state = false;
    // A failed re-solve is returned as failed: the mean's end state lies across T_rad.
    s = bracketed_T_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, at,
                                cache, release, false, T_seed, true);
    s.newton += newton;
    s.rad_resolved = true;
  }
  s.no_saha_state = !s.ok && no_state;
  return s;
}

// Lowest temperature [K] at which a step may start in the Saha regime. There H2 begins to
// dissociate, and above 1e18 cm^-3 the network reaches the Saha state within a free-fall
// time; in colder gas it does not (CO stays, where the Saha state has CH4).
inline constexpr double kSahaMinT = 2000.0;

// Whether a step from (y0, T0) is taken in the Saha regime: above saha_threshold_nH and
// kSahaMinT when use_saha, and -- with non-thermal ionisation -- only where
// saha_nonthermal_shift at the Saha state of T0 is within saha_nonthermal_tol.
// *no_state: that state was not found.
// Without non-thermal ionisation the state is not computed here: saha_step finds out
// (StepResult::no_saha_state).
template <class Model>
bool saha_regime(double nH, const std::array<double, Model::N_sp>& y0,
                 double T0, const ChemParams& p,
                 const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                 const std::array<double, 2 * Model::N_react>& var,
                 double* shift, bool* no_state, const ChemShielding& shield) {
  *shift = -1.0;
  *no_state = false;
  if (!(p.use_saha && nH > p.saha_threshold_nH && T0 >= kSahaMinT)) return false;
  const bool nonthermal = (p.zeta > 0.0) || (p.zeta_X > 0.0);
  if (!nonthermal) return true;
  if (!(p.saha_nonthermal_tol > 0.0)) return false;
  std::array<double, Model::N_sp> yS{};
  if (!saha_at<Model>(nH, T0, p, tbl, y0, yS)) {
    *no_state = true;
    return false;
  }
  if (uses_grain_continuum<Model>(p)) {
    Radiative rad;
    continuum_at<Model>(yS, nH, T0, p, shield, rad);
    ChemParams at_saha = p;
    at_saha.T_gr_K = rad.T_gr;
    *shift = saha_nonthermal_shift<Model>(nH, T0, yS, tbl, at_saha, var,
                                          shield.cnt_column, &rad.photons);
  } else {
    *shift = saha_nonthermal_shift<Model>(nH, T0, yS, tbl, p, var,
                                          shield.cnt_column);
  }
  return *shift <= p.saha_nonthermal_tol;
}

// One backward-Euler step: the coupled Newton, and fixed_T_step where it fails.
// end_rates = false: the caller needs only the end state (y, T), not the rates there.
// guess / lu_work: see StepGuess. A coupled Newton that fails from a guess is repeated
// from the start state before the fallback.
template <class Model>
StepResult<Model> be_step(double nH, const std::array<double, Model::N_sp>& y0,
                          double T0, double h, const ChemParams& p,
                          const ChemShielding& shield, const EscOf<Model>& es0,
                          const ReactionTable<Model::N_sp, Model::N_react>& tbl,
                          const Tolerance& tol,
                          PointCache<Model>* cache = nullptr,
                          bool end_rates = true,
                          const GrainRelease<Model>* release = nullptr,
                          const StepGuess<Model>* guess = nullptr,
                          DenseLU<Model::N_sp + 1>* lu_work = nullptr,
                          bool rad_implicit = false) {
  StepResult<Model> s =
      coupled_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, cache,
                          end_rates, release, guess, lu_work, rad_implicit);
  int newton = s.newton;
  if (!s.ok && guess && (guess->y || guess->lu)) {
    s = coupled_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, cache,
                            end_rates, release, nullptr, lu_work, rad_implicit);
    s.newton += newton;
    newton = s.newton;
  }
  if (!s.ok) {
    s = fixed_T_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, cache,
                            release, guess ? guess->T_seed : 0.0, rad_implicit);
    s.newton += newton;
  }
  // The start/end mean carried T across T_rad (see the header): solve the step again
  // with L_rad at its end state, from the start state. A failed re-solve is returned as
  // failed (the attempt is refused), not replaced by the mean's end state across T_rad.
  if (s.ok && !rad_implicit && crosses_T_rad(T0, s.T, p.T_rad)) {
    StepGuess<Model> g;
    if (guess) g.T_seed = guess->T_seed;
    StepResult<Model> r =
        be_step<Model>(nH, y0, T0, h, p, shield, es0, tbl, tol, cache,
                       end_rates, release, &g, lu_work, true);
    r.newton += s.newton;
    r.rad_resolved = true;
    return r;
  }
  return s;
}

// Rates of one solved step, in the ChemFullRates fields the interval average carries.
template <class Model>
void add_step_rates(const StepResult<Model>& s, double w, ChemFullRates& acc) {
  acc.Lambda_chem += w * s.L_chem;
  acc.Gamma_CR += w * s.Gamma;
  acc.Lambda_line += w * s.rad_mean.line;
  acc.Lambda_H2 += w * s.rad_mean.H2;
  acc.Lambda_HD += w * s.rad_mean.HD;
  acc.Lambda_Lya += w * s.rad_mean.Lya;
  acc.Lambda_CO += w * s.rad_mean.CO;
  acc.Lambda_OH += w * s.rad_mean.OH;
  acc.Lambda_H2O += w * s.rad_mean.H2O;
  acc.Lambda_CII += w * s.rad_mean.CII;
  acc.Lambda_CI += w * s.rad_mean.CI;
  acc.Lambda_OI += w * s.rad_mean.OI;
  acc.Lambda_gr += w * s.rad_mean.gr;
  acc.Lambda_gas += w * s.rad_mean.gas;
  acc.Lambda_cnt += w * s.rad_mean.cnt;
}

}  // namespace integ
}  // namespace arche
