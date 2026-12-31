// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// interval.h — what the drivers of one chemistry interval share: the backward-Euler
// loop of chem_integrate_adaptive (solve/chemistry.h) and the BDF continuation
// (solve/bdf.h).
//
//   IntervalInputs<Model>    — the call's fixed inputs
//   IntervalProgress<Model>  — what the accepted steps have built: the time reached,
//                              the rate sums, the end state's radiative and escape
//                              states, the solve status; reject() and accept()
//   LastStep<N>              — the start and width of the latest accepted step
//   attempt_params<Model>    — the parameters of an attempt from a temperature
//   project_step<Model>      — the projection of a step's solution onto the invariants
//
// A driver reads the inputs, advances the progress and the cell, and leaves both in a
// state another driver can continue from.
// ---------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cmath>

#include "core/state.h"  // ChemParams, ChemShielding, ChemFullRates, SolveStatus
#include "solve/conservation.h"
#include "solve/grain_evaporation.h"  // GrainRelease
#include "solve/integrator.h"         // integ::Tolerance, Radiative, EscOf

namespace arche {

// The rate fields of ChemFullRates that chem_integrate_adaptive averages over the
// accepted steps (weighted by their widths).
inline constexpr double ChemFullRates::*thermal_components[] = {
    &ChemFullRates::Lambda_net, &ChemFullRates::Lambda_line,
    &ChemFullRates::Lambda_cnt, &ChemFullRates::Lambda_chem,
    &ChemFullRates::Gamma_CR,   &ChemFullRates::Gamma_X,
    &ChemFullRates::Lambda_H2,  &ChemFullRates::Lambda_HD,
    &ChemFullRates::Lambda_Lya, &ChemFullRates::Lambda_CO,
    &ChemFullRates::Lambda_OH,  &ChemFullRates::Lambda_H2O,
    &ChemFullRates::Lambda_CII, &ChemFullRates::Lambda_CI,
    &ChemFullRates::Lambda_OI,  &ChemFullRates::Lambda_gr,
    &ChemFullRates::Lambda_gas};

// The fixed inputs of one call. h_min: the interval's resolution (the drivers stop once
// less than it remains); mH: m_H / m_p of the call
// (ChemParams::mass_factor_per_h_nucleus).
template <class Model>
struct IntervalInputs {
  double nH, dt, h_min, mH;
  const ChemParams& params;  // the caller's
  const ChemShielding& shield;
  const ReactionTable<Model::N_sp, Model::N_react>& tbl;
  integ::Tolerance tol;
  const GrainRelease<Model>* release;  // grain evaporation of the call, or none
};

// What the accepted steps of one call have built.
template <class Model>
struct IntervalProgress {
  double t = 0.0;  // the time reached [s]
  ChemParams p;    // the call's parameters; T_gr_K the latest step's end value
  ChemFullRates acc;         // sums of h * rate over the accepted steps
  integ::Radiative end;      // the latest accepted step's end state
  integ::EscOf<Model> es{};  // the escape state there
  SolveStatus st;
  // A Saha step of this call found no composition: the rest of the call is the network's.
  bool no_saha = false;

  // An attempt of width h refused for `why`.
  void reject(SolveFailure why, double h) {
    ++st.rejected_substeps;
    ++st.rejections_by_reason[static_cast<int>(why)];
    if (st.last_failure_run > 0 && why == st.last_failure) {
      ++st.last_failure_run;
    } else {
      st.last_failure_run = 1;
      st.last_failure_run_h = h;
    }
    st.last_failure = why;
  }

  // An accepted step of width h with the rates sr (the caller has written its end state
  // into the cell), ending in the radiative and escape states rad_end, es_end.
  void accept(double h, const ChemFullRates& sr,
              const integ::Radiative& rad_end,
              const integ::EscOf<Model>& es_end) {
    for (auto field : thermal_components) acc.*field += h * (sr.*field);
    end = rad_end;
    es = es_end;
    if constexpr (Model::has_grain) p.T_gr_K = end.T_gr;
    t += h;
    ++st.accepted_substeps;
    st.last_failure_run = 0;
    st.last_failure_run_h = 0.0;
    st.internal_step = h;
  }
};

// The start (y0, T0) and the width h of the latest accepted step; h = 0: none, or no
// temperature trend to take from it.
template <int N>
struct LastStep {
  std::array<double, N> y0{};
  double T0 = 0.0, h = 0.0;
};

// The parameters of an attempt from temperature T0: p with, for the grain models, the
// grain temperature at T0 -- the seed of the attempt's solves and the value the Saha
// test's rate coefficients use.
template <class Model>
ChemParams attempt_params(const IntervalInputs<Model>& in, const ChemParams& p,
                          double T0, const std::array<double, Model::N_sp>& y) {
  ChemParams pa = p;
  if constexpr (Model::has_grain) {
    integ::Radiative r0;
    integ::continuum_at<Model>(y, in.nH, T0, p, in.shield, r0);
    pa.T_gr_K = r0.T_gr;
  }
  return pa;
}

// The projection of a step's solution y_solved onto the invariants of `target` (the
// step start's totals plus what the grain release changed over the step) into y_out.
// The repair must itself be inside the tolerance: a step whose solve broke an element
// or the charge by more than the error weights allow is refused (and shortened by the
// caller), not silently repaired -- the projection's own limit (1e-2 of each species,
// or an absolute move of at most kMaxAbsShift) is far looser than rtol. Returns
// SolveFailure::none, or the cause of the refusal (carry then unchanged).
// check_weights = false (ChemSolver::per_species_substep) skips the comparison with the
// error weights: only the projection's own limit refuses the step.
template <class Model>
SolveFailure project_step(const IntervalInputs<Model>& in,
                          const std::array<double, Model::N_sp>& target,
                          const std::array<double, Model::N_sp>& y_solved,
                          std::array<double, Model::N_sp>& y_out,
                          std::array<double, conservation::kMaxRows>& carry,
                          SolveStatus& st, bool check_weights = true) {
  constexpr int N = Model::N_sp;
  y_out = y_solved;
  const auto carry_before = carry;
  bool projected = conservation::project<N>(
      in.tbl.invariants.data(), in.tbl.n_invariants,
      in.tbl.charge_invariant_row, target, y_out, carry);
  if (projected && check_weights) {
    for (int i = 0; i < N && projected; ++i) {
      const double w =
          in.tol.atol +
          in.tol.rtol * std::max(std::abs(y_out[i]), std::abs(y_solved[i]));
      if (std::abs(y_out[i] - y_solved[i]) > w) projected = false;
    }
    if (!projected) carry = carry_before;
  }
  if (!projected)
    return in.tbl.n_invariants == 0 ? SolveFailure::invariants_unavailable
                                    : SolveFailure::projection_rejected;
  for (int i = 0; i < N; ++i)
    st.projection_max_relative =
        std::max(st.projection_max_relative,
                 std::abs(y_out[i] - y_solved[i]) /
                     std::max(std::abs(y_solved[i]), 1.e-300));
  return SolveFailure::none;
}

}  // namespace arche
