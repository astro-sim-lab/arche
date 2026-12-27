// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// chem_cell.h — the per-cell state of the chemistry module, ChemCell<Model>:
// the chemical state, the inter-step reaction rate cache and the integration
// history the next call starts from. solve/chemistry.h includes it.
// ---------------------------------------------------------------------------

#include <array>
#include <type_traits>

#include "cooling/cooling_molecular.h"  // EscapeState
#include "core/state.h"                 // ChemState
#include "solve/conservation.h"         // conservation::kMaxRows

namespace arche {

// ---------------------------------------------------------------------------
// Empty — placeholder for models without escape-probability state.
// ---------------------------------------------------------------------------
struct Empty {};

// ---------------------------------------------------------------------------
// ChemCell<Model>
//
// Bundles a per-cell chemical state with the inter-step reaction rate cache
// (var[2*N_react]).  For models with escape-probability cooling (has_escape),
// an EscapeState member is included; otherwise an empty placeholder.
//
// Thread safety: each thread/cell must own its own ChemCell.
// ReactionTable and ChemParams are read-only and can be shared.
// ---------------------------------------------------------------------------
template <class Model>
struct ChemCell {
  ChemState<Model::N_sp> state{};
  std::array<double, 2 * Model::N_react> var{};
  std::conditional_t<Model::has_escape, EscapeState, Empty> es{};
  // Sub-ulp remainder of the element-conservation projection, one entry per
  // invariant row (solve/conservation.h).  Cleared with var: it belongs to the
  // integration history of this cell, not to its physical state.
  // Because it is history and not state, restoring a saved ChemState does NOT
  // restore it, and a caller that reuses one ChemCell as scratch across many
  // fluid cells carries the previous cell's remainder into the next cell's
  // first step.  Call reset_var() between cells; the un-reset error is bounded
  // by half an ulp of the element total.
  std::array<double, conservation::kMaxRows> cons_carry{};
  // The step size the integrator's error control proposed at the end of the last call
  // and the conditions it was found under (nH, T_K, and the shielding inputs zeta,
  // J_LW21, cnt_column).  The next call starts with it where those conditions changed
  // by at most kStepHintMaxChange (chem_integrate_adaptive); h = 0: none.  History,
  // like cons_carry: reset_var() clears it.
  struct StepHint {
    double h = 0.0, nH = 0.0, T_K = 0.0, zeta = 0.0, J_LW21 = 0.0,
           cnt_column = 0.0;
  } step_hint{};

  void reset_var() noexcept {
    var.fill(0.0);
    cons_carry.fill(0.0);
    step_hint = StepHint{};
  }
};

// Largest relative change of nH, T and the shielding inputs between calls for which the
// last call's proposed step size starts the next call.
constexpr double kStepHintMaxChange = 0.1;

}  // namespace arche
