// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// grain_evaporation.h — release of the metals locked in the dust as the grains
// evaporate (grain models), over one call of chem_integrate_adaptive.
//
// The dust amount follows the grain temperature: each constituent evaporates above
// its vaporization temperature, and the grains keep their size distribution, so the
// grain number in every charge state scales with the grain volume.  Above the
// silicate vaporization temperature the depleted metals return to the gas in
// proportion to the decrease of the grain volume [Nakauchi, Omukai & Susa 2021,
// MNRAS 502, 3394, sec. 2; Finocchi & Gail 1997].  The release is irreversible: it
// follows the smallest grain volume reached so far.
//
// State (species of the model):
//   y[Sp::X_s]  metal X locked in the dust, per H nucleus (X = C, O, Mg; the
//               full network also Na and K).  Counted as element X by the
//               conservation rows.
//   y[Sp::Gr_v] smallest grain volume reached so far, relative to the volume at
//               T -> 0 (vol_gr(rho, T_gr) / vol_gr(rho, 0)); 0 = not yet set.
//
// One call over dt, planned from its input state (the grain temperature T_gr at
// the input gas temperature, rho):
//   V      = vol_gr(rho, T_gr) / vol_gr(rho, 0)
//   f_all  = min(V / Gr_v, 1);  f_rel = f_all if T_gr >= 0.975 T_pyr(rho), else 1
//   vol_gr(rho, T_gr) = 0 (complete evaporation: V < kDustGone, cooling/grain.h):
//                    f_all = f_rel = 0
// and over the call
//   - each X_s releases the fraction 1 - f_rel to the neutral X at a constant
//     rate (X_s ends at f_rel X_s);
//   - the grain species (neutral and charged) decay at the first-order rate
//     -ln(f_all) / dt; their net charge goes to the electrons (full network,
//     while the metals are released: a net positive charge goes to K+, taken
//     from K, and the part that K cannot supply to the electrons);
//   - Gr_v becomes min(Gr_v, V) at a constant rate.
// The constant rates and the first-order sinks enter every backward-Euler step of
// the call (solve/integrator.h), so the released metals react while they are
// released.  A complete evaporation sets the remaining grain species to 0 at the
// end of the call (charge as above).
//
// Gr_v = 0 with grains present is set at the start of the call:
//   T_gr <  0.975 T_pyr(rho): to V.  Nothing is released in that call: the grains
//                    are taken as given at T_gr.
//   T_gr >= 0.975 T_pyr(rho): to V(0.975 T_pyr), and the call releases from there:
//                    the grains and the locked metals are taken as given at the
//                    onset of the release, as in a cell heated from below it.
// The two agree at 0.975 T_pyr.
//
// Where the release is applied as an amount (the start of a Saha step, and the
// targets of the conservation projection), a locked metal gives its gas species
// min(h r, X_s) over a width h, the same amount on both sides: the rates sum to
// X_s over dt, and h r can exceed X_s by a rounding error at h = dt.
//
// The release is taken from the call's input state because the caller applies
// the compression heating between calls: within a call the temperature moves
// only through the chemistry and the radiation.
// ---------------------------------------------------------------------------
#include <algorithm>
#include <array>
#include <cmath>

#include "cooling/grain.h"       // detail::vaptemp, detail::vol_gr
#include "core/species_index.h"
#include "core/state.h"          // phys

namespace arche {

template <class Model>
struct GrainRelease {
  static constexpr int N = Model::N_sp;
  bool active = false;
  std::array<double, N> src{};  // constant dy/dt over the call [1/s]
  double k = 0.0;               // first-order sink of the grain species [1/s]
  double k_share = 0.0;         // share of the grain charge lost -> K+ (from K);
                                // the rest to the electrons
  bool complete = false;        // complete evaporation in this call
  double V_end = 0.0;           // Gr_v at the end of the call (0 only when complete)
};

namespace grain_evap {

// vol_gr below which the grains are gone (complete evaporation).  vol_gr is exactly 0
// below the relative volume kDustGone (cooling/grain.h) and at least
// kDustGone * kVolGr0 ~ 5e-21 cm^3/g above it, so this tests vol_gr == 0.
constexpr double kVolumeGone = 1.0e-60;
// Fraction of T_pyr above which the locked metals are released.
constexpr double kReleaseFraction = 0.975;
// Floor of a remaining fraction in the first-order rate -ln(f) / dt.
constexpr double kFractionFloor = 1.0e-300;

// Net charge of the grain species, in units of e.
template <class Model>
double grain_charge(const std::array<double, Model::N_sp>& y) {
  using Sp = typename Model::Sp;
  double q = y[Sp::Grp] - y[Sp::Grm] - 2.0 * y[Sp::Gr2m];
  if constexpr (Model::grain_evaporation::has_gr2p) q += 2.0 * y[Sp::Gr2p];
  return q;
}

template <class Model>
bool has_grains(const std::array<double, Model::N_sp>& y) {
  using Sp = typename Model::Sp;
  bool any = y[Sp::Gr] > 0.0 || y[Sp::Grp] > 0.0 || y[Sp::Grm] > 0.0 ||
             y[Sp::Gr2m] > 0.0;
  if constexpr (Model::grain_evaporation::has_gr2p)
    any = any || y[Sp::Gr2p] > 0.0;
  return any;
}

// Calls f(locked, gas) for every locked metal X_s and the neutral gas species X
// it is released to.
template <class Model, class F>
void for_each_release_pair(F&& f) {
  using Sp = typename Model::Sp;
  f(int(Sp::C_s), int(Sp::C));
  f(int(Sp::O_s), int(Sp::O));
  f(int(Sp::Mg_s), int(Sp::Mg));
  if constexpr (Model::grain_evaporation::has_na_k) {
    f(int(Sp::Na_s), int(Sp::Na));
    f(int(Sp::K_s), int(Sp::K));
  }
}

// Adds rate * (the grains' sink at y) to out: the grain species at -k y, their
// charge to K+ (from K, the share k_share) and to the electrons.
template <class Model>
void add_sink(const GrainRelease<Model>& rel,
              const std::array<double, Model::N_sp>& y, double rate,
              std::array<double, Model::N_sp>& out) {
  using Sp = typename Model::Sp;
  const double k = rate * rel.k;
  out[Sp::Gr] -= k * y[Sp::Gr];
  out[Sp::Grp] -= k * y[Sp::Grp];
  out[Sp::Grm] -= k * y[Sp::Grm];
  out[Sp::Gr2m] -= k * y[Sp::Gr2m];
  if constexpr (Model::grain_evaporation::has_gr2p)
    out[Sp::Gr2p] -= k * y[Sp::Gr2p];
  const double dq = k * grain_charge<Model>(y);  // positive charge lost
  if constexpr (Model::grain_evaporation::has_na_k) {
    if (rel.k_share > 0.0) {
      out[Sp::Kp] += rel.k_share * dq;
      out[Sp::K] -= rel.k_share * dq;
      out[Sp::e] -= (1.0 - rel.k_share) * dq;
      return;
    }
  }
  out[Sp::e] -= dq;
}

}  // namespace grain_evap

// The release over a call of width dt from the input state.  Sets Gr_v in y
// when it is not yet set.  mH is m_H / m_p of the call
// (ChemParams::mass_factor_per_h_nucleus); the sublimation temperatures are those
// at rho = nH mH m_p.
template <class Model>
GrainRelease<Model> plan_grain_release(double nH, double T_gr, double dt,
                                       double mH,
                                       std::array<double, Model::N_sp>& y) {
  using Sp = typename Model::Sp;
  constexpr int N = Model::N_sp;
  GrainRelease<Model> rel;
  if (!grain_evap::has_grains<Model>(y)) return rel;
  const double rho = nH * (mH * phys::m_p);
  const double vol = detail::vol_gr(rho, T_gr);
  const double V = vol / detail::vol_gr(rho, 0.0);
  double T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol;
  detail::vaptemp(rho, T_ice, T_vo, T_ro, T_tr, T_ir, T_pyr, T_ol);
  const double T_release = grain_evap::kReleaseFraction * T_pyr;
  if (!(y[Sp::Gr_v] > 0.0)) {
    if (T_gr < T_release) {
      y[Sp::Gr_v] = V;
      return rel;
    }
    y[Sp::Gr_v] = detail::vol_gr(rho, T_release) / detail::vol_gr(rho, 0.0);
  }
  double f_all, f_rel;
  if (vol < grain_evap::kVolumeGone) {
    rel.complete = true;
    f_all = f_rel = 0.0;
  } else {
    f_all = std::min(V / y[Sp::Gr_v], 1.0);
    f_rel = (T_gr >= T_release) ? f_all : 1.0;
  }
  auto rate_of = [dt](double f) {
    return f < 1.0 ? -std::log(std::max(f, grain_evap::kFractionFloor)) / dt
                   : 0.0;
  };
  rel.k = rate_of(f_all);
  grain_evap::for_each_release_pair<Model>([&](int locked, int gas) {
    const double r = y[locked] * (1.0 - f_rel) / dt;
    rel.src[gas] += r;
    rel.src[locked] -= r;
  });
  if constexpr (Model::grain_evaporation::has_na_k) {
    // The grains lose the charge q (1 - e^(-k t)) by the time t, while K gains r t from
    // K_s.  With the share s <= (K + r / k) / q, s q (1 - e^(-k t)) <= K + r t at every
    // t: the release does not take more K than there is.  f_rel < 1 implies k > 0.
    const double q = grain_evap::grain_charge<Model>(y);
    if (f_rel < 1.0 && q > 0.0) {
      const double k_supply = std::max(y[Sp::K], 0.0) +
                              std::max(rel.src[Sp::K], 0.0) / rel.k;
      rel.k_share = k_supply < q ? k_supply / q : 1.0;
    }
  }
  const double V_end = rel.complete ? 0.0 : std::min(y[Sp::Gr_v], V);
  rel.src[Sp::Gr_v] = (V_end - y[Sp::Gr_v]) / dt;
  rel.V_end = V_end;
  bool any = rel.k > 0.0;
  for (int i = 0; i < N && !any; ++i) any = rel.src[i] != 0.0;
  rel.active = any;
  return rel;
}

namespace grain_evap {

// dr/dy of the sinks, column by column: the sink is linear in the grain species.
template <class Model>
void add_sink_jacobian(const GrainRelease<Model>& rel,
                       std::array<double, Model::N_sp * Model::N_sp>& J) {
  using Sp = typename Model::Sp;
  constexpr int N = Model::N_sp;
  auto column = [&](int j, double q) {
    J[j * N + j] -= rel.k;
    const double dq = rel.k * q;  // d(positive charge lost)/dy_j
    if constexpr (Model::grain_evaporation::has_na_k) {
      if (rel.k_share > 0.0) {
        J[Sp::Kp * N + j] += rel.k_share * dq;
        J[Sp::K * N + j] -= rel.k_share * dq;
        J[Sp::e * N + j] -= (1.0 - rel.k_share) * dq;
        return;
      }
    }
    J[Sp::e * N + j] -= dq;
  };
  column(Sp::Gr, 0.0);
  column(Sp::Grp, 1.0);
  column(Sp::Grm, -1.0);
  column(Sp::Gr2m, -2.0);
  if constexpr (Model::grain_evaporation::has_gr2p) column(Sp::Gr2p, 2.0);
}

template <class Model>
void add_sinks_and_jacobian(const GrainRelease<Model>& rel,
                            const std::array<double, Model::N_sp>& y,
                            std::array<double, Model::N_sp>& r,
                            std::array<double, Model::N_sp * Model::N_sp>& J) {
  add_sink<Model>(rel, y, 1.0, r);
  add_sink_jacobian<Model>(rel, J);
}

// y += what the constant rates move over a width h.  A locked metal gives to its gas
// species the amount t = min(h r, y_locked), the same amount on both sides, so the
// locked metal cannot round below 0 (the rates sum to y_locked over dt, and h r can
// exceed y_locked by a rounding error at h = dt) and the element is conserved.  Gr_v is
// bounded below by the call's V_end in the same way.
template <class Model>
void apply_release_amount(const GrainRelease<Model>& rel, double h,
                          std::array<double, Model::N_sp>& y) {
  const std::array<double, Model::N_sp> y_in = y;
  for (int i = 0; i < Model::N_sp; ++i) y[i] += h * rel.src[i];  // Gr_v; pairs replaced below
  for_each_release_pair<Model>([&](int locked, int gas) {
    const double t = std::max(0.0, std::min(h * rel.src[gas], y_in[locked]));
    y[locked] = y_in[locked] - t;
    y[gas] = y_in[gas] + t;
  });
  // Gr_v falls at the constant rate (V_end - Gr_v) / dt; h src can pass V_end by a
  // rounding error at h = dt.  V_end is the lower bound: 0 only for a complete
  // evaporation.  A bound at 0 would turn a positive V_end that rounds to 0 into
  // "not yet set" (Gr_v = 0, see plan_grain_release) and lose the minimum.
  using Sp = typename Model::Sp;
  y[Sp::Gr_v] = std::max(rel.V_end, y[Sp::Gr_v]);
}

template <class Model>
void release_start(const GrainRelease<Model>& rel, double h,
                   std::array<double, Model::N_sp>& y) {
  using Sp = typename Model::Sp;
  apply_release_amount<Model>(rel, h, y);
  // A locked metal that arrives below 0 stays there in apply_release_amount (t = 0):
  // conservation::project shares an element row's repair among its carriers, the
  // reservoirs included.  The Saha start state must be non-negative (saha_at), so the
  // clamp brings the input to the reservoir's physical bound before that test runs.
  for_each_release_pair<Model>([&](int locked, int) {
    if (rel.src[locked] < 0.0 && y[locked] < 0.0) y[locked] = 0.0;
  });
  const double decay = 1.0 + h * rel.k;
  y[Sp::Gr] /= decay;
  y[Sp::Grp] /= decay;
  y[Sp::Grm] /= decay;
  y[Sp::Gr2m] /= decay;
  if constexpr (Model::grain_evaporation::has_gr2p) y[Sp::Gr2p] /= decay;
}

template <class Model>
void remove_grains(std::array<double, Model::N_sp>& y) {
  using Sp = typename Model::Sp;
  const double q = grain_charge<Model>(y);
  double to_k = 0.0;  // charge taken by K -> K+, at most the K there is
  if constexpr (Model::grain_evaporation::has_na_k) {
    to_k = std::min(std::max(q, 0.0), std::max(y[Sp::K], 0.0));
    y[Sp::Kp] += to_k;
    y[Sp::K] -= to_k;
  }
  y[Sp::e] -= q - to_k;
  y[Sp::Gr] = y[Sp::Grp] = y[Sp::Grm] = y[Sp::Gr2m] = 0.0;
  if constexpr (Model::grain_evaporation::has_gr2p) y[Sp::Gr2p] = 0.0;
}

}  // namespace grain_evap

// The functions below are called for every model; they act only on grain models.

// The grains' first-order sinks at y, added to the rates r and their Jacobian J.
template <class Model>
void add_grain_sinks(const GrainRelease<Model>& rel,
                     const std::array<double, Model::N_sp>& y,
                     std::array<double, Model::N_sp>& r,
                     std::array<double, Model::N_sp * Model::N_sp>& J) {
  if constexpr (Model::has_grain)
    grain_evap::add_sinks_and_jacobian<Model>(rel, y, r, J);
}

// The same, split: the sinks added to the rates alone, and their Jacobian alone.
template <class Model>
void add_grain_sink_rates(const GrainRelease<Model>& rel,
                          const std::array<double, Model::N_sp>& y,
                          std::array<double, Model::N_sp>& r) {
  if constexpr (Model::has_grain) grain_evap::add_sink<Model>(rel, y, 1.0, r);
}

template <class Model>
void add_grain_sink_jacobian(const GrainRelease<Model>& rel,
                             std::array<double, Model::N_sp * Model::N_sp>& J) {
  if constexpr (Model::has_grain) grain_evap::add_sink_jacobian<Model>(rel, J);
}

// out += h * (the grains' sink at y): the change a backward-Euler step of width h
// ending at y makes through the sinks.
template <class Model>
void add_grain_sink_change(const GrainRelease<Model>& rel,
                           const std::array<double, Model::N_sp>& y, double h,
                           std::array<double, Model::N_sp>& out) {
  if constexpr (Model::has_grain) grain_evap::add_sink<Model>(rel, y, h, out);
}

// The start state of a Saha step of width h: the constant rates applied, the grain
// species decayed as a backward-Euler step does (the Saha state sets the
// electrons from the grains' charge).
template <class Model>
void apply_grain_release_to_start(const GrainRelease<Model>& rel, double h,
                                  std::array<double, Model::N_sp>& y) {
  if constexpr (Model::has_grain) grain_evap::release_start<Model>(rel, h, y);
}

// y += the metals the release moves over a width h from y (the targets of the
// conservation projection are the step's start state plus this).
template <class Model>
void apply_grain_release_amount(const GrainRelease<Model>& rel, double h,
                                std::array<double, Model::N_sp>& y) {
  if constexpr (Model::has_grain) grain_evap::apply_release_amount<Model>(rel, h, y);
}

// After a call with complete evaporation: the remaining grain species to 0, their
// net charge to the electrons (a positive one to K+, from K, as far as K reaches).
template <class Model>
void finish_grain_release(const GrainRelease<Model>& rel,
                          std::array<double, Model::N_sp>& y) {
  if constexpr (Model::has_grain) {
    if (rel.complete) grain_evap::remove_grains<Model>(y);
  }
}

}  // namespace arche
