// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
// Charge neutralisation where the only charge carriers are traces: the projection has to
// remove ions entirely.
//   1. The projection itself, on mixtures of singly and doubly charged traces: accepted
//      whatever the rounding, non-negative, neutral, elements and grains conserved; a
//      species above kMaxAbsShift is not removed.
//   2. The first call on a gas whose only charge is a small excess of one species, or
//      that has none: all four models, double and float hosts, and per_species_substep
//      on the primordial models.  A net charge above atol is rejected by both hosts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "api/arche_capi.h"
#include "core/species_catalog.h"
#include "core/species_composition.h"
#include "models/metal_grain/minimal.h"
#include "models/metal_grain/traits.h"
#include "models/primordial/minimal.h"
#include "models/primordial/traits.h"
#include "solve/element_totals.h"

namespace {

using arche::SpId;
namespace cons = arche::conservation;
namespace totals = arche::element_totals;

constexpr int kNCat = totals::kNCat;
using Catalog = std::array<double, kNCat>;

int failures = 0;

void check(bool ok, const std::string& what) {
  if (ok) return;
  if (++failures <= 20) std::fprintf(stderr, "FAIL %s\n", what.c_str());
}

double& at(Catalog& y, SpId s) { return y[static_cast<std::size_t>(s)]; }

double row_sum(int row, const Catalog& y) {
  long double s = 0.0L;
  for (int i = 0; i < kNCat; ++i)
    s += static_cast<long double>(
             totals::detail::kRows[static_cast<std::size_t>(row) * kNCat + i]) *
         static_cast<long double>(y[i]);
  return static_cast<double>(s);
}

bool project(const Catalog& y_in, Catalog& y) {
  std::array<double, cons::kMaxRows> carry{};
  return cons::project<kNCat>(totals::detail::kRows.data(), cons::kMaxRows,
                              totals::detail::kChargeRow, y_in, y, carry);
}

struct Ion {
  SpId ion;
  std::array<SpId, 2> from;  // the neutral atoms it is made of; Count = none
};

void projection_of_traces() {
  constexpr SpId none = SpId::Count;
  const Ion Hp{SpId::Hp, {SpId::H, none}}, Dp{SpId::Dp, {SpId::D, none}};
  const Ion Lip{SpId::Lip, {SpId::Li, none}},
      Hepp{SpId::Hepp, {SpId::He, none}};
  const Ion Mgp{SpId::Mgp, {SpId::Mg, none}}, Cp{SpId::Cp, {SpId::C, none}};
  const Ion OHp{SpId::OHp, {SpId::O, SpId::H}};
  const Ion el{SpId::e, {none, none}}, Gr2m{SpId::Gr2m, {SpId::Gr, none}};
  const Ion Grm{SpId::Grm, {SpId::Gr, none}};
  const std::vector<std::vector<Ion>> mixtures = {
      {Hp},
      {Hp, Dp, Lip},
      {Hp, Hepp},
      {Hp, OHp, Cp, Mgp},
      {Hp, Hepp, Dp, Lip, Cp, Mgp, OHp},
      {el},
      {el, Grm, Gr2m},
      {Hp, el, Hepp, Gr2m, Mgp}};
  std::mt19937_64 rng(227);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (std::size_t k = 0; k < mixtures.size(); ++k) {
    for (int t = 0; t < 2000; ++t) {
      Catalog y_in{};
      for (const auto& [s, v] : {std::pair{SpId::H, 0.9988},
                                 {SpId::H2, 5.7e-4},
                                 {SpId::He, 0.082},
                                 {SpId::D, 2.5e-5},
                                 {SpId::HD, 1.9e-7},
                                 {SpId::Li, 4.4e-10},
                                 {SpId::C, 1.e-7},
                                 {SpId::O, 3.e-7},
                                 {SpId::Mg, 1.e-9},
                                 {SpId::Gr, 2.6e-13}})
        at(y_in, s) = v * (0.8 + 0.4 * u(rng));
      Catalog y = y_in;
      for (const Ion& ion : mixtures[k]) {
        const double v =
            std::pow(10.0, -30.0 + 13.5 * u(rng));  // 1e-30 .. 3e-17
        at(y, ion.ion) = v;
        for (SpId a : ion.from)
          if (a != SpId::Count) at(y, a) -= v;
      }
      const std::string what = "projection, mixture " + std::to_string(k) +
                               " draw " + std::to_string(t);
      const Catalog solved = y;
      check(project(y_in, y), what + ": declined");
      // What is left of a charge cancelled among the carriers is their rounding.
      double carried = 0.0;
      for (int i = 0; i < kNCat; ++i) {
        check(y[i] >= 0.0, what + ": negative abundance");
        const double q =
            arche::composition::composition_of(static_cast<SpId>(i)).q;
        carried += std::abs(q) * std::max(y[i], solved[i]);
      }
      check(
          std::abs(row_sum(totals::detail::kChargeRow, y)) <= 1.e-15 * carried,
          what + ": charged");
      for (int r = 0; r < totals::kN; ++r)
        check(std::abs(row_sum(r, y) - row_sum(r, y_in)) <=
                  1.e-15 * row_sum(r, y_in),
              what + ": total " + std::to_string(r) + " not conserved");
    }
  }
  // Above kMaxAbsShift nothing is removed: the projection declines and leaves y alone.
  for (SpId s : {SpId::Hp, SpId::Hepp}) {
    Catalog y_in{};
    at(y_in, SpId::H) = 1.0;
    at(y_in, SpId::He) = 0.08;
    Catalog y = y_in;
    at(y, s) = 2.0 * cons::kMaxAbsShift;
    const Catalog before = y;
    check(!project(y_in, y) && y == before,
          "a species above kMaxAbsShift was removed");
  }
}

// One call on `calls` random gases in which `carrier` holds the charge `excess` per H
// nucleus and no other species a charge.  accepted = false: the call has to be rejected.
template <class Species>
void first_call(const char* name, const char* table, int solver, SpId carrier,
                double excess, int calls, bool accepted = true) {
  if (Species::local(carrier) < 0) return;
  std::unique_ptr<ArcheModelRuntime, decltype(&arche_model_destroy)> model(
      arche_model_create(name, table), arche_model_destroy);
  if (!model || arche_model_n_species(model.get()) != Species::N) {
    check(false, std::string(name) + ": no model");
    return;
  }
  ArcheChemParams p;
  arche_chem_params_init(&p);
  p.mass_per_h = ARCHE_MASS_PER_H_COMPOSITION;
  p.T_rad = 54.5;
  p.T_gr_K = 54.5;
  p.Z_metal = 1.e-3;
  p.solver = solver;
  ArcheChemShielding shield;
  arche_chem_shielding_init(&shield);

  std::mt19937_64 rng(20264019);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (int k = 0; k < 2 * calls; ++k) {
    const bool single = k % 2 == 1;
    std::vector<double> y(Species::N, 0.0);
    const auto set = [&](SpId s, double v) {
      const double f = 0.8 + 0.4 * u(rng);
      if (Species::local(s) >= 0) y[Species::local(s)] = v * f;
    };
    set(SpId::H, 0.9989), set(SpId::H2, 5.7e-4), set(SpId::He, 0.0833);
    set(SpId::D, 2.5e-5), set(SpId::HD, 1.9e-7), set(SpId::Li, 4.4e-10);
    set(SpId::C, 1.e-7), set(SpId::O, 3.e-7), set(SpId::Mg, 1.e-9);
    set(SpId::Gr, 2.6e-13), set(SpId::C_s, 2.5e-7), set(SpId::O_s, 1.7e-7);
    set(SpId::Mg_s, 3.5e-8), set(SpId::Na_s, 2.e-9), set(SpId::K_s, 1.e-10);
    if (Species::local(SpId::Gr_v) >= 0) y[Species::local(SpId::Gr_v)] = 1.0;
    set(carrier,
        excess / std::abs(arche::composition::composition_of(carrier).q));
    const double nH = std::pow(10.0, 1.0 + 7.0 * u(rng));   // 1e1 .. 1e8 cm^-3
    const double T_K = std::pow(10.0, 1.9 + 1.6 * u(rng));  // 80 .. 3200 K
    const std::string what =
        std::string(name) + (single ? " float" : " double") + " solver " +
        std::to_string(solver) + " charge species " +
        std::to_string(static_cast<int>(carrier)) + " at " +
        std::to_string(excess * 1.e18) + "e-18, call " + std::to_string(k / 2);

    std::unique_ptr<ArcheModelCell, decltype(&arche_model_cell_free)> cell(
        arche_model_cell_create(model.get()), arche_model_cell_free);
    double before[ARCHE_N_ELEMENT_TOTALS], after[ARCHE_N_ELEMENT_TOTALS];
    int rc = ARCHE_OK, solver_failed = 0, projected = 0;
    double total_tolerance = 1.e-12;
    if (single) {
      std::vector<float> yf(y.begin(), y.end());
      float totals_f[ARCHE_N_ELEMENT_TOTALS];
      check(arche_model_element_totals_f(model.get(), yf.data(), totals_f) ==
                ARCHE_OK,
            what + ": totals");
      std::copy(totals_f, totals_f + ARCHE_N_ELEMENT_TOTALS, before);
      ArcheHostCellF host{};
      host.y = yf.data();
      host.totals = totals_f;
      host.nH = static_cast<float>(nH);
      host.T_K = static_cast<float>(T_K);
      ArcheChemFullRatesF r{};
      rc = arche_model_step_host_f(model.get(), cell.get(), &host, 1.e6, &p,
                                   &shield, &r);
      solver_failed = r.solver_failed, projected = r.conservation_projected;
      y.assign(yf.begin(), yf.end());
      total_tolerance = 1.e-6;  // y rounded to float
    } else {
      check(arche_model_element_totals_d(model.get(), y.data(), before) ==
                ARCHE_OK,
            what + ": totals");
      ArcheHostCellD host{};
      host.y = y.data();
      host.nH = nH;
      host.T_K = T_K;
      ArcheChemFullRates r{};
      rc = arche_model_step_host_d(model.get(), cell.get(), &host, 1.e6, &p,
                                   &shield, &r);
      solver_failed = r.solver_failed, projected = r.conservation_projected;
    }
    if (!accepted) {
      check(rc == ARCHE_ERR_INVALID_ARGUMENT, what + ": not rejected");
      continue;
    }
    check(rc == ARCHE_OK && !solver_failed && projected,
          what + ": failed, code " + std::to_string(rc));
    if (rc != ARCHE_OK || solver_failed) continue;
    check(
        arche_model_element_totals_d(model.get(), y.data(), after) == ARCHE_OK,
        what + ": totals");
    double net = 0.0;
    for (int i = 0; i < Species::N; ++i) {
      check(y[i] >= 0.0, what + ": negative abundance");
      net += arche::composition::composition_of(Species::canonical(i)).q * y[i];
    }
    check(std::abs(net) <= 1.e-14, what + ": charged");
    for (int j = 0; j < ARCHE_N_ELEMENT_TOTALS; ++j)
      check(std::abs(after[j] - before[j]) <= total_tolerance * before[j],
            what + ": total " + std::to_string(j) + " not conserved");
  }
}

// The state in which the refusal was found: one attempt has to do, and H+ is exactly zero.
template <class Species>
void one_attempt(const char* name) {
  std::unique_ptr<ArcheModelRuntime, decltype(&arche_model_destroy)> model(
      arche_model_create(name, PRIM_CHEM_TABLE), arche_model_destroy);
  if (!model || arche_model_n_species(model.get()) != Species::N) {
    check(false, std::string(name) + ": no model");
    return;
  }
  ArcheChemParams p;
  arche_chem_params_init(&p);
  p.mass_per_h = ARCHE_MASS_PER_H_COMPOSITION;
  p.T_rad = 54.5;
  ArcheChemShielding shield;
  arche_chem_shielding_init(&shield);
  std::mt19937_64 rng(20264019);
  std::uniform_real_distribution<double> nudge(-1.e-14, 1.e-14);
  for (int k = 0; k < 64; ++k) {
    std::unique_ptr<ArcheModelCell, decltype(&arche_model_cell_free)> cell(
        arche_model_cell_create(model.get()), arche_model_cell_free);
    std::vector<double> y(Species::N, 0.0);
    y[Species::local(SpId::H)] = 0.99885298775604;
    y[Species::local(SpId::H2)] = 5.730106869508845e-4;
    y[Species::local(SpId::e)] = 5.e-15;
    y[Species::local(SpId::He)] = 0.08188810994084739;
    y[Species::local(SpId::D)] = 2.5081076963847966e-5;
    y[Species::local(SpId::HD)] = 1.8838177182816027e-7;
    y[Species::local(SpId::Li)] = 4.4424752628516144e-10;
    y[Species::local(SpId::LiH)] = 4.751662561624476e-20;
    ArcheHostCellD host{};
    host.y = y.data();
    host.nH = 1.e4 * (1 + nudge(rng));
    host.T_K = 300.0 * (1 + nudge(rng));
    for (double& v : y) v *= 1 + nudge(rng);
    ArcheChemFullRates r{};
    const int rc = arche_model_step_host_d(model.get(), cell.get(), &host, 1.e6,
                                           &p, &shield, &r);
    check(rc == ARCHE_OK && !r.solver_failed && r.conservation_projected &&
              r.attempted_substeps == 1 && r.accepted_substeps == 1 &&
              y[Species::local(SpId::Hp)] == 0.0,
          std::string(name) + " nudge " + std::to_string(k) + ": " +
              std::to_string(r.attempted_substeps) + " attempts, H+ " +
              std::to_string(y[Species::local(SpId::Hp)] * 1.e30) + "e-30");
  }
}

}  // namespace

int main() {
  projection_of_traces();
  one_attempt<arche::zero_metal::Species>("Nakauchi2019");
  one_attempt<arche::zero_metal_minimal::Species>("Nakauchi2019_Minimal");
  const auto all_models = [](SpId carrier, double excess, int calls,
                             bool accepted) {
    for (int solver : {ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE,
                       ARCHE_SOLVER_PER_SPECIES_SUBSTEP}) {
      first_call<arche::zero_metal::Species>("Nakauchi2019", PRIM_CHEM_TABLE,
                                             solver, carrier, excess, calls,
                                             accepted);
      first_call<arche::zero_metal_minimal::Species>(
          "Nakauchi2019_Minimal", PRIM_CHEM_TABLE, solver, carrier, excess,
          calls, accepted);
    }
    first_call<arche::metal_grain::Species>(
        "Nakauchi2021", METAL_CHEM_TABLE, ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE,
        carrier, excess, (calls + 1) / 2, accepted);
    first_call<arche::metal_grain_minimal::Species>(
        "Nakauchi2021_Minimal", METAL_CHEM_TABLE,
        ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE, carrier, excess, calls, accepted);
  };
  all_models(SpId::e, 0.0, 16, true);
  for (double excess : {1.e-19, 5.e-17, 5.e-15}) {
    all_models(SpId::e, excess, 16, true);
    for (SpId carrier : {SpId::Hp, SpId::Hepp, SpId::Hm, SpId::Grm, SpId::Gr2m})
      all_models(carrier, excess, 4, true);
  }
  for (SpId carrier : {SpId::e, SpId::Hm})
    all_models(carrier, 1.e-12, 2, false);
  if (failures) std::fprintf(stderr, "%d checks failed\n", failures);
  std::printf("conservation_zero: %s\n", failures ? "FAILED" : "passed");
  return failures != 0;
}
