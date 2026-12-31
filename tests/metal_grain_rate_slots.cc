// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// metal_grain_rate_slots.cc — CTest gate for the mapping from a grain-surface
// reaction row to the rate slot it reads.
//
// The grain-surface rates are stored by reaction ID: k_rxn[990 + ID - 1] holds
// kgr[ID - 1] (models/metal_grain/reaction_metal_grain_surface.h).  The row table
// kGrain skips IDs 128-130 (closed-form H2/HD formation and an unused slot), so the
// row position differs from ID - 1 from ID 131 on.  For every row of the full
// network this test
//   [a] puts a unit rate in the slot of the row's ID only and requires the
//       right-hand side to move the row's own reactants and products (and the
//       output rate var[] to be non-zero in that slot only);
//   [b] does the same for the compact (Minimal) network in its local numbering;
// Row ID 145 (HCO_p -> HCO) must thus read kgr[144] (HCO desorption), not kgr[141]
// (H2O desorption).
//
// Runs from the project root.
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <memory>
#include <string>

#include "solve/chemistry.h"

namespace {

using arche::Nakauchi2021;
using arche::Nakauchi2021_Minimal;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  if (ok) return;
  std::printf("    [FAIL] %s\n", what.c_str());
  ++g_failures;
}

template <class Model>
struct Probe {
  std::array<double, Model::N_sp> r_f{};
  std::array<double, 2 * Model::N_react> var{};
};

// Right-hand side with unit rate coefficient in slot `slot` only and unit
// abundance of the given species only.  A single-reactant row holds the vacant
// sentinel Model::N_sp in its first reactant slot (topo::make_grain right-aligns),
// which is not an index of the abundance array and is skipped.
template <class Model>
Probe<Model> probe(const arche::ReactionTable<Model::N_sp, Model::N_react>& tbl,
                   int slot, const std::array<int, 2>& species) {
  std::array<double, 2 * Model::N_react> k{};
  k[slot] = 1.0;
  std::array<double, Model::N_sp> y{};
  for (int s : species)
    if (s < Model::N_sp) y.at(s) = 1.0;
  Probe<Model> out;
  arche::compute_rhs<Model>(k, 1.0, y, tbl, out.r_f, out.var);
  return out;
}

template <class Model>
void check_rows(const arche::ReactionTable<Model::N_sp, Model::N_react>& tbl,
                int slot_base, const char* name) {
  int bad = 0;
  for (int ire = 0; ire < tbl.n_grain; ++ire) {
    const auto& g = tbl.grain_reactions[ire];
    // Full network: the slot of the row is set by its ID.  Compact network:
    // rows are renumbered 1..N, so the ID is the position + 1.
    const int id = g.num;
    const int slot = slot_base + id - 1;
    const Probe<Model> p = probe<Model>(tbl, slot, g.reactants);
    bool ok = p.var[slot] != 0.0;
    for (int i = 0; i < 2 * Model::N_react; ++i)
      if (i != slot && p.var[i] != 0.0) ok = false;
    // The rate moves species, and the moved species are the row's own: every
    // species with a non-zero right-hand side is a reactant or a product.
    int moved = 0;
    for (int sp = 0; sp < Model::N_sp; ++sp) {
      if (p.r_f[sp] == 0.0) continue;
      ++moved;
      const bool own = sp == g.reactants[0] || sp == g.reactants[1] || sp == g.products[0] ||
                       sp == g.products[1];
      ok = ok && own;
    }
    ok = ok && moved > 0;
    if (!ok) {
      ++bad;
      int nz = 0;
      for (int i = 0; i < 2 * Model::N_react; ++i) nz += i != slot && p.var[i] != 0.0;
      std::printf("    [FAIL] %s row %d (ID %d): unit rate in slot %d: var %g, others nonzero %d, species moved %d\n",
                  name, ire, id, slot + 1, p.var[slot], nz, moved);
    }
  }
  g_failures += bad > 0;
  std::printf("    %s: %d rows, %d not reading the slot of their ID\n", name,
              static_cast<int>(tbl.n_grain), bad);
}

}  // namespace

int main() {
  try {
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table("data/metal_grain.h5"));
    std::printf("[a] full network\n");
    check_rows<Nakauchi2021>(*mt, arche::metal_grain::slot::grain_surface_begin, "full");

    std::printf("[b] compact network\n");
    const auto mm = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
        arche::make_metal_minimal_table(*mt));
    check_rows<Nakauchi2021_Minimal>(*mm, arche::metal_grain_minimal::N_gas, "compact");
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
