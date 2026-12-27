// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// arche_api.h — stable, non-template public facade for libarche
//
// This header is the *only* include an external application needs in order to
// drive the chemistry network.  It is deliberately lightweight:
//
//   * NO Eigen          — the linear solver (solve/integrator.h) is hidden inside
//   libarche.
//   * NO HDF5           — the table loader (kinetics/topology.h) is hidden too.
//   * NO templates in the public signatures — every entry point is a concrete,
//                         per-model function, so callers do not instantiate the
//                         kernel and the network sizes (N_sp / N_react) never
//                         leak into the API/ABI.
//
// The implementation (explicit instantiation of chem_full_step<Model> and the
// opaque-handle bridges) lives in src/lib/arche_api.cc.  This header is
// declarations only.
//
// ── Design notes ──────────────────────────────────────────────────────────
//   POD structs (ChemParams / ChemShielding / ChemFullRates) are
//   already Eigen-free plain data and are exposed directly via "core/state.h",
//   which pulls in nothing heavier than <array>/<cmath>/<limits> and the public
//   species metadata (core/species_index.h: per-model Sp index enums and
//   abundance_ref::).  Including this header is therefore sufficient on its own
//   to index y[] by species name; a separate species include is optional.
//
//   The sized kernel types are the problem children:
//       ChemCell<Model>                 — holds var[2*N_react] + EscapeState
//       ReactionTable<N_sp, N_react>    — loaded from HDF5
//   Exposing them as concrete aliases (ZeroMetalCell, ZeroMetalTable, ...)
//   would drag Eigen (solve/chemistry.h) and HDF5 (kinetics/topology.h) back
//   into every
//   consumer TU and would bake the compile-time network sizes into the API.
//   They are therefore hidden behind *opaque handles* (PrimCell / MetalCell /
//   PrimTable / MetalTable).  Handles are heap-allocated by the create/load
//   functions and released by the matching destroy functions (or the RAII
//   typedefs below).  The opaque names intentionally differ from the internal
//   ZeroMetalCell / MetalGrainCell aliases so that arche_api.cc can include
//   both this header and chemistry.h without a redefinition clash.
//
//   The mutable per-cell state the caller must fill each step (y[], nH, T_K,
//   mu, gamma) is itself a plain POD (ChemState<N_sp>) with no heavy deps, so
//   it is *not* hidden: an accessor returns a reference to the concrete
//   per-model alias (ChemStateZM / ChemStateMG) embedded in the opaque cell,
//   letting callers read/write the species vector directly.
//
//   Errors are still reported as C++ exceptions (std::invalid_argument /
//   std::runtime_error), exactly as the kernel does today.  The C ABI in
//   arche_capi.h (extern "C") translates them to status codes for a
//   C/Fortran boundary.
//
// ── Minimal usage (primordial / zero-metal network) ─────────────────────────
//   #include "api/arche_api.h"
//   using namespace arche;
//
//   PrimTablePtr tbl = load_prim_table_owned("/path/to/primordial.h5");
//   PrimCellPtr  cell = prim_cell_create_owned();
//
//   ChemStateZM& s = prim_cell_state(*cell);
//   s.nH = 1.0e2; s.T_K = 100.0; s.mu = 1.22; s.gamma = 5.0/3.0;
//   // ... initialise s.y[0..22] ...
//
//   ChemParams    params;  params.zeta = 1.0e-17; params.T_rad = 2.725;
//   ChemShielding shield;  shield.zeta = params.zeta;
//
//   ChemFullRates r = chem_full_step_prim(*cell, dt, params, shield, *tbl);
//   // r.Lambda_net, r.Gamma_CR, ...
// ---------------------------------------------------------------------------

#include <memory>
#include <string>
#include <type_traits>

#include "core/state.h"  // ChemParams, ChemShielding, ChemFullRates,
// ChemState<N_sp>, ChemStateZM / ChemStateMG, phys::...
// (no Eigen, no HDF5)

namespace arche {

// Compact-minimal per-cell state (15 species).  Declared as a fixed-size alias
// so this header stays free of the model headers; arche_api.cc static_asserts
// it equals zero_metal_minimal::N_sp.
using ChemStatePrimMinimal = ChemState<15>;

// Compact metal-minimal per-cell state (44 species).  Same convention as
// ChemStatePrimMinimal; arche_api.cc static_asserts it equals
// metal_grain_minimal::N_sp.
using ChemStateMetalMinimal = ChemState<44>;

// ---------------------------------------------------------------------------
// Opaque handles.
//
// Forward declarations only; the complete definitions
//   PrimCell         ≙ ChemCell<Nakauchi2019>
//   PrimMinimalCell  ≙ ChemCell<Nakauchi2019_Minimal>   (compact 15/33)
//   MetalCell        ≙ ChemCell<Nakauchi2021>
//   PrimTable        ≙ ReactionTable<zero_metal::N_sp,  zero_metal::N_react>
//   PrimMinimalTable ≙ ReactionTable<zero_metal_minimal::N_sp, 33>
//   MetalTable       ≙ ReactionTable<metal_grain::N_sp, metal_grain::N_react>
// are visible only inside libarche (arche_api.cc).  Consumers may
// only hold pointers/references to these types.
// ---------------------------------------------------------------------------
struct PrimCell;           // primordial         (Nakauchi2019, 23 species)
struct PrimMinimalCell;    // primordial minimal (Nakauchi2019_Minimal, compact
                           // 15 species / 33 reactions)
struct MetalCell;          // metal+grain        (Nakauchi2021, 95 species)
struct MetalMinimalCell;   // metal minimal      (Nakauchi2021_Minimal, compact
                           // 44 species / 103+10 reactions)
struct PrimTable;          // reaction table for the primordial network
struct PrimMinimalTable;   // reaction table for the compact minimal network
struct MetalTable;         // reaction table for the metal+grain network
struct MetalMinimalTable;  // reaction table for the compact metal minimal
                           // network

// ---------------------------------------------------------------------------
// Cell lifecycle.
//
// One cell owns the per-cell state plus the inter-step reaction-rate cache.
// Cells are NOT thread-safe: each thread must own its own cell.  Tables are
// read-only and may be shared across threads/cells.
// ---------------------------------------------------------------------------
PrimCell* prim_cell_create();
void prim_cell_destroy(PrimCell* cell) noexcept;

PrimMinimalCell* prim_minimal_cell_create();
void prim_minimal_cell_destroy(PrimMinimalCell* cell) noexcept;

MetalCell* metal_cell_create();
void metal_cell_destroy(MetalCell* cell) noexcept;

MetalMinimalCell* metal_minimal_cell_create();
void metal_minimal_cell_destroy(MetalMinimalCell* cell) noexcept;

// ---------------------------------------------------------------------------
// Direct access to the mutable per-cell state embedded in the opaque cell.
//
// Returns a reference to the concrete POD state (ChemStateZM / ChemStateMG) so
// callers can set y[], nH, T_K, mu, gamma without any accessor boilerplate.
// ---------------------------------------------------------------------------
ChemStateZM& prim_cell_state(PrimCell& cell) noexcept;
const ChemStateZM& prim_cell_state(const PrimCell& cell) noexcept;

// PrimMinimalCell carries the compact 15-species state.
ChemStatePrimMinimal& prim_minimal_cell_state(PrimMinimalCell& cell) noexcept;
const ChemStatePrimMinimal& prim_minimal_cell_state(
    const PrimMinimalCell& cell) noexcept;

ChemStateMG& metal_cell_state(MetalCell& cell) noexcept;
const ChemStateMG& metal_cell_state(const MetalCell& cell) noexcept;

// MetalMinimalCell carries the compact 44-species state.
ChemStateMetalMinimal& metal_minimal_cell_state(
    MetalMinimalCell& cell) noexcept;
const ChemStateMetalMinimal& metal_minimal_cell_state(
    const MetalMinimalCell& cell) noexcept;

// ---------------------------------------------------------------------------
// Table loaders.
//
// Build a model's reaction table: the topology comes from the C++ network
// source inside libarche, the partition-function tables from the model's HDF5
// data file (data/primordial.h5 / data/metal_grain.h5).  All HDF5 handling is
// confined to libarche; this header has no <hdf5.h> dependency.  Throws
// std::runtime_error on a missing file or a network-size mismatch.
// ---------------------------------------------------------------------------
PrimTable* load_prim_table(const std::string& h5_path);
void prim_table_destroy(PrimTable* tbl) noexcept;

MetalTable* load_metal_table(const std::string& h5_path);
void metal_table_destroy(MetalTable* tbl) noexcept;

// The compact minimal network has its own 15-species / 33-reaction table:
// a compact topology with partition functions remapped from the full
// primordial HDF5 file (data/primordial.h5).
PrimMinimalTable* load_minimal_table(const std::string& h5_path);
void prim_minimal_table_destroy(PrimMinimalTable* tbl) noexcept;

MetalMinimalTable* load_metal_minimal_table(const std::string& h5_path);
void metal_minimal_table_destroy(MetalMinimalTable* tbl) noexcept;

// ---------------------------------------------------------------------------
// Invariant-row count of a loaded table (see solve/conservation.h).
//
// Returns the number of element/charge rows the loaded table is CONFIGURED with:
// 5 (Nakauchi2019, Nakauchi2019_Minimal), 9 (Nakauchi2021_Minimal) and 11
// (Nakauchi2021).  0 means the rows were not built; every internal step is then
// rejected (SolveFailure::invariants_unavailable) and chem_full_step_* fails.
//
// ⚠ This is not the number of rows enforced on a given step.  The projection
// weights each species by its own abundance, so a row whose carrier species are
// all zero drops out of that step's solve — correctly, since it owes nothing —
// while the step still reports conservation_projected = true.
//
// Read through the table the caller actually holds, not from the make_*
// factory.  A factory copy that inlines the topology steps can drop the
// invariant rows, which would let the factory report the expected count while
// every app going through the facade ran with none.
// ---------------------------------------------------------------------------
int prim_table_n_invariants(const PrimTable& tbl) noexcept;
int prim_minimal_table_n_invariants(const PrimMinimalTable& tbl) noexcept;
int metal_table_n_invariants(const MetalTable& tbl) noexcept;
int metal_minimal_table_n_invariants(const MetalMinimalTable& tbl) noexcept;

// ---------------------------------------------------------------------------
// Stepping entry points (non-template; one per model).
//
//   chem_full_step_* — advance one dt AND return the interval-mean cooling/heating
//                      breakdown (line, continuum, chemistry, CR, X-ray, net) with
//                      the end state's opacities, continuum depth and grain
//                      temperature.
//
// On a solver failure chem_full_step_* leaves the cell state rolled back and
// sets ChemFullRates::solver_failed = true.  T_rad (and, for metal, T_gr_K)
// must be finite and positive in `params` or std::invalid_argument is thrown.
// ---------------------------------------------------------------------------
ChemFullRates chem_full_step_prim(PrimCell& cell, double dt,
                                  const ChemParams& params,
                                  const ChemShielding& shield,
                                  const PrimTable& tbl);
ChemFullRates chem_full_step_prim_minimal(PrimMinimalCell& cell, double dt,
                                          const ChemParams& params,
                                          const ChemShielding& shield,
                                          const PrimMinimalTable& tbl);
ChemFullRates chem_full_step_metal_minimal(MetalMinimalCell& cell, double dt,
                                           const ChemParams& params,
                                           const ChemShielding& shield,
                                           const MetalMinimalTable& tbl);
ChemFullRates chem_full_step_metal(MetalCell& cell, double dt,
                                   const ChemParams& params,
                                   const ChemShielding& shield,
                                   const MetalTable& tbl);

// ---------------------------------------------------------------------------
// RAII convenience.
//
// Header-only smart-pointer wrappers around the create/load + destroy pairs.
// The custom deleters only forward a pointer to an incomplete type, so they
// compile without the handle definitions being visible here.
// ---------------------------------------------------------------------------
struct PrimCellDeleter {
  void operator()(PrimCell* p) const noexcept { prim_cell_destroy(p); }
};
struct PrimMinimalCellDeleter {
  void operator()(PrimMinimalCell* p) const noexcept {
    prim_minimal_cell_destroy(p);
  }
};
struct MetalCellDeleter {
  void operator()(MetalCell* p) const noexcept { metal_cell_destroy(p); }
};
struct MetalMinimalCellDeleter {
  void operator()(MetalMinimalCell* p) const noexcept {
    metal_minimal_cell_destroy(p);
  }
};
struct PrimTableDeleter {
  void operator()(PrimTable* p) const noexcept { prim_table_destroy(p); }
};
struct PrimMinimalTableDeleter {
  void operator()(PrimMinimalTable* p) const noexcept {
    prim_minimal_table_destroy(p);
  }
};
struct MetalTableDeleter {
  void operator()(MetalTable* p) const noexcept { metal_table_destroy(p); }
};
struct MetalMinimalTableDeleter {
  void operator()(MetalMinimalTable* p) const noexcept {
    metal_minimal_table_destroy(p);
  }
};

using PrimCellPtr = std::unique_ptr<PrimCell, PrimCellDeleter>;
using PrimMinimalCellPtr =
    std::unique_ptr<PrimMinimalCell, PrimMinimalCellDeleter>;
using MetalCellPtr = std::unique_ptr<MetalCell, MetalCellDeleter>;
using MetalMinimalCellPtr =
    std::unique_ptr<MetalMinimalCell, MetalMinimalCellDeleter>;
using PrimTablePtr = std::unique_ptr<PrimTable, PrimTableDeleter>;
using PrimMinimalTablePtr =
    std::unique_ptr<PrimMinimalTable, PrimMinimalTableDeleter>;
using MetalTablePtr = std::unique_ptr<MetalTable, MetalTableDeleter>;
using MetalMinimalTablePtr =
    std::unique_ptr<MetalMinimalTable, MetalMinimalTableDeleter>;

inline PrimCellPtr prim_cell_create_owned() {
  return PrimCellPtr{prim_cell_create()};
}
inline PrimMinimalCellPtr prim_minimal_cell_create_owned() {
  return PrimMinimalCellPtr{prim_minimal_cell_create()};
}
inline MetalCellPtr metal_cell_create_owned() {
  return MetalCellPtr{metal_cell_create()};
}
inline MetalMinimalCellPtr metal_minimal_cell_create_owned() {
  return MetalMinimalCellPtr{metal_minimal_cell_create()};
}
inline PrimTablePtr load_prim_table_owned(const std::string& h5_path) {
  return PrimTablePtr{load_prim_table(h5_path)};
}
inline PrimMinimalTablePtr load_minimal_table_owned(
    const std::string& h5_path) {
  return PrimMinimalTablePtr{load_minimal_table(h5_path)};
}
inline MetalTablePtr load_metal_table_owned(const std::string& h5_path) {
  return MetalTablePtr{load_metal_table(h5_path)};
}
inline MetalMinimalTablePtr load_metal_minimal_table_owned(
    const std::string& h5_path) {
  return MetalMinimalTablePtr{load_metal_minimal_table(h5_path)};
}

// ===========================================================================
// Runtime model dispatch
//
// The per-model entry points above (chem_full_step_prim / _metal, PrimCell /
// MetalCell, ...) fix the model at compile time. This layer adds a thin
// dispatch path for consumers that choose the model at *runtime* (e.g. from a
// config file):
// one Model enum, one tagged opaque Cell / Table handle, and one chem_full_step
// that delegates to the matching per-model entry. It is purely additive —
// numerically identical to calling chem_full_step_<model> directly — and the
// in-tree model-fixed apps need not use it.
//
// Because the species-vector length differs by model (Prim = 23, Metal = 89),
// the unified state is exposed as a pointer + length (cell_y / cell_n_sp)
// rather than a typed ChemState; scalars are reference accessors.
// ===========================================================================
enum class Model { Prim, Metal };

// Tagged opaque handles (definitions live in arche_api.cc).
struct Cell;
struct Table;

// ── lifecycle (model chosen at runtime) ────────────────────────────────────
Cell* cell_create(Model m);
void cell_destroy(Cell* cell) noexcept;
Table* load_table(Model m, const std::string& h5_path);
void table_destroy(Table* tbl) noexcept;

// ── introspection ──────────────────────────────────────────────────────────
Model cell_model(const Cell& cell) noexcept;
Model table_model(const Table& tbl) noexcept;
int cell_n_sp(const Cell& cell) noexcept;  // 23 (Prim) or 89 (Metal)

// ── per-cell state (length-erased: y is a pointer of length cell_n_sp) ─────
double* cell_y(Cell& cell) noexcept;
const double* cell_y(const Cell& cell) noexcept;
double& cell_nH(Cell& cell) noexcept;
double& cell_T_K(Cell& cell) noexcept;
double& cell_mu(Cell& cell) noexcept;
double& cell_gamma(Cell& cell) noexcept;

// ── stepping (dispatches on the cell's model; cell and table models must
//    match or std::invalid_argument is thrown) ─────────────────────────────
ChemFullRates chem_full_step(Cell& cell, double dt, const ChemParams& params,
                             const ChemShielding& shield, const Table& tbl);

// ── RAII convenience ───────────────────────────────────────────────────────
struct CellDeleter {
  void operator()(Cell* p) const noexcept { cell_destroy(p); }
};
struct TableDeleter {
  void operator()(Table* p) const noexcept { table_destroy(p); }
};
using CellPtr = std::unique_ptr<Cell, CellDeleter>;
using TablePtr = std::unique_ptr<Table, TableDeleter>;

inline CellPtr cell_create_owned(Model m) { return CellPtr{cell_create(m)}; }
inline TablePtr load_table_owned(Model m, const std::string& h5_path) {
  return TablePtr{load_table(m, h5_path)};
}

// ===========================================================================
// Registry-backed, name-selected models (type-erased; species metadata)
//
// A model is chosen by *name* at runtime (e.g. "Nakauchi2019_Minimal"); the
// handle owns its reaction table and exposes the species count and the
// host-facing species names, so a caller can map its own columns without
// knowing the compile-time N_sp.  Per-cell stepping reuses the same kernel path
// as the per-model entry points (numerically identical).  Adding a model is a
// single registry row (see arche_api.cc).  This layer is purely additive: the
// per-model symbols and the Model-enum dispatch above are unchanged.
//
//   ModelRuntime* m = model_create("Nakauchi2019_Minimal",
//   "data/primordial.h5"); int n = model_n_species(*m);                  // 15
//   const char* const* names = model_species(*m); // {"H","H2",...}
//   ModelCell* c = model_cell_create(*m);
//   double* y = model_cell_y(*c);                 // length n
//   model_cell_nH(*c) = 1.0e4; /* T_K, mu, gamma ... */
//   ChemFullRates r = model_step(*m, *c, dt, params, shield);
//   model_cell_destroy(c); model_destroy(m);
// ===========================================================================
struct ModelRuntime;  // opaque: a named model plus its loaded reaction table
struct ModelCell;     // opaque: one cell's state for a ModelRuntime

// Create a model by registered name; loads its reaction table from h5_path.
// Throws std::invalid_argument (unknown name) or std::runtime_error (load).
ModelRuntime* model_create(const std::string& name, const std::string& h5_path);
void model_destroy(ModelRuntime* m) noexcept;

// Species metadata (lets a host map columns without knowing N_sp).
int model_n_species(const ModelRuntime& m) noexcept;
const char* const* model_species(
    const ModelRuntime& m) noexcept;  // length N_sp
const char* model_name(const ModelRuntime& m) noexcept;

// Registry introspection: the set of registered model names.
int model_count() noexcept;
const char* model_registry_name(int i) noexcept;  // nullptr if out of range

// Per-cell lifecycle + state (y has length model_n_species).
ModelCell* model_cell_create(const ModelRuntime& m);
void model_cell_destroy(ModelCell* c) noexcept;
double* model_cell_y(ModelCell& c) noexcept;
const double* model_cell_y(const ModelCell& c) noexcept;
double& model_cell_nH(ModelCell& c) noexcept;
double& model_cell_T_K(ModelCell& c) noexcept;
double& model_cell_mu(ModelCell& c) noexcept;
double& model_cell_gamma(ModelCell& c) noexcept;

// Reset only the integration history of a cell, without reallocating or
// changing y, nH, T_K, mu, or gamma.  This clears the reaction-rate cache and
// conservation carry; models with escape-probability cooling also re-seed the
// persisted EscapeState warm-start arrays.  Call this before assigning a
// pooled scratch cell to a different physical cell, not between consecutive
// steps of the same physical cell.
void model_cell_reset(ModelCell& c) noexcept;

// Whether c was created from a runtime of the same model as m (model_step
// throws for a cell of another model).  A loop over model_n_species(m) values
// of model_cell_y(c) is valid only for such a cell; the calls of this file that
// take m and c check it before they read or write y.
bool model_cell_matches(const ModelRuntime& m, const ModelCell& c) noexcept;

// Read-only thermodynamic maps over the cell's current composition.  mu is in
// proton-mass units and gamma is dimensionless.  These use the same EOS
// functions and summation order as the chemistry kernel for the same (y,T).
// gamma_from_y returns quiet NaN unless T_K is positive and finite.
// m is the mass per H nucleus (MassPerH, core/state.h): pass the
// ChemParams::mass_per_h of the steps, so that e, mu and rho = n_H m_H are those
// of the kernel.  Constant (the default argument) is the map of earlier versions.
// model_mass_per_h returns m_H / m_p: 1 + 4 * 8.33e-2 for Constant, and
// sum_i A_i y_i of the cell's y for Composition (A_i: nucleons of species i).
// For Composition, a sum that is not finite and positive (every y zero, a NaN
// or a negative y; model_step rejects such a cell) gives a quiet NaN from all
// five maps.  y is per H nucleus: a y whose H nuclei do not sum to 1 scales
// m_H by that sum.
double model_mass_per_h(const ModelCell& c,
                        MassPerH m = MassPerH::Constant) noexcept;
double model_mu_from_y(const ModelCell& c,
                       MassPerH m = MassPerH::Constant) noexcept;
double model_gamma_from_y(const ModelCell& c, double T_K,
                          MassPerH m = MassPerH::Constant) noexcept;

// Specific internal energy e(T) [erg g^-1] of the current composition at T_K [K],
// the energy the kernel's energy equation uses: the integral from T = 0 of the
// heat capacity at constant volume whose c_P / c_V is model_gamma_from_y,
//   e(T) = k_B [1.5 T S_atoms(y) + e_H2(T) y_H2] / m_H,
// with e_H2(T) the internal energy of one H2 molecule (energy / k_B: 1.5 T plus
// the rotational energy of the 1:3 para/ortho mixture, each measured from its
// lowest level, plus the vibrational energy).  It is not
// k_B T / ((gamma - 1) mu m_p) where H2 is rotationally or vibrationally excited.
// The chemical binding energy is not included.  Returns quiet NaN unless T_K is
// positive and finite.
double model_e_from_T(const ModelCell& c, double T_K,
                      MassPerH m = MassPerH::Constant) noexcept;

// Invert specific internal energy e_cgs [erg g^-1] to temperature [K] for the
// current composition: the root of model_e_from_T(c, T, m) = e_cgs.  The search
// covers [1, 1e12] K and finite energies outside that bracket are clamped to
// the corresponding endpoint. A NaN energy produces a NaN result.  e_H2 evaluates
// the rotational partition functions at every temperature up to 1e6 K, without
// switching to the classical limit (the steps at 1000 K, where the number of
// summed rotational states changes, and at 1e6 K, where the rigid-rotor expansion
// takes over, are 1.0e-15 and 1.4e-15 relative), so e(T) is monotone over the
// bracket and the root is unique.  It is found by secant iteration in log T
// (log-space bisection where that does not converge).  Measured T -> e -> T round
// trips (H2 fraction 0 to 0.5, 2e6 temperatures) stay within 8.8e-15 relative
// over the whole bracket.
double model_T_from_e(const ModelCell& c, double e_cgs,
                      MassPerH m = MassPerH::Constant) noexcept;

// Ohmic, ambipolar and Hall magnetic diffusivities [cm^2 s^-1] of the cell's
// composition and nH at gas temperature T_K [K] and field strength B_G [G].
// Charged particles are every charged species of the model (the grain charge
// states over an MRN size distribution) colliding with H, H2 and He; the
// formulas, rate coefficients and grain sizes are listed in
// magnetic/resistivity.h.  All three values are quiet NaN unless nH and T_K are
// positive and finite and B_G is non-negative and finite.  Without charged
// particles eta_O and eta_A are +inf (eta_A = 0 when B_G = 0) and eta_H = 0.
// eta_H is signed (sign of sigma_H, see magnetic/resistivity.h) and 0 for
// B_G = 0.  eta_H is the last member: a caller built against a header without
// it must be rebuilt.
struct MagneticDiffusivities {
  double eta_O;  // Ohmic
  double eta_A;  // ambipolar
  double eta_H;  // Hall, signed
};
MagneticDiffusivities model_resistivity(const ModelCell& c, double T_K,
                                        double B_G) noexcept;

// Advance one cell by dt (same kernel path as chem_full_step_<model>).
// The cell must have been created from the same ModelRuntime (or one of the
// same model); otherwise std::invalid_argument is thrown.
ChemFullRates model_step(const ModelRuntime& m, ModelCell& c, double dt,
                         const ChemParams& params, const ChemShielding& shield);

// ── Abundances stored in single precision (optional) ─────────────────────────
// For a host that keeps y[] in float between steps.  The kernel computes in
// double either way; these calls only convert at the boundary.  Rounding y to
// float at every store loses each abundance's change below half its float
// spacing, so the element totals drift from step to step unless they are
// restored.  The host therefore keeps, next to y and also in float, the totals
// of each cell (kNumElementTotals values per H nucleus, in the order H, He, D,
// Li, C, O, K, Na, Mg, number of grains; an element the model does not carry
// has the total 0): model_cell_set_y_float moves y onto them, and
// model_cell_get_y_float returns them with y, rounded from the double state
// after the step.  The step conserves the elements and set_y_float restores
// them to far below half a float spacing, so the same floats come back every
// step: the totals are rounded once, when the host first stores them, and do
// not drift.  The number of grains falls where grains evaporate.  The totals
// are kept per cell, so the cells may differ in composition.  A double host
// uses model_cell_y() as before; these calls change nothing on that path.
//   float totals[kNumElementTotals];
//   model_cell_get_y_float(*m, *c, y_float, totals);  // once, double y
//   ... every step of that cell:
//   model_cell_reset(*c);  // a pooled scratch cell (section 7.4)
//   model_cell_set_y_float(*m, *c, y_float, totals);
//   model_cell_nH(*c) = nH; /* T_K, mu, gamma ... */
//   ChemFullRates r = model_step(*m, *c, dt, params, shield);
//   model_cell_get_y_float(*m, *c, y_float, totals);
// The calls check that c was created from a runtime of the same model as m
// (model_cell_matches) before they read or write its y.
inline constexpr int kNumElementTotals = 10;

// The totals per H nucleus of the cell's current double y (kNumElementTotals
// values; a query, the host stores the float totals of model_cell_get_y_float).
// Throws std::invalid_argument if totals is null or c was not created from m.
void model_cell_element_totals(const ModelRuntime& m, const ModelCell& c,
                               double* totals);
// Set the cell's y from y (model_n_species floats), moved onto the element totals
// `totals` and onto zero net charge by the weighted least-squares shift of the
// conservation projection (each species in proportion to itself).  Throws
// std::invalid_argument, leaving the cell unchanged, if a pointer is null, c
// was not created from m, a y or total is negative or not finite, a positive
// total is one of which y holds none, or a species would have to move by more
// than 1e-2 of itself to reach the totals and zero net charge, other than by a
// move of at most conservation::kMaxAbsShift, 1e-16 per H nucleus (y and totals
// that do not describe the same gas).  A net charge of at most the default atol,
// 1e-14 per H nucleus, is removed first where that is not enough, as
// chem_full_step does with a double input.
void model_cell_set_y_float(const ModelRuntime& m, ModelCell& c, const float* y,
                            const float* totals);
// Write the cell's y to y (model_n_species floats), rounded to nearest, and its
// totals to totals (kNumElementTotals floats: those of
// model_cell_element_totals, rounded to nearest).
// The grain species (Gr, Gr+, Gr2+, Gr-, Gr2-) are first scaled by
// float(Gr_v) / Gr_v, so that the next step's evaporation, which divides by the
// stored grain volume Gr_v, is that of the double state; the number of grains in
// totals is the scaled one.  Throws std::invalid_argument if a pointer is null
// or c was not created from m.
void model_cell_get_y_float(const ModelRuntime& m, const ModelCell& c, float* y,
                            float* totals);

// ── Fluid cells in the host's floating-point type (optional) ─────────────────
// For a host whose fields are in its own type Real (float or double, chosen
// when it is built): HostCell<Real> carries the values of one fluid cell, and
// model_step(m, c, cell, dt, params, shield) steps the registry cell c from
// them and writes y, mu and gamma back in Real; the rates come back in Real
// (ChemFullRatesOf<Real>).  The overload follows the type, so the same host
// code builds in float and in double.
//   HostCell<Real> hc{g.y, g.totals, g.nH, g.T_K, g.mu, g.gamma};
//   ChemFullRatesOf<Real> r = model_step(*m, *c, hc, dt, params, shield);
//   if (!r.solver_failed) { g.mu = hc.mu; g.gamma = hc.gamma; }
// The registry cell c is used as model_step uses it: one cell kept for each
// fluid cell, or one cell per thread reset (model_cell_reset) before it takes
// another fluid cell; this step does not reset it.
//   Real = double: y, nH, T_K, mu and gamma are copied into c, c is stepped by
//     model_step, and y, mu and gamma are copied back: the results of
//     model_step, bit for bit.  totals is not used (it may be null).
//   Real = float: y is set through model_cell_set_y_float onto the element
//     totals `totals` that the host keeps with y (kNumElementTotals floats,
//     from model_element_totals of its initial y), and read back, totals with
//     it, through model_cell_get_y_float; mu, gamma and the rates are rounded
//     to nearest.
// dt stays double: a host whose time step is float passes it as it is (the
// conversion is exact).  y, totals, mu and gamma are written only by a step
// that did not fail (r.solver_failed false).  Throws std::invalid_argument,
// leaving the host's values and c unchanged, if cell.y is null, c was not
// created from m, for float if cell.totals is null or model_cell_set_y_float
// rejects y and totals; the step's own errors are those of model_step.
template <class Real>
struct HostCell {
  Real* y = nullptr;       // model_n_species abundances per H nucleus, y order
  Real* totals = nullptr;  // kNumElementTotals element totals (float)
  Real nH = 0;             // [cm^-3]
  Real T_K = 0;            // [K]
  Real mu = 0;             // [m_p], written by the step
  Real gamma = 0;          // written by the step
};

// ChemFullRates with its rates in float, the rates of a float host cell's step:
// the same members, each rate rounded to nearest; status and the flags as they
// are.  Units as in ChemFullRates (core/state.h).
struct ChemFullRatesF {
  SolveStatus status;
  float Lambda_net = 0.0f;
  float Lambda_line = 0.0f;
  float Lambda_cnt = 0.0f;
  float Lambda_chem = 0.0f;
  float Gamma_CR = 0.0f;
  float Gamma_X = 0.0f;
  float Lambda_H2 = 0.0f;
  float Lambda_HD = 0.0f;
  float Lambda_Lya = 0.0f;
  float Lambda_CO = 0.0f;
  float Lambda_OH = 0.0f;
  float Lambda_H2O = 0.0f;
  float Lambda_CII = 0.0f;
  float Lambda_CI = 0.0f;
  float Lambda_OI = 0.0f;
  float Lambda_gr = 0.0f;
  float Lambda_gas = 0.0f;
  float k_gas = 0.0f;
  float k_gr = 0.0f;
  float tau_cnt = 0.0f;
  float esc_cnt = 1.0f;
  float T_gr_K = 0.0f;
  bool solver_failed = false;
  bool conservation_projected = false;
};

// The rates of a host cell's step in the host's type: ChemFullRatesF for float,
// ChemFullRates for double.
template <class Real>
using ChemFullRatesOf = std::conditional_t<std::is_same_v<Real, float>,
                                           ChemFullRatesF, ChemFullRates>;

// The totals per H nucleus of the host's abundances y (model_n_species values),
// written to totals (kNumElementTotals values) in the same type: the totals a
// float host keeps with y, computed once from its initial y (summed in double,
// then rounded).  Throws std::invalid_argument if a pointer is null or a value
// of y is negative or not finite.
void model_element_totals(const ModelRuntime& m, const float* y, float* totals);
void model_element_totals(const ModelRuntime& m, const double* y,
                          double* totals);

// Step the host cell `cell` over dt [s] with the registry cell c (see above).
ChemFullRatesF model_step(const ModelRuntime& m, ModelCell& c,
                          HostCell<float>& cell, double dt,
                          const ChemParams& params,
                          const ChemShielding& shield);
ChemFullRates model_step(const ModelRuntime& m, ModelCell& c,
                         HostCell<double>& cell, double dt,
                         const ChemParams& params, const ChemShielding& shield);

struct ModelRuntimeDeleter {
  void operator()(ModelRuntime* p) const noexcept { model_destroy(p); }
};
struct ModelCellDeleter {
  void operator()(ModelCell* p) const noexcept { model_cell_destroy(p); }
};
using ModelRuntimePtr = std::unique_ptr<ModelRuntime, ModelRuntimeDeleter>;
using ModelCellPtr = std::unique_ptr<ModelCell, ModelCellDeleter>;

inline ModelRuntimePtr model_create_owned(const std::string& name,
                                          const std::string& h5_path) {
  return ModelRuntimePtr{model_create(name, h5_path)};
}
inline ModelCellPtr model_cell_create_owned(const ModelRuntime& m) {
  return ModelCellPtr{model_cell_create(m)};
}

}  // namespace arche
