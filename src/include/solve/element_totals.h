// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// element_totals.h — the element totals of an abundance vector, and their
// restoration after the vector was stored in single precision.
//
// The totals per H nucleus are those of the conservation projection's rows
// (solve/conservation.h): the nine tracked elements in composition::kElementNames
// order (H, He, D, Li, C, O, K, Na, Mg), then the number of grains
// (composition::grain_count).  An element that no species of a model carries has
// the total 0.
//
// A host that keeps y in float between steps rounds every abundance to a 24-bit
// significand at every store.  A change smaller than half the float spacing of an
// abundance is lost at that store, while the change of a smaller abundance of the
// same element is kept, so the element totals drift from call to call, in one
// direction where the lost changes have one sign.  restore() moves y back onto
// totals that the host keeps, and the net charge back to zero, with the
// weighted least-squares shift of the projection (W = diag(y): each species
// moves in proportion to itself).  The totals are then off by at most the
// rounding of one store, however many calls the host makes.  The host may keep
// the totals in float: an element total is conserved by the step and restored
// far below half a float spacing, so it rounds back to the same float.  The
// reactions conserve the elements and the number of grains, but the grains are
// removed as they evaporate (solve/grain_evaporation.h), so the totals a host
// restores are those of the double state after the previous step, not of the
// initial state: store_float() rounds y to float and gives them, with the
// grains scaled to the rounding of the grain volume Gr_v.
//
// The functions work on the catalog order (SpId): a model's species are a subset
// of the catalog, given by `sp`, the catalog index of each local species.
// ---------------------------------------------------------------------------
#include <array>
#include <cmath>
#include <cstddef>

#include "core/species_catalog.h"
#include "core/species_composition.h"
#include "solve/conservation.h"

namespace arche {
namespace element_totals {

//: Number of totals: the tracked elements, then the number of grains.
inline constexpr int kN = composition::kNElements + 1;
//: Number of catalog species.
inline constexpr int kNCat = static_cast<int>(SpId::Count);

static_assert(conservation::kMaxRows == kN + 1,
              "the projection rows are the totals plus the charge");

namespace detail {

//: Index of the charge row in kRows (the last row, as in build_invariants).
inline constexpr int kChargeRow = kN;

// Conservation rows over the whole catalog, row-major (kMaxRows x kNCat).
constexpr std::array<double, conservation::kMaxRows * kNCat> make_rows() {
  std::array<double, conservation::kMaxRows * kNCat> rows{};
  for (int j = 0; j < kNCat; ++j) {
    const SpId id = static_cast<SpId>(j);
    const composition::Composition c = composition::composition_of(id);
    if (!c.known) continue;
    for (int e = 0; e < composition::kNElements; ++e)
      rows[static_cast<std::size_t>(e) * kNCat + j] = c.n[e];
    rows[static_cast<std::size_t>(composition::kNElements) * kNCat + j] =
        composition::grain_count(id);
    rows[static_cast<std::size_t>(kChargeRow) * kNCat + j] = c.q;
  }
  return rows;
}

inline constexpr std::array<double, conservation::kMaxRows * kNCat> kRows =
    make_rows();

}  // namespace detail

// ---------------------------------------------------------------------------
// totals — the kN totals per H nucleus of y (n species, catalog indices sp).
// ---------------------------------------------------------------------------
inline std::array<double, kN> totals(const double* y, const int* sp, int n) {
  std::array<double, kN> t{};
  for (int k = 0; k < kN; ++k) {
    const double* row = detail::kRows.data() + static_cast<std::size_t>(k) * kNCat;
    long double s = 0.0L;
    for (int i = 0; i < n; ++i)
      s += static_cast<long double>(row[sp[i]]) * static_cast<long double>(y[i]);
    t[k] = static_cast<double>(s);
  }
  return t;
}

// ---------------------------------------------------------------------------
// uncarried_row — the first total that y (n species, catalog indices sp) cannot
// carry, or -1: a target above what float y could have rounded to zero, while no
// species of y that carries the row is positive.  A float rounds a value of at
// most 2^-150 (half the smallest subnormal) to 0, so a row whose carriers were all
// rounded to 0 has a total of at most 2^-150 sum_i c_ki over the model's species;
// a larger target names an element that y does not hold (totals of another gas, or
// of another model).  restore() would drop such a row and keep y, so a caller
// checks it first.
// ---------------------------------------------------------------------------
inline int uncarried_row(const double* y, const int* sp, int n,
                         const double* target) {
  for (int k = 0; k < kN; ++k) {
    const double* row = detail::kRows.data() + static_cast<std::size_t>(k) * kNCat;
    double carriers = 0.0;
    bool carried = false;
    for (int i = 0; i < n; ++i) {
      carriers += row[sp[i]];
      if (row[sp[i]] != 0.0 && y[i] > 0.0) carried = true;
    }
    if (!carried && target[k] > std::ldexp(carriers, -150)) return k;
  }
  return -1;
}

// ---------------------------------------------------------------------------
// restore — move y (n species, catalog indices sp) onto the totals `target` (kN
// values) and onto zero net charge, in place.
//
// The deficit of each row, target_k - sum_i c_ki y_i, is handed to
// conservation::project_nonzero as the amount still owed to that row, with no
// increment of its own; the projection then makes the same shift it makes after a
// step.  A row that no species of y carries (all its carriers 0) is dropped,
// whatever its target: check uncarried_row() first.  Returns false, leaving y
// unchanged, where the projection declines: to reach the totals and zero net
// charge a species would have to move by more than conservation::kMaxRelShift of
// itself (a move of at most conservation::kMaxAbsShift per H nucleus is allowed),
// i.e. y and the totals do not describe the same gas, or y carries a net charge too
// large to neutralise.  A net charge of at most atol is not: where the projection
// declines, it is first removed as chem_full_step removes it from a double input
// (conservation::absorb_charge), so that both accept the same states.
// ---------------------------------------------------------------------------
namespace detail {

inline bool restore_catalog(std::array<double, kNCat>& yc,
                            const double* target) {
  const std::array<double, kNCat> y_in = yc;
  std::array<double, conservation::kMaxRows> owed{};
  for (int k = 0; k < kN; ++k) {
    const double* row = detail::kRows.data() + static_cast<std::size_t>(k) * kNCat;
    long double s = static_cast<long double>(target[k]);
    for (int j = 0; j < kNCat; ++j)
      s -= static_cast<long double>(row[j]) * static_cast<long double>(yc[j]);
    owed[k] = static_cast<double>(s);
  }
  return conservation::project_nonzero<kNCat>(
      kRows.data(), conservation::kMaxRows, kChargeRow, y_in, yc, owed);
}

}  // namespace detail

inline bool restore(double* y, const int* sp, int n, const double* target,
                    double atol) {
  std::array<double, kNCat> yc{};
  for (int i = 0; i < n; ++i) yc[sp[i]] = y[i];
  if (!detail::restore_catalog(yc, target)) {
    if (!conservation::absorb_charge<kNCat>(
            detail::kRows.data(), conservation::kMaxRows, detail::kChargeRow,
            static_cast<int>(SpId::e), atol, yc) ||
        !detail::restore_catalog(yc, target))
      return false;
  }
  for (int i = 0; i < n; ++i) y[i] = yc[sp[i]];
  return true;
}

// ---------------------------------------------------------------------------
// store_float — y (n species, catalog indices sp) rounded to float into yf, and
// into totals the kN totals of the double state that yf stands for: the targets
// restore() moves the stored y back onto.
//
// The grain species are first scaled by float(Gr_v) / Gr_v, the factor by which
// rounding the grain-volume tracer Gr_v changes it (where y holds a positive
// Gr_v).  The evaporation scales the grains by min(V / Gr_v, 1) and sets Gr_v to
// min(Gr_v, V) (solve/grain_evaporation.h), V being the grain volume at the
// step's grain temperature, so the next step divides by the stored Gr_v.
// Rounding Gr_v alone would change that ratio, and where V stays the same a Gr_v
// rounded up would evaporate grains at every step; with the grains scaled by the
// same factor, the next step gives the grains of the double state.  The totals
// are those of the scaled y (the grain species carry no element, so only the
// number of grains differs from the totals of y).  The metals locked in the dust
// are not scaled: they are part of the element totals, and below 0.975 of the
// pyroxene evaporation temperature they do not follow Gr_v.  Above it they are
// released by the same ratio, so where V stays the same there, a Gr_v rounded up
// moves up to 2^-24 of them per step from the dust to the gas (their element
// totals unchanged).
// ---------------------------------------------------------------------------
inline void store_float(const double* y, const int* sp, int n, float* yf,
                        double* totals) {
  double scale = 1.0;
  for (int i = 0; i < n; ++i)
    if (sp[i] == static_cast<int>(SpId::Gr_v) && y[i] > 0.0 &&
        static_cast<float>(y[i]) > 0.0f)
      scale = static_cast<double>(static_cast<float>(y[i])) / y[i];
  std::array<double, kNCat> ys{};
  for (int i = 0; i < n; ++i)
    ys[i] = composition::grain_count(static_cast<SpId>(sp[i])) > 0
                ? y[i] * scale
                : y[i];
  const std::array<double, kN> t = element_totals::totals(ys.data(), sp, n);
  for (int k = 0; k < kN; ++k) totals[k] = t[k];
  for (int i = 0; i < n; ++i) yf[i] = static_cast<float>(ys[i]);
}

// ---------------------------------------------------------------------------
// Catalog indices of a model's species set (core/species_catalog.h SpeciesSet).
// ---------------------------------------------------------------------------
template <class Set>
constexpr std::array<int, Set::N> catalog_indices() {
  std::array<int, Set::N> sp{};
  for (int i = 0; i < Set::N; ++i) sp[i] = static_cast<int>(Set::canonical(i));
  return sp;
}

}  // namespace element_totals
}  // namespace arche
