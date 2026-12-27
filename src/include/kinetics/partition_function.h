// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include "core/state.h"
#include "kinetics/topology.h"

// ---------------------------------------------------------------------------
// partition_function.h — generic partition-function primitives.
//
// Interpolators shared by every model, plus the PfProvider abstraction that
// expresses a single species' partition function uniformly as one of four
// kinds: a constant, an analytic fit, a 32-point BC16 table, or a tabulated
// (T, Q) numeric table.  Model layers build per-species provider tables on top
// of this primitive set (see models/<model>/partition_function_*.h), so the
// physical forms live in one place and every model reads them through the same
// evaluator.
//
// Sources:
//   P09   = Pagano+09
//   BC16  = Barklem & Collet 2016 (atoms and diatomics, 32-point hardcoded
//           tables, cubic spline in log10 Q vs log10 T as BC16 recommend)
//   PJ16  = Popovas & Jorgensen 2016 (H2 polynomial fits)
//   HITRAN / ExoMol — tabulated data read as numeric tables.
//
// Outside the range of its source, every form is held at its end value.
// ---------------------------------------------------------------------------

namespace arche {
namespace detail {

// Linear interpolation on a sorted (T, value) vector.
// Clamps to boundary values outside the tabulated range.
inline double pf_interp(const std::vector<std::pair<double, double>>& tab,
                        double T_K) {
  if (tab.empty()) return 1.0;
  if (T_K <= tab.front().first) return tab.front().second;
  if (T_K >= tab.back().first) return tab.back().second;
  // Find first entry with T >= T_K
  auto it = std::lower_bound(
      tab.begin(), tab.end(), std::pair<double, double>{T_K, 0.0},
      [](const auto& a, const auto& b) { return a.first < b.first; });
  auto lo = std::prev(it);
  double t = (T_K - lo->first) / (it->first - lo->first);
  return (1.0 - t) * lo->second + t * it->second;
}

// BC16 32-point temperature grid [K]: the T >= 1 K part of the 42-point grid
// of BC16 Tables 6 and 8.
constexpr std::array<double, 32> kTBC = {
    1.0,    1.3,    1.7,    2.0,    3.0,    5.0,    7.0,    10.0,
    15.0,   20.0,   30.0,   50.0,   70.0,   100.0,  130.0,  170.0,
    200.0,  250.0,  300.0,  500.0,  700.0,  1000.0, 1500.0, 2000.0,
    3000.0, 4000.0, 5000.0, 6000.0, 7000.0, 8000.0, 9000.0, 10000.0};

// A BC16 table prepared for cubic-spline interpolation of y = log10 Q in
// x = log10 T, with not-a-knot end conditions.  m holds d2y/dx2 at the nodes.
struct Bc16Spline {
  std::array<double, 32> x{};
  std::array<double, 32> y{};
  std::array<double, 32> m{};
};

// Build the spline of one 32-point BC16 table (values on the kTBC grid).
inline Bc16Spline make_bc16_spline(const std::array<double, 32>& q) {
  constexpr int n = 32;
  Bc16Spline s;
  for (int i = 0; i < n; ++i) {
    s.x[i] = std::log10(kTBC[i]);
    s.y[i] = std::log10(q[i]);
  }
  std::array<double, n - 1> h{};
  for (int i = 0; i < n - 1; ++i) h[i] = s.x[i + 1] - s.x[i];

  // Tridiagonal system for m[1..n-2]: row k = i - 1 for interior node i.
  // Not-a-knot (d3y/dx3 continuous at nodes 1 and n-2) eliminates m[0] and
  // m[n-1]:  m[0] = ((h0+h1) m1 - h0 m2) / h1, and symmetrically at the end.
  constexpr int nk = n - 2;
  std::array<double, nk> a{}, b{}, c{}, r{};
  for (int i = 1; i <= n - 2; ++i) {
    const int k = i - 1;
    a[k] = h[i - 1];
    b[k] = 2.0 * (h[i - 1] + h[i]);
    c[k] = h[i];
    r[k] =
        6.0 * ((s.y[i + 1] - s.y[i]) / h[i] - (s.y[i] - s.y[i - 1]) / h[i - 1]);
  }
  b[0] += h[0] * (h[0] + h[1]) / h[1];
  c[0] -= h[0] * h[0] / h[1];
  b[nk - 1] += h[n - 2] * (h[n - 2] + h[n - 3]) / h[n - 3];
  a[nk - 1] -= h[n - 2] * h[n - 2] / h[n - 3];

  // Thomas algorithm.
  for (int k = 1; k < nk; ++k) {
    const double w = a[k] / b[k - 1];
    b[k] -= w * c[k - 1];
    r[k] -= w * r[k - 1];
  }
  s.m[nk] = r[nk - 1] / b[nk - 1];
  for (int k = nk - 2; k >= 0; --k)
    s.m[k + 1] = (r[k] - c[k] * s.m[k + 2]) / b[k];
  s.m[0] = ((h[0] + h[1]) * s.m[1] - h[0] * s.m[2]) / h[1];
  s.m[n - 1] =
      ((h[n - 2] + h[n - 3]) * s.m[n - 2] - h[n - 2] * s.m[n - 3]) / h[n - 3];
  return s;
}

// The abscissa of a BC16 table at T_K: log10 T, with T held inside 1–1e4 K.
inline double bc16_x(double T_K) {
  return std::log10(std::min(std::max(T_K, kTBC.front()), kTBC.back()));
}

// Evaluate a BC16 table at x = bc16_x(T_K) (the tables share it at one temperature).
inline double bc16_interp_x(const Bc16Spline& s, double x) {
  // Interval [x_lo, x_lo+1] containing x.
  int lo =
      static_cast<int>(std::upper_bound(s.x.begin() + 1, s.x.end() - 1, x) -
                       s.x.begin()) -
      1;
  const double hh = s.x[lo + 1] - s.x[lo];
  const double A = (s.x[lo + 1] - x) / hh, B = 1.0 - A;
  const double y = A * s.y[lo] + B * s.y[lo + 1] +
                   ((A * A * A - A) * s.m[lo] + (B * B * B - B) * s.m[lo + 1]) *
                       hh * hh / 6.0;
  return std::pow(10.0, y);
}

// Evaluate a BC16 table.  Outside 1–1e4 K, Q is held at its end value.
inline double bc16_interp(const Bc16Spline& s, double T_K) {
  return bc16_interp_x(s, bc16_x(T_K));
}

}  // namespace detail

// ---------------------------------------------------------------------------
// PfProvider — one species' partition function as a uniform descriptor.
//
// A species' partition function takes one of four shapes:
//   Constant     — temperature-independent value (e.g. e-, H+, He).
//   Analytic     — a closed-form fit f(T_K) (e.g. the H multi-level sum, the
//                  piecewise H2 polynomial).
//   Bc16         — spline interpolation of a 32-point BC16 table over the
//                  kTBC grid.
//   NumericTable — interpolation on a per-species tabulated (T, Q) vector,
//                  scaled by `divisor` (nuclear-spin degeneracy removal).
//
// pf_eval() evaluates a descriptor; the four factory helpers below build one.
// Each kind evaluates its formula in a fixed operation order.
// ---------------------------------------------------------------------------
enum class PfKind { Constant, Analytic, Bc16, NumericTable };

struct PfProvider {
  PfKind kind = PfKind::Constant;
  double constant = 1.0;                     // Constant
  double (*analytic)(double T_K) = nullptr;  // Analytic
  const detail::Bc16Spline* bc16 = nullptr;  // Bc16 (uses kTBC grid)
  double divisor = 1.0;                      // NumericTable scaling
};

inline PfProvider pf_const(double c) {
  PfProvider p;
  p.kind = PfKind::Constant;
  p.constant = c;
  return p;
}
inline PfProvider pf_analytic(double (*f)(double)) {
  PfProvider p;
  p.kind = PfKind::Analytic;
  p.analytic = f;
  return p;
}
inline PfProvider pf_bc16(const detail::Bc16Spline* table) {
  PfProvider p;
  p.kind = PfKind::Bc16;
  p.bc16 = table;
  return p;
}
inline PfProvider pf_numeric(double divisor) {
  PfProvider p;
  p.kind = PfKind::NumericTable;
  p.divisor = divisor;
  return p;
}

// Evaluate one species' partition function.  `table` is the per-species
// numeric (T, Q) data; it is used only by the NumericTable kind and ignored
// otherwise.
inline double pf_eval(const PfProvider& p, double T_K,
                      const std::vector<std::pair<double, double>>& table) {
  switch (p.kind) {
    case PfKind::Constant:
      return p.constant;
    case PfKind::Analytic:
      return p.analytic(T_K);
    case PfKind::Bc16:
      return detail::bc16_interp(*p.bc16, T_K);
    case PfKind::NumericTable:
      return detail::pf_interp(table, T_K) / p.divisor;
  }
  return 1.0;
}

}  // namespace arche
