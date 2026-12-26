// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// lte_blend_overflow.cc — CTest gate for the overflow of nH / n_cr: build_prim_context
// (kinetics/rates.h) caps the critical-density ratio crit_ratio = nH / n_cr at
// DBL_MAX when it overflows to +inf, so the GA08 LTE/low-density blend (lte_blend,
// lte_blend_noguard) gives k_LTE instead of the NaN of the weight inf/(1+inf).
//
//   [a] A state where the ratio overflowed in a collapse: nH 8.236e22 cm^-3,
//       T 4.758426e6 K, y_He 2.709e-7.  nH / n_cr overflows (n_cr,He of GA08 eq. 17
//       is ~1e-292 cm^-3); build_prim_context gives crit_ratio = DBL_MAX
//       (crit_ratio_HD = nH / (100 n_cr) stays finite), and every blend of the
//       context's v0/LTE pairs is finite and equal to k_LTE within the round trip
//       pow(10, log10(k)) of lte_blend, which is up to ~|log10 k| ln 10 ulp (64 eps).
//   [b] A finite state (nH 1e4 cm^-3, T 300 K): crit_ratio equals nH / n_cr.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

#include "kinetics/rates.h"

namespace {
bool same(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }
}  // namespace

int main() {
  int fail = 0;

  // [a]
  const double T = 4.758426e6, nH = 8.236e22, yH = 1.0e-3, yH2 = 1.0e-10, yHe = 2.709e-7;
  const arche::PrimRateContext c = arche::build_prim_context(T, nH, yH, yH2, yHe, 0.0);
  const double dmax = std::numeric_limits<double>::max();
  if (c.crit_ratio != dmax || !std::isfinite(c.crit_ratio_HD)) {
    std::printf("FAIL [a] crit_ratio %g (expected DBL_MAX), crit_ratio_HD %g (expected finite)\n", c.crit_ratio,
                c.crit_ratio_HD);
    ++fail;
  }
  const struct {
    const char* name;
    double v0, lte;
  } pairs[] = {{"k12", c.k12v0, c.k12LTE}, {"k13", c.k13v0, c.k13LTE}, {"k21", c.k21v0, c.k21LTE},
               {"k37", c.k37v0, c.k37LTE}, {"k47", c.k47v0, c.k47LTE}};
  for (const auto& p : pairs) {
    const double a = arche::lte_blend(p.v0, p.lte, c.crit_ratio);
    const double b = arche::lte_blend_noguard(p.v0, p.lte, c.crit_ratio);
    const double tol = 64.0 * std::numeric_limits<double>::epsilon() * p.lte;
    if (!(std::isfinite(a) && std::isfinite(b) && std::fabs(a - p.lte) <= tol && std::fabs(b - p.lte) <= tol)) {
      std::printf("FAIL [a] %s: lte_blend %.17g, noguard %.17g, k_LTE %.17g\n", p.name, a, b, p.lte);
      ++fail;
    }
  }

  // [b]
  const double nH2 = 1.0e4;
  const arche::PrimRateContext d = arche::build_prim_context(300.0, nH2, 0.5, 0.25, 0.08, 0.0);
  if (!same(d.crit_ratio, nH2 / d.ncr)) {
    std::printf("FAIL [b] crit_ratio %.17g differs from nH / n_cr %.17g\n", d.crit_ratio, nH2 / d.ncr);
    ++fail;
  }

  if (fail == 0) std::printf("lte_blend_overflow: all checks passed\n");
  return fail == 0 ? 0 : 1;
}
