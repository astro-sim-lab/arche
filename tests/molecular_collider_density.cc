// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// molecular_collider_density.cc — CTest gate for the collider density: the CO, OH and H2O
// cooling (co_cool_eval, oh_cool_eval, h2o_cool_eval, cooling/cooling_molecular.h)
// returns a finite value for y_H2 > 1.  Their collider fraction f_c = 1 - y_H2
// (n_c = f_c nH and the per-H prefactor) is cut at 0, so every y_H2 >= 1 gives the
// value of y_H2 = 1 bit for bit, and y_H2 <= 1 keeps f_c = 1 - y_H2.
//
//   [a] y_H2 = 1 + 2.2e-16, 1.618, 2: finite, >= 0, equal to y_H2 = 1.
//   [b] y_H2 = 0, 0.25, 0.5, 1: collider_fraction equals 1 - y_H2 exactly.
//
// Input state of a call that returned NaN: nH 1.0000678e10 cm^-3, T 501.9 K, tau 3.35e-10, N_c 0.
#include <cmath>
#include <cstdio>
#include <cstring>

#include "cooling/cooling_molecular.h"

int main() {
  const double nH = 10000678416.45569, T = 501.89974123846162, tau = 3.3548413665859497e-10, Nc = 0.0;
  int fail = 0;
  auto eval = [&](double y, double out[3]) {
    out[0] = arche::co_cool_eval(nH, T, y, Nc, tau);
    out[1] = arche::oh_cool_eval(nH, T, y, Nc, tau);
    out[2] = arche::h2o_cool_eval(nH, T, y, Nc, tau);
  };
  double ref[3];
  eval(1.0, ref);
  const char* name[3] = {"CO", "OH", "H2O"};
  for (const double y : {std::nextafter(1.0, 2.0), 1.6179465263599886, 2.0}) {
    double v[3];
    eval(y, v);
    for (int k = 0; k < 3; ++k) {
      const bool ok = std::isfinite(v[k]) && v[k] >= 0.0 && std::memcmp(&v[k], &ref[k], sizeof(double)) == 0;
      if (!ok) {
        std::printf("FAIL [a] %s y_H2 %.17g: %g (y_H2 = 1 gives %g)\n", name[k], y, v[k], ref[k]);
        ++fail;
      }
    }
  }
  for (const double y : {0.0, 0.25, 0.5, 1.0}) {
    const double got = arche::mol_detail::collider_fraction(y), want = 1.0 - y;
    if (std::memcmp(&got, &want, sizeof(double)) != 0) {
      std::printf("FAIL [b] y_H2 %g: f_c %.17g, 1 - y_H2 %.17g\n", y, got, want);
      ++fail;
    }
  }
  std::printf("%s (%d failures)\n", fail ? "FAIL" : "PASS", fail);
  return fail ? 1 : 0;
}
