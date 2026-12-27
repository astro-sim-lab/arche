// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#include <cmath>
#include <cstdio>

#include "metal_ionization.h"

namespace {

bool check(const char* name, double actual, double expected) {
  if (std::abs(actual - expected) <= 1e-14 * std::abs(expected)) {
    return true;
  }
  std::fprintf(stderr, "%s: got %.17g s^-1, expected %.17g s^-1\n",
               name, actual, expected);
  return false;
}

}  // namespace

int main() {
  constexpr double cr = 1e-17;
  constexpr double short_lived = 7.6e-19;
  constexpr double long_lived = 1.4e-22;
  constexpr double column = 96.0;

  metal_ionization::Rates rates;
  bool passed =
      check("CR off, solar", rates.total(0.0, column, 1.0), long_lived);
  passed &= check("CR off, subsolar", rates.total(0.0, column, 0.01),
                  long_lived * 0.01);
  passed &= check("CR off, zero metallicity", rates.total(0.0, column, 0.0),
                  0.0);
  passed &= check("defaults with attenuated CR", rates.total(cr, column, 1.0),
                  cr * std::exp(-1.0) + short_lived + long_lived);

  rates.short_lived_scale = 1.0;
  rates.long_lived_scale = 1.0;
  passed &= check("explicit scales replace defaults",
                  rates.total(cr, column, 1.0),
                  cr * std::exp(-1.0) + short_lived + long_lived);
  passed &= check("explicit SRA with CR off", rates.total(0.0, column, 1.0),
                  short_lived + long_lived);

  rates.short_lived_fraction = 0.2;
  rates.long_lived_per_solar = 3e-22;
  passed &= check("explicit scales replace custom coefficients",
                  rates.total(cr, column, 1.0),
                  cr * std::exp(-1.0) + short_lived + long_lived);

  rates.short_lived_scale = 0.0;
  passed &= check("SRA off", rates.total(cr, column, 1.0),
                  cr * std::exp(-1.0) + long_lived);
  rates.long_lived_scale = 0.0;
  passed &= check("both radionuclides off", rates.total(cr, column, 1.0),
                  cr * std::exp(-1.0));
  passed &= check("all sources off", rates.total(0.0, column, 1.0), 0.0);

  rates.short_lived_scale.reset();
  rates.long_lived_scale.reset();
  passed &= check("custom fallback coefficients", rates.total(cr, column, 1.0),
                  cr * std::exp(-1.0) + 0.2 * cr + 3e-22);
  return passed ? 0 : 1;
}
