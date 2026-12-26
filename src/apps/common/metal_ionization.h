// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE

#pragma once

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <optional>

#include "collapse_defaults.h"
#include "env_number.h"

namespace metal_ionization {

struct Rates {
  double cr_column = collapse_defaults::kCrAttenuColDens;

  // Short-lived (SRA) and long-lived (LRA) radionuclide rates [s^-1],
  // Nakauchi et al. (2021), eqs. (14) and (13), respectively.
  static constexpr double kShortLivedRate = 7.6e-19;
  static constexpr double kLongLivedRate = 1.4e-22;
  double short_lived_fraction = 0.076;  // Nakauchi et al. (2021), eq. (14).
  double long_lived_per_solar = kLongLivedRate;

  // An explicit scale sets the entire corresponding term in Nakauchi
  // et al. (2021), eq. (15), including a scale of zero.
  std::optional<double> short_lived_scale;
  std::optional<double> long_lived_scale;

  double short_lived(double zeta_cr0) const {
    return short_lived_scale ? *short_lived_scale * kShortLivedRate
                            : short_lived_fraction * zeta_cr0;
  }

  double long_lived(double metallicity) const {
    const double rate_at_solar = long_lived_scale
                                     ? *long_lived_scale * kLongLivedRate
                                     : long_lived_per_solar;
    return rate_at_solar * metallicity;
  }

  // Total rate [s^-1], Nakauchi et al. (2021), eq. (15), with the
  // one-sided column [g cm^-2] and metallicity in solar units.
  double total(double zeta_cr0, double column, double metallicity) const {
    const double attenuation = std::exp(-column / cr_column);
    const double lra = long_lived(metallicity);
    if (short_lived_scale)
      return zeta_cr0 * attenuation + short_lived(zeta_cr0) + lra;
    return zeta_cr0 * (attenuation + short_lived_fraction) + lra;
  }
};

inline bool parse_env(Rates& rates) {
  // An explicit scale replaces the whole term, so a coefficient set with it
  // would be ignored: each term takes one setting.
  auto one_setting = [](const char* scale, const char* coefficient,
                        const char* term) {
    const char* a = std::getenv(scale);
    const char* b = std::getenv(coefficient);
    if (a && a[0] != '\0' && b && b[0] != '\0') {
      std::fprintf(stderr,
                   "ERROR: %s and %s both set the %s radionuclide term; "
                   "set only one\n",
                   scale, coefficient, term);
      return false;
    }
    return true;
  };

  using env_number::kNonNegative;
  using env_number::read;
  return read("METAL_CR_ATTEN_COL_DENS", rates.cr_column,
              env_number::kPositiveOrInf) &&
         read("METAL_CR_ATTEN_SECOND_FRAC", rates.short_lived_fraction,
              kNonNegative) &&
         read("METAL_CR_METAL_BKGND", rates.long_lived_per_solar,
              kNonNegative) &&
         read("METAL_SRA_RATE", rates.short_lived_scale, kNonNegative) &&
         read("METAL_LRA_RATE", rates.long_lived_scale, kNonNegative) &&
         one_setting("METAL_SRA_RATE", "METAL_CR_ATTEN_SECOND_FRAC",
                     "short-lived") &&
         one_setting("METAL_LRA_RATE", "METAL_CR_METAL_BKGND", "long-lived");
}

}  // namespace metal_ionization
