// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once

#include "fast_math.h"
// ---------------------------------------------------------------------------
// exp_range.h — exp(x) where the range of double already decides the result
//
// exp(x) < 2^-1075 (half the smallest subnormal) for x < -1075 ln 2 = -745.1332,
// and it rounds to +0; exp(x) > DBL_MAX for x > ln DBL_MAX = 709.7827, and it
// overflows to +inf.  The math library reaches these results through its error
// path (it raises the floating-point exception and sets errno), about ten times
// slower than an ordinary argument, and rate coefficients, Boltzmann factors and
// attenuations at low temperature or large depth take such arguments often.
//
// exp_or_zero(x) returns +0 for x < kExpZeroBelow without calling the library and
// std::exp(x) otherwise (NaN included).  kExpZeroBelow and kExpInfAbove keep a
// margin of 0.067 and 0.007 from the exact limits for the library's rounding, so
// the result is the library's own: tests/exp_range.cc checks on the machine that
// runs the code that std::exp returns +0 below kExpZeroBelow and +inf above
// kExpInfAbove.
// ---------------------------------------------------------------------------
#include <cmath>

namespace arche {

// Below this, std::exp(x) is +0.
inline constexpr double kExpZeroBelow = -745.2;
// Above this, std::exp(x) is +inf.
inline constexpr double kExpInfAbove = 709.79;

inline double exp_or_zero(double x) {
  return x < kExpZeroBelow ? 0.0 : std::exp(x);
}

}  // namespace arche
