// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// exp_range.cc — CTest gate for core/exp_range.h: exp_or_zero and evap_step answer
// the arguments whose exponential underflows or overflows without the math library,
// and the results must be the library's own on the machine that runs the code.
//
//   [a] std::exp(x) is +0 for x < kExpZeroBelow: 1.48e5 values from -745.2 down to
//       -760 (step 1e-4), 600 log-spaced values down to -1e300, and -inf.
//   [b] std::exp(x) is +inf for x > kExpInfAbove: 1.0e5 values from 709.79 up to
//       719.79 (step 1e-4), 600 log-spaced values up to 1e300, and +inf.
//   [c] exp_or_zero(x) has the bits of std::exp(x) on x = -800 ... 710 (step 1e-3,
//       across both limits), at +-0, +-inf and NaN.
//   [d] evap_step(T, T_v) has the bits of 1 / (1 + std::exp(80 (T / T_v - 1))) for
//       T = 1 ... 3e4 K (2001 log-spaced values) and the vaporization temperatures
//       109, 275, 425, 680 and 1908 K; the steps above T = 9.87 T_v take the
//       overflow branch.
// std::exp is called through a volatile function pointer, so the compiler neither
// folds nor vectorises the reference: it is the scalar library call of the kernels.
// Header-only and data-free.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>

#include "cooling/grain.h"
#include "core/exp_range.h"

namespace {

int g_fail = 0;

void check(bool ok, const char* what) {
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what);
  }
}

double (*volatile g_exp)(double) = static_cast<double (*)(double)>(std::exp);

bool same_bits(double a, double b) {
  std::uint64_t ua, ub;
  std::memcpy(&ua, &a, sizeof ua);
  std::memcpy(&ub, &b, sizeof ub);
  return ua == ub;
}

bool is_pos_zero(double v) { return v == 0.0 && !std::signbit(v); }

}  // namespace

int main() {
  constexpr double inf = std::numeric_limits<double>::infinity();
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();

  // [a] underflow to +0
  long n_a = 0, bad_a = 0;
  for (long i = 0; i <= 148000; ++i) {
    const double x = arche::kExpZeroBelow - 1.0e-4 * static_cast<double>(i);
    ++n_a;
    bad_a += !is_pos_zero(g_exp(x));
  }
  for (int i = 0; i <= 600; ++i) {
    const double x = -760.0 * std::pow(10.0, 297.0 * i / 600.0);
    ++n_a;
    bad_a += !is_pos_zero(g_exp(x));
  }
  ++n_a;
  bad_a += !is_pos_zero(g_exp(-inf));
  // The step from kExpZeroBelow is exact enough that the first value is the limit.
  check(is_pos_zero(g_exp(arche::kExpZeroBelow)), "[a] exp(kExpZeroBelow) == +0");
  std::printf("[a] exp(x) == +0 for x <= kExpZeroBelow: %ld values, %ld bad\n", n_a, bad_a);
  check(bad_a == 0, "[a] exp(x) == +0 below kExpZeroBelow");

  // [b] overflow to +inf
  long n_b = 0, bad_b = 0;
  for (long i = 1; i <= 100000; ++i) {
    const double x = arche::kExpInfAbove + 1.0e-4 * static_cast<double>(i);
    ++n_b;
    bad_b += !(g_exp(x) == inf);
  }
  for (int i = 0; i <= 600; ++i) {
    const double x = 720.0 * std::pow(10.0, 297.0 * i / 600.0);
    ++n_b;
    bad_b += !(g_exp(x) == inf);
  }
  ++n_b;
  bad_b += !(g_exp(inf) == inf);
  std::printf("[b] exp(x) == +inf for x > kExpInfAbove: %ld values, %ld bad\n", n_b, bad_b);
  check(bad_b == 0, "[b] exp(x) == +inf above kExpInfAbove");

  // [c] exp_or_zero has the bits of std::exp
  long n_c = 0, bad_c = 0;
  for (long i = 0; i <= 1510000; ++i) {
    const double x = -800.0 + 1.0e-3 * static_cast<double>(i);
    ++n_c;
    bad_c += !same_bits(arche::exp_or_zero(x), g_exp(x));
  }
  for (double x : {0.0, -0.0, inf, -inf, nan, arche::kExpZeroBelow,
                   std::nextafter(arche::kExpZeroBelow, 0.0),
                   std::nextafter(arche::kExpZeroBelow, -inf)}) {
    ++n_c;
    const double a = arche::exp_or_zero(x), b = g_exp(x);
    bad_c += std::isnan(x) ? !(std::isnan(a) && std::isnan(b)) : !same_bits(a, b);
  }
  std::printf("[c] exp_or_zero(x) == exp(x) bit for bit: %ld values, %ld bad\n", n_c, bad_c);
  check(bad_c == 0, "[c] exp_or_zero has the bits of std::exp");

  // [d] evap_step has the bits of its formula
  long n_d = 0, bad_d = 0, overflow = 0;
  for (double Tv : {109.0, 275.0, 425.0, 680.0, 1908.0}) {
    for (int i = 0; i <= 2000; ++i) {
      const double T = std::pow(10.0, 4.4771212547196626 * i / 2000.0);  // 1-3e4 K
      const double x = 80.0 * (T / Tv - 1.0);
      overflow += x > arche::kExpInfAbove;
      ++n_d;
      bad_d += !same_bits(arche::detail::evap_step(T, Tv), 1.0 / (1.0 + g_exp(x)));
    }
  }
  std::printf("[d] evap_step == 1 / (1 + exp(80 (T/T_v - 1))) bit for bit: %ld values "
              "(%ld past kExpInfAbove), %ld bad\n", n_d, overflow, bad_d);
  check(overflow > 0, "[d] the grid reaches the overflow branch");
  check(bad_d == 0, "[d] evap_step has the bits of its formula");

  if (g_fail) {
    std::printf("exp_range: %d FAILED\n", g_fail);
    return 1;
  }
  std::printf("exp_range: all passed\n");
  return 0;
}
