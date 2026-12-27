// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// env_number.h — numeric environment variables of the one-zone collapse apps
//
// read, read_int — the value of the variable `var`.  Unset or empty leaves `out` at
//   its value.  The whole string must be a number, in the range the rule states;
//   otherwise an ERROR line naming the variable goes to stderr and the result is
//   false: the caller then stops with exit status 1 before the first step.
//   "nan" and "inf" are numbers to std::stod, and a NaN fails every comparison, so
//   each rule states the accepted range (never the refused one).
// from_env — the value, or `fallback` when unset; ends the process instead of
//   returning false.
// ---------------------------------------------------------------------------
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

namespace env_number {

struct Rule {
  bool (*accepts)(double);
  const char* text;  // completes "<variable> must be ..."
};

inline constexpr Rule kFinite{[](double v) { return std::isfinite(v); },
                             "finite"};
inline constexpr Rule kPositive{
    [](double v) { return std::isfinite(v) && v > 0.0; }, "finite and > 0"};
inline constexpr Rule kNonNegative{
    [](double v) { return std::isfinite(v) && v >= 0.0; }, "finite and >= 0"};
// Where infinity means "no limit".
inline constexpr Rule kPositiveOrInf{[](double v) { return v > 0.0; }, "> 0"};
inline constexpr Rule kNonNegativeOrInf{[](double v) { return v >= 0.0; },
                                        ">= 0"};
inline constexpr Rule kFraction{
    [](double v) { return v >= 0.0 && v <= 1.0; }, "in [0, 1]"};
inline constexpr Rule kBelowOne{
    [](double v) { return v >= 0.0 && v < 1.0; }, "in [0, 1)"};
inline constexpr Rule kBelowHalf{
    [](double v) { return v >= 0.0 && v < 0.5; }, "in [0, 0.5)"};
inline constexpr Rule kIonizesH{
    [](double v) { return std::isfinite(v) && v > 13.6; },
    "finite and > 13.6 eV (HI ionization threshold)"};

// Out: double or std::optional<double>.
template <class Out>
bool read(const char* var, Out& out, const Rule& rule) {
  const char* env = std::getenv(var);
  if (!env || env[0] == '\0') return true;
  double v = 0.0;
  try {
    std::size_t end = 0;
    v = std::stod(env, &end);
    if (env[end] != '\0') throw std::invalid_argument(var);
  } catch (const std::out_of_range&) {
    std::fprintf(stderr, "ERROR: %s='%s' is outside the range of a double\n",
                 var, env);
    return false;
  } catch (const std::invalid_argument&) {
    std::fprintf(stderr, "ERROR: %s='%s' is not a valid number\n", var, env);
    return false;
  }
  if (!rule.accepts(v)) {
    std::fprintf(stderr, "ERROR: %s must be %s, got %s\n", var, rule.text, env);
    return false;
  }
  out = v;
  return true;
}

// An integer setting, in any notation of a number (1000000, 1e6).
inline bool read_int(const char* var, int& out, int min) {
  double v = out;
  if (!read(var, v, kFinite)) return false;
  if (v != std::floor(v) || v < min || v > std::numeric_limits<int>::max()) {
    std::fprintf(stderr, "ERROR: %s must be an integer in [%d, %d], got %s\n",
                 var, min, std::numeric_limits<int>::max(), std::getenv(var));
    return false;
  }
  out = static_cast<int>(v);
  return true;
}

inline double from_env(const char* var, double fallback, const Rule& rule) {
  if (!read(var, fallback, rule)) std::exit(1);
  return fallback;
}

}  // namespace env_number
