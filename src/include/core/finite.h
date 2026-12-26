// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once

#include "fast_math.h"
// ---------------------------------------------------------------------------
// core/finite.h -- NaN / Inf tests that hold under -ffinite-math-only.
//
// Host flags also apply to ARCHE templates. We rely on a macro that tells when the
// compiler assumes all values are finite:
//   GCC, Clang: __FINITE_MATH_ONLY__ is nonzero (-ffast-math, -Ofast, -ffinite-math-only);
//   icx: __FINITE_MATH_ONLY__ stays 0, but __FAST_MATH__ is defined (-ffast-math,
//        -ffinite-math-only, -fp-model=fast=2, and the default model of icx 2024.1).
// Only then do we need an opaque integer test to prevent constant folding.
// Otherwise use <cmath> directly so ordinary builds pay no barrier cost.
// icx with -fp-model=precise followed by -ffinite-math-only defines neither macro: the
// tests are then folded, and nothing here can detect it.
//
//   exponent field all ones (bits 62..52 of a double, 30..23 of a float):
//     mantissa == 0 -> Inf, mantissa != 0 -> NaN; otherwise finite.
//
// This protects the tests only. A comparison such as !(x > 0.0) that is meant to
// reject NaN, and any arithmetic on Inf, still follow the host's flags; see
// docs/getting_started.md.
// ---------------------------------------------------------------------------
#include <cmath>
#include <cstdint>
#include <cstring>
#include <type_traits>

namespace arche {
#if (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__) || \
    (defined(__FAST_MATH__) && __FAST_MATH__)
namespace detail {

// An empty asm statement that the compiler cannot look into, applied to the integer. Under
// -ffinite-math-only clang marks a double that comes out of arithmetic or a call as "not NaN,
// not Inf" (the nnan / ninf flags, the nofpclass attribute); after the bit copy it then folds
// the bit-pattern test too, which is what a measurement with clang 22.1 showed (tests/
// finite_math_checks.cc): is_finite and is_inf were folded to true and false when inlined.
// The barrier hides the value from that reasoning. The operand must be a register only: with a
// memory alternative ("+m,r") GCC may give the input and the output different stack slots, and
// the empty asm copies nothing, so the result is an uninitialized slot. Without GNU asm the
// integer is read back through a volatile object, which has the same effect at the cost of a
// store and a load.
template <class U>
inline U opaque(U u) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  __asm__("" : "+r"(u));
  return u;
#else
  volatile U v = u;
  return v;
#endif
}

inline std::uint64_t float_bits(double x) noexcept {
  std::uint64_t u;
  static_assert(sizeof u == sizeof x, "double must be 64 bit");
  std::memcpy(&u, &x, sizeof u);
  return opaque(u);
}
inline std::uint32_t float_bits(float x) noexcept {
  std::uint32_t u;
  static_assert(sizeof u == sizeof x, "float must be 32 bit");
  std::memcpy(&u, &x, sizeof u);
  return opaque(u);
}

inline constexpr std::uint64_t kExpMask64 = 0x7ff0000000000000ULL;
inline constexpr std::uint64_t kAbsMask64 = 0x7fffffffffffffffULL;
inline constexpr std::uint32_t kExpMask32 = 0x7f800000U;
inline constexpr std::uint32_t kAbsMask32 = 0x7fffffffU;

}  // namespace detail

// std::isfinite: neither NaN nor +-Inf.
inline bool is_finite(double x) noexcept {
  return (detail::float_bits(x) & detail::kExpMask64) != detail::kExpMask64;
}
inline bool is_finite(float x) noexcept {
  return (detail::float_bits(x) & detail::kExpMask32) != detail::kExpMask32;
}
// std::isnan.
inline bool is_nan(double x) noexcept {
  return (detail::float_bits(x) & detail::kAbsMask64) > detail::kExpMask64;
}
inline bool is_nan(float x) noexcept {
  return (detail::float_bits(x) & detail::kAbsMask32) > detail::kExpMask32;
}
// std::isinf: +Inf or -Inf.
inline bool is_inf(double x) noexcept {
  return (detail::float_bits(x) & detail::kAbsMask64) == detail::kExpMask64;
}
inline bool is_inf(float x) noexcept {
  return (detail::float_bits(x) & detail::kAbsMask32) == detail::kExpMask32;
}
#else
inline bool is_finite(double x) noexcept { return std::isfinite(x); }
inline bool is_finite(float x) noexcept { return std::isfinite(x); }
inline bool is_nan(double x) noexcept { return std::isnan(x); }
inline bool is_nan(float x) noexcept { return std::isnan(x); }
inline bool is_inf(double x) noexcept { return std::isinf(x); }
inline bool is_inf(float x) noexcept { return std::isinf(x); }
#endif

// Integer arguments (as std::isfinite takes them) are converted to double.
template <class T, class = std::enable_if_t<std::is_integral<T>::value>>
inline bool is_finite(T x) noexcept { return is_finite(static_cast<double>(x)); }
template <class T, class = std::enable_if_t<std::is_integral<T>::value>>
inline bool is_nan(T x) noexcept { return is_nan(static_cast<double>(x)); }
template <class T, class = std::enable_if_t<std::is_integral<T>::value>>
inline bool is_inf(T x) noexcept { return is_inf(static_cast<double>(x)); }

}  // namespace arche
