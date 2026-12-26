// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// finite_math_checks -- CTest gate for the NaN / Inf tests of the headers (core/finite.h),
// built three times: with the default flags, with -ffast-math and with -ffinite-math-only
// (ARCHE_TEST_FINITE_MATH_ONLY defined: the compiler may then assume that no value is NaN or Inf,
// and std::isnan, std::isfinite and x != x are folded to constants).  In every build:
//   1. arche::is_finite, is_nan and is_inf return the IEEE 754 class of NaN (quiet and signaling,
//      both signs), +-Inf, +-0, subnormals and the largest finite value, for double and float,
//      for a value passed directly and for one read through a pointer (a test that reads another
//      memory location than the one it is given fails here);
//   2. chem_full_step refuses, with std::invalid_argument, an unset T_rad (NaN), a NaN or Inf
//      abundance and a NaN or Inf saha_threshold_nH -- tests that sit in solve/chemistry.h and
//      are compiled in this translation unit with the flags of the host.
// In the finite-math-only builds the program also checks that the flag is in effect
// (__FINITE_MATH_ONLY__, or __FAST_MATH__ with icx, which leaves the former at 0) and prints
// whether std::isnan(NaN) was folded to false (information only: it is the reason for
// core/finite.h and depends on the compiler).
// Reads data/primordial.h5 (the table is loaded only to reach chem_full_step).
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>

#include "core/finite.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"

#ifdef ARCHE_TEST_FINITE_MATH_ONLY
#if !(defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__) && \
    !(defined(__FAST_MATH__) && __FAST_MATH__)
#error "ARCHE_TEST_FINITE_MATH_ONLY needs a compiler that has finite-math-only in effect"
#endif
#endif

namespace {

using M = arche::Nakauchi2019;

// Values built from bit patterns and read through a volatile, so that no compiler can see them.
double dbl(std::uint64_t bits) {
  double x;
  std::memcpy(&x, &bits, sizeof x);
  volatile double v = x;
  return v;
}
float flt(std::uint32_t bits) {
  float x;
  std::memcpy(&x, &bits, sizeof x);
  volatile float v = x;
  return v;
}

int failures = 0;
void check(bool ok, const char* what) {
  std::printf("%s %s\n", ok ? "ok  " : "FAIL", what);
  if (!ok) ++failures;
}

struct Case {
  const char* name;
  double x;
  bool nan, inf;
};

// The tests on a value in memory.  They are called through volatile pointers, so that each is
// compiled as a function of its own and has to load *p itself.
template <class T> bool nan_at(const T* p) { return arche::is_nan(*p); }
template <class T> bool inf_at(const T* p) { return arche::is_inf(*p); }
template <class T> bool finite_at(const T* p) { return arche::is_finite(*p); }

template <class T>
void fill_stack(const T* p) {
  volatile T a[64];
  for (volatile T& e : a) e = *p;
}
// The local array puts the frame of f inside the region that fill_stack has written.
template <class T>
bool call_deeper(bool (*f)(const T*), const T* p) {
  volatile int r[8];
  r[7] = f(p);
  return r[7] != 0;
}

// The class of x read through a pointer, with 1, NaN and Inf left on the stack in turn: a test
// that reads an uninitialized stack slot instead of *p gives a wrong answer for at least one.
template <class T>
bool class_from_memory_ok(const T& x, bool nan, bool inf, const T (&fills)[3]) {
  void (*volatile fill)(const T*) = &fill_stack<T>;
  bool (*volatile call)(bool (*)(const T*), const T*) = &call_deeper<T>;
  bool (*volatile is_nan_at)(const T*) = &nan_at<T>;
  bool (*volatile is_inf_at)(const T*) = &inf_at<T>;
  bool (*volatile is_finite_at)(const T*) = &finite_at<T>;
  bool ok = true;
  for (const T& v : fills) {
    fill(&v);
    ok = (call(is_nan_at, &x) == nan) && ok;
    fill(&v);
    ok = (call(is_inf_at, &x) == inf) && ok;
    fill(&v);
    ok = (call(is_finite_at, &x) == (!nan && !inf)) && ok;
  }
  return ok;
}

template <class F>
bool throws_invalid_argument(F&& f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

}  // namespace

int main() {
  const Case dcases[] = {
      {"quiet NaN", dbl(0x7ff8000000000000ULL), true, false},
      {"-quiet NaN", dbl(0xfff8000000000000ULL), true, false},
      {"signaling NaN", dbl(0x7ff0000000000001ULL), true, false},
      {"NaN with payload", dbl(0x7ffdeadbeef12345ULL), true, false},
      {"+Inf", dbl(0x7ff0000000000000ULL), false, true},
      {"-Inf", dbl(0xfff0000000000000ULL), false, true},
      {"+0", dbl(0x0ULL), false, false},
      {"-0", dbl(0x8000000000000000ULL), false, false},
      {"smallest subnormal", dbl(0x1ULL), false, false},
      {"largest finite", dbl(0x7fefffffffffffffULL), false, false},
      {"-1e300", -1.0e300, false, false},
      {"1", 1.0, false, false},
  };
  const double dfills[3] = {1.0, dbl(0x7ff8000000000000ULL), dbl(0x7ff0000000000000ULL)};
  for (const Case& c : dcases) {
    char msg[96];
    std::snprintf(msg, sizeof msg, "double %s: is_nan", c.name);
    check(arche::is_nan(c.x) == c.nan, msg);
    std::snprintf(msg, sizeof msg, "double %s: is_inf", c.name);
    check(arche::is_inf(c.x) == c.inf, msg);
    std::snprintf(msg, sizeof msg, "double %s: is_finite", c.name);
    check(arche::is_finite(c.x) == (!c.nan && !c.inf), msg);
    std::snprintf(msg, sizeof msg, "double %s: read through a pointer", c.name);
    check(class_from_memory_ok(c.x, c.nan, c.inf, dfills), msg);
  }
  const struct {
    const char* name;
    float x;
    bool nan, inf;
  } fcases[] = {
      {"quiet NaN", flt(0x7fc00000U), true, false},
      {"-quiet NaN", flt(0xffc00000U), true, false},
      {"signaling NaN", flt(0x7f800001U), true, false},
      {"+Inf", flt(0x7f800000U), false, true},
      {"-Inf", flt(0xff800000U), false, true},
      {"+0", flt(0x0U), false, false},
      {"smallest subnormal", flt(0x1U), false, false},
      {"largest finite", flt(0x7f7fffffU), false, false},
  };
  const float ffills[3] = {1.0f, flt(0x7fc00000U), flt(0x7f800000U)};
  for (const auto& c : fcases) {
    char msg[96];
    std::snprintf(msg, sizeof msg, "float %s: is_nan", c.name);
    check(arche::is_nan(c.x) == c.nan, msg);
    std::snprintf(msg, sizeof msg, "float %s: is_inf", c.name);
    check(arche::is_inf(c.x) == c.inf, msg);
    std::snprintf(msg, sizeof msg, "float %s: is_finite", c.name);
    check(arche::is_finite(c.x) == (!c.nan && !c.inf), msg);
    std::snprintf(msg, sizeof msg, "float %s: read through a pointer", c.name);
    check(class_from_memory_ok(c.x, c.nan, c.inf, ffills), msg);
  }

#ifdef ARCHE_TEST_FINITE_MATH_ONLY
  // Information: does the flag fold the <cmath> tests?  (Not a pass/fail condition.)
  std::printf("info: __FINITE_MATH_ONLY__ = %d; std::isnan(NaN) = %d, std::isfinite(Inf) = %d "
              "(correct: 1 and 0)\n",
              static_cast<int>(__FINITE_MATH_ONLY__),
              static_cast<int>(std::isnan(dbl(0x7ff8000000000000ULL))),
              static_cast<int>(std::isfinite(dbl(0x7ff0000000000000ULL))));
#endif

  // The tests of solve/chemistry.h, compiled with this translation unit's flags.
  auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  auto make_cell = [] {
    arche::ChemCell<M> c;
    c.state.y.fill(0.0);
    c.state.y[M::Sp::H] = 1.0;
    c.state.nH = 1.0e3;
    c.state.T_K = 300.0;
    c.state.mu = 1.2;
    c.state.gamma = 5.0 / 3.0;
    return c;
  };
  const double dt = 1.0e8;
  arche::ChemShielding sh{};
  {
    arche::ChemParams p{};  // T_rad is NaN until the caller sets it
    auto c = make_cell();
    check(throws_invalid_argument([&] { arche::chem_full_step<M>(c, dt, p, sh, tbl); }),
          "chem_full_step refuses an unset (NaN) T_rad");
  }
  const double nan = dbl(0x7ff8000000000000ULL), inf = dbl(0x7ff0000000000000ULL);
  const double bads[2] = {nan, inf};
  const char* const abundance_msg[2] = {"chem_full_step refuses a NaN abundance",
                                        "chem_full_step refuses an Inf abundance"};
  const char* const saha_msg[2] = {"chem_full_step refuses a NaN saha_threshold_nH",
                                   "chem_full_step refuses an Inf saha_threshold_nH"};
  for (int k = 0; k < 2; ++k) {
    arche::ChemParams p{};
    p.T_rad = 57.225;
    auto c = make_cell();
    c.state.y[M::Sp::H2] = bads[k];
    check(throws_invalid_argument([&] { arche::chem_full_step<M>(c, dt, p, sh, tbl); }),
          abundance_msg[k]);
  }
  for (int k = 0; k < 2; ++k) {
    arche::ChemParams p{};
    p.T_rad = 57.225;
    p.saha_threshold_nH = bads[k];
    auto c = make_cell();
    check(throws_invalid_argument([&] { arche::chem_full_step<M>(c, dt, p, sh, tbl); }),
          saha_msg[k]);
  }
  {
    arche::ChemParams p{};
    p.T_rad = inf;
    auto c = make_cell();
    check(throws_invalid_argument([&] { arche::chem_full_step<M>(c, dt, p, sh, tbl); }),
          "chem_full_step refuses an Inf T_rad");
  }

  std::printf("%d failure(s)\n", failures);
  return failures == 0 ? 0 : 1;
}
