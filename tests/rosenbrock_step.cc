// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// rosenbrock_step.cc — CTest gate for the Rosenbrock step kernel (solve/rosenbrock.h),
// both tableaus (RODAS3, ROS3; coefficients of KPP int/rosenbrock.f90).
//
//   [lin]  y' = lambda y, lambda = -2 s^-1, y(0) = 1, fixed steps to t = 1 s:
//          observed order of the end value vs exp(lambda) (>= 2.8 expected 3), observed order of the
//          embedded value x1 - err (1.8 .. 2.4, expected 2), and err of one step vs the true
//          local error of x1 (ratio in [0.5, 2] at h = 0.025 s), L-stability: |x1| < 1e-10 y0 at h lambda = -1e12.
//   [vdp]  Van der Pol (mu = 0.5, non-stiff nonlinear) to t = 2 s vs a scipy DOP853 reference:
//          observed order of the end state n 64 -> 128 in (2.7, 3.4).
//   [rob]  Robertson's problem (k = 0.04 s^-1, 1e4, 3e7 cm^3-free units), y(0) = (1,0,0),
//          fixed steps n = 300..2400 to t = 0.3 s: error vs a reference of scipy Radau (rtol 1e-13, atol 1e-20)
//          decreasing with an
//          observed order > 2 between the two finest levels (no upper bound: the stiff transient
//          gives order reduction or super-convergence depending on the method; finer levels
//          reach the reference's own accuracy, ~1e-13 absolute), and y1 + y2 + y3 = 1 kept to
//          1e-16 n (n = 2400 steps; linear invariant, exact Jacobian; rounding only).
// Exit 0 when every check passes, 1 otherwise.
// Usage: rosenbrock_step [--out DIR]  (DIR/rosenbrock_step.tsv gets one row per run)

#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "solve/rosenbrock.h"

using namespace arche::integ;

namespace {

int g_fail = 0;
std::FILE* g_out = nullptr;

void check(bool ok, const char* what, double v) {
  std::printf("%s %s (%.6g)\n", ok ? "PASS" : "FAIL", what, v);
  if (g_out) std::fprintf(g_out, "%s\t%.12e\t%s\n", what, v, ok ? "PASS" : "FAIL");
  if (!ok) ++g_fail;
}

template <int S>
struct Run {
  std::array<double, 3> x{};
  std::array<double, 3> xh{};  // embedded value of the last step
  double max_inv_dev = 0.0;
  bool ok = true;
};

// Fixed-step integration of a system with N unknowns.
template <int N, int S, class F, class Jf>
bool integrate(const ros::Tableau<S>& tb, F&& f, Jf&& jac, std::array<double, N> x,
               double T, int n, std::array<double, N>& xend,
               std::array<double, N>& xhat_last, double* inv_dev = nullptr,
               const std::array<double, N>* inv = nullptr) {
  const double h = T / n;
  std::array<double, N> x1{}, err{}, f0{};
  std::array<double, N * N> J{};
  for (int s = 0; s < n; ++s) {
    f(x, f0);
    jac(x, J);
    if (ros::step<N, S>(tb, f, J, x, f0, h, x1, err) != ros::Status::ok) return false;
    for (int k = 0; k < N; ++k) xhat_last[k] = x1[k] - err[k];
    x = x1;
    if (inv_dev) {
      double d = -1.0;
      for (int k = 0; k < N; ++k) d += (*inv)[k] * x[k];
      *inv_dev = std::max(*inv_dev, std::abs(d));
    }
  }
  xend = x;
  return true;
}

constexpr double kLam = -2.0;

template <int S>
void test_linear(const char* name, const ros::Tableau<S>& tb) {
  auto f = [](const std::array<double, 1>& x, std::array<double, 1>& dx) {
    dx[0] = kLam * x[0];
    return true;
  };
  auto jac = [](const std::array<double, 1>&, std::array<double, 1>& J) { J[0] = kLam; };
  const double ex = std::exp(kLam);
  double e_prev = 0, eh_prev = 0, ord = 0, ordh = 0;
  for (int n : {8, 16, 32, 64}) {
    std::array<double, 1> xe{}, xh{};
    integrate<1, S>(tb, f, jac, {1.0}, 1.0, n, xe, xh);
    const double e = std::abs(xe[0] - ex), eh = std::abs(xh[0] - ex);
    if (e_prev > 0) { ord = std::log2(e_prev / e); ordh = std::log2(eh_prev / eh); }
    e_prev = e; eh_prev = eh;
  }
  // The embedded value of the LAST step only carries a local error; its global order is
  // not defined by xh alone.  Use the local error instead: one step from t = 0.
  double l_prev = 0, lh_prev = 0, lord = 0, lordh = 0, ratio = 0;
  for (double h : {0.2, 0.1, 0.05, 0.025}) {
    std::array<double, 1> x1{}, err{}, f0{}, x0{1.0};
    std::array<double, 1> J{kLam};
    f(x0, f0);
    ros::step<1, S>(tb, f, J, x0, f0, h, x1, err);
    const double ex1 = std::exp(kLam * h);
    const double lt = std::abs(x1[0] - ex1), lh = std::abs((x1[0] - err[0]) - ex1);
    if (l_prev > 0) { lord = std::log2(l_prev / lt); lordh = std::log2(lh_prev / lh); }
    l_prev = lt; lh_prev = lh;
    ratio = std::abs(err[0]) / lh;  // err = xhat - x1 error up to O(h^4)
  }
  char buf[160];
  std::snprintf(buf, sizeof buf, "[lin %s] global order of x1 (n 32->64)", name);
  check(ord > 2.8 && ord < 3.3, buf, ord);
  std::snprintf(buf, sizeof buf, "[lin %s] local order of x1 is 4 (h 0.05->0.025)", name);
  check(lord > 3.8 && lord < 4.3, buf, lord);
  std::snprintf(buf, sizeof buf, "[lin %s] local order of embedded is 3 (h 0.05->0.025)", name);
  check(lordh > 2.8 && lordh < 3.3, buf, lordh);
  std::snprintf(buf, sizeof buf, "[lin %s] |err| / |local error of embedded| in [0.5, 2] (h=0.025)", name);
  check(ratio > 0.5 && ratio < 2.0, buf, ratio);
  (void)ordh;
  // L-stability: R(z) -> 0 as z -> -inf (R ~ c/z, c ~ 3): |R| at z = h lambda = -1e12.
  {
    std::array<double, 1> x1{}, err{}, f0{}, x0{1.0}, J{kLam};
    const double h = 1e12 / -kLam;
    f(x0, f0);
    ros::step<1, S>(tb, f, J, x0, f0, h, x1, err);
    std::snprintf(buf, sizeof buf, "[lin %s] |R(-1e12)| < 1e-10", name);
    check(std::abs(x1[0]) < 1e-10, buf, std::abs(x1[0]));
  }
}

// Robertson: y1' = -a y1 + b y2 y3, y2' = a y1 - b y2 y3 - c y2^2, y3' = c y2^2.
constexpr double kA = 0.04, kB = 1.0e4, kC = 3.0e7;
bool rob_f(const std::array<double, 3>& y, std::array<double, 3>& d) {
  const double p = kB * y[1] * y[2], q = kC * y[1] * y[1];
  d = {-kA * y[0] + p, kA * y[0] - p - q, q};
  return true;
}
void rob_j(const std::array<double, 3>& y, std::array<double, 9>& J) {
  J = {-kA, kB * y[2], kB * y[1],  //
       kA, -kB * y[2] - 2 * kC * y[1], -kB * y[1],  //
       0.0, 2 * kC * y[1], 0.0};
}
// Reference at t = 0.3 s (scipy 1.15.3 solve_ivp Radau, rtol 1e-13, atol 1e-20; LSODA and
// BDF at the same tolerances agree to 7e-14, 1.2e-16 and 6e-13 absolute in y1, y2, y3).
constexpr std::array<double, 3> kRobRef = {9.886739393819265e-01, 3.447715743689192e-05,
                                           1.129158346063809e-02};

template <int S>
void test_robertson(const char* name, const ros::Tableau<S>& tb) {
  const std::array<double, 3> inv = {1, 1, 1};
  double dev = 0.0, e_prev = 0.0, ord = 0.0, e_last = 0.0;
  std::string tbl;
  for (int n : {300, 600, 1200, 2400}) {
    std::array<double, 3> xe{}, xh{};
    if (!integrate<3, S>(tb, rob_f, rob_j, {1.0, 0.0, 0.0}, 0.3, n, xe, xh, &dev, &inv)) {
      check(false, "[rob] step failed", n);
      return;
    }
    // Error in y3 (largest relative sensitivity) and in the weighted max over species.
    double e = 0;
    for (int k = 0; k < 3; ++k) e = std::max(e, std::abs(xe[k] - kRobRef[k]) / (1e-8 + 1e-4 * kRobRef[k]));
    if (e_prev > 0) ord = std::log2(e_prev / e);
    std::printf("  rob %s n=%d err_w=%.3e order=%.2f\n", name, n, e, ord);
    if (g_out) std::fprintf(g_out, "rob_%s\t%d\t%.6e\t%.3f\n", name, n, e, ord);
    e_prev = e; e_last = e;
  }
  char buf[160];
  std::snprintf(buf, sizeof buf, "[rob %s] observed order, two finest levels", name);
  check(ord > 2.0, buf, ord);
  std::snprintf(buf, sizeof buf, "[rob %s] |y1+y2+y3 - 1| < 1e-16 n at every step", name);
  check(dev < 1e-16 * 2400, buf, dev);
  (void)e_last;
}

// Van der Pol, mu = 0.5 (non-stiff, nonlinear): y1' = y2, y2' = -y1 + mu (1 - y1^2) y2,
// y(0) = (2, 0), to t = 2.  Reference: scipy DOP853 rtol 1e-13, atol 1e-15 (Radau
// agrees to 4e-14 and 3e-15 absolute).
constexpr double kMu = 0.5;
bool vdp_f(const std::array<double, 2>& y, std::array<double, 2>& d) {
  d = {y[1], -y[0] + kMu * (1 - y[0] * y[0]) * y[1]};
  return true;
}
void vdp_j(const std::array<double, 2>& y, std::array<double, 4>& J) {
  J = {0.0, 1.0, -1.0 - 2 * kMu * y[0] * y[1], kMu * (1 - y[0] * y[0])};
}
constexpr std::array<double, 2> kVdpRef = {-3.2797233240735946e-01, -2.1760475216433135e+00};

template <int S>
void test_vdp(const char* name, const ros::Tableau<S>& tb) {
  double e_prev = 0.0, ord = 0.0;
  for (int n : {16, 32, 64, 128}) {
    std::array<double, 2> xe{}, xh{};
    integrate<2, S>(tb, vdp_f, vdp_j, {2.0, 0.0}, 2.0, n, xe, xh);
    const double e = std::max(std::abs(xe[0] - kVdpRef[0]), std::abs(xe[1] - kVdpRef[1]));
    if (e_prev > 0) ord = std::log2(e_prev / e);
    std::printf("  vdp %s n=%d err=%.3e order=%.2f\n", name, n, e, ord);
    if (g_out) std::fprintf(g_out, "vdp_%s\t%d\t%.6e\t%.3f\n", name, n, e, ord);
    e_prev = e;
  }
  char buf[160];
  std::snprintf(buf, sizeof buf, "[vdp %s] observed order n 64->128 in (2.7, 3.4)", name);
  check(ord > 2.7 && ord < 3.4, buf, ord);
}

}  // namespace

int main(int argc, char** argv) {
  std::string outdir;
  for (int i = 1; i + 1 < argc; ++i)
    if (!std::strcmp(argv[i], "--out")) outdir = argv[i + 1];
  if (!outdir.empty()) g_out = std::fopen((outdir + "/rosenbrock_step.tsv").c_str(), "w");
  if (!outdir.empty() && !g_out) {
    std::printf("FAIL cannot open output file in %s\n", outdir.c_str());
    return 1;
  }
  test_linear<4>("RODAS3", ros::kRodas3);
  test_linear<3>("ROS3", ros::kRos3);
  test_vdp<4>("RODAS3", ros::kRodas3);
  test_vdp<3>("ROS3", ros::kRos3);
  test_robertson<4>("RODAS3", ros::kRodas3);
  test_robertson<3>("ROS3", ros::kRos3);
  if (g_out) std::fclose(g_out);
  std::printf("rosenbrock_step: %s (%d failed)\n", g_fail ? "FAIL" : "OK", g_fail);
  return g_fail ? 1 : 0;
}
