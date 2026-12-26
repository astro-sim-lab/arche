// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_temperature_bound.cc — CTest gate for the upper bound of the grain
// temperature of cooling/grain.h: T_gr <= max(T_gas, T_rad).
//
// Where T_gas < T_rad the radiation field warms the grains above the gas; at small
// tau the balance has its root in (T_gas, T_rad], and a bound at T_gas would return
// T_gas.  At large tau omukai2005 and emitter_field still return a root <= T_rad;
// tgas_field has its root above T_rad and returns the bound T_rad, which is not a
// root of the balance ([c]).
//
//   [a] T_gas < T_rad (T_rad = 57.2 K, z = 20; T_gas = 10, 30, 50 K; nH =
//       1e0, 1e2, 1e4, 1e6, 1e8, 1e10 cm^-3): grtemp and grtemp_consistent with each of
//       the three GrainBalance values return T_gas < T_gr <= T_rad, and the
//       value is a root of the balance written here from the equations of
//       cooling/grain.h (func < 0 at T_gr (1 - 1e-9), func > 0 at T_gr
//       (1 + 1e-9)).  The depth is tau ~ 1e-2 (beta = 1), where the roots of
//       all three balances lie in the interval.
//   [b] T_gas > T_rad (T_rad = 2.725 K, T_gas = 30, 100, 300 K): the same
//       calls return T_gr <= T_gas, and the value is a root (or, for
//       tgas_field where the depth makes beta < 1 - exp(-tau), the documented
//       clamp T_gr = T_gas).
//
//   [c] T_gas < T_rad at high depth (tau aimed at 3, 10, 100; T_gas = 10, 30, 50 K;
//       n_H = 1 ... 1e10 cm^-3; grtemp_consistent, three balances, five initial
//       guesses T_gas, mid, T_rad, 2 T_rad, 5 K): 0 < T_gr <= T_rad (below T_gas is
//       possible at high depth, e.g. omukai2005 at n_H = 1e10 cm^-3: 49.6 K for
//       T_gas = 50 K, the CMB heating being cut by e^-tau), the five
//       results agree to 1e-9 T_rad (no dependence on the guess), and each is a
//       root or, where the balance has no root <= T_rad (measured: tgas_field
//       at tau >= 3 for T_gas = 30, 50 K and at tau = 100 for T_gas = 10 K; its root
//       lies above T_rad, e.g. 59.2 K at tau 3, 112 K at tau 10 for T_gas = 30 K,
//       n_H = 1 cm^-3), the
//       bound T_gr = T_rad.  The number of clamped cases is printed.
//
// Exit 0 when every check passes, 1 otherwise.  Header-only and data-free.
// Usage: grain_temperature_bound [--out DIR]  (default: no file; DIR/
// grain_temperature_bound.tsv gets one row per call)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>
#include <vector>

#include "cooling/grain.h"
#include "core/state.h"

namespace {

using arche::GrainBalance;

int g_fail = 0;
int g_total = 0;

void check(bool ok, const std::string& what) {
  ++g_total;
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what.c_str());
  }
}

// m_H / m_p of the default mass per H nucleus (MassPerH::Constant).
constexpr double kMH = arche::kMassPerHConstant;
constexpr double kZ = 1.0e-2;          // grain amount Z_metal [1]
constexpr double kTauTarget = 1.0e-2;  // continuum optical depth aimed at [1]

struct Depth {
  double tau, esc, fact;
};

Depth depth_at(double kp, double k_gas, double column) {
  Depth d;
  d.tau = (k_gas + kZ * kp) * column;
  d.esc = d.tau > 1.0 ? 1.0 / (d.tau * d.tau) : 1.0;
  d.fact = d.tau <= 1.0e-3 ? d.tau - 0.5 * d.tau * d.tau : 1.0 - std::exp(-d.tau);
  return d;
}

// Balance written from the header's equations.  `depth_follows` selects tau(Td)
// (grtemp_consistent) or the fixed depth `fixed` (grtemp).
double balance_f(GrainBalance b, bool depth_follows, const Depth& fixed, double nH,
                 double T_gas, double T_rad, double k_gas, double column, double Td) {
  const double rho = kMH * arche::phys::m_p * nH;
  const double kp = arche::detail::kp_gr(rho, Td);
  const Depth d = depth_follows ? depth_at(kp, k_gas, column) : fixed;
  const double L = 4.9e-2 * arche::detail::vol_gr(rho, Td) * std::sqrt(T_gas * 1.0e-3) *
                   (1.0 - 0.8 * std::exp(-75.0 / T_gas)) * (T_gas - Td);
  const double Td4 = std::pow(Td, 4.0), Tg4 = std::pow(T_gas, 4.0),
               Tr4 = std::pow(T_rad, 4.0);
  switch (b) {
    case GrainBalance::TgasField:
      return kp * Td4 * d.esc - nH * L - kp * (Tg4 * d.fact + Tr4 * std::exp(-d.tau));
    case GrainBalance::Omukai2005:
      return kp * Td4 * d.esc - nH * L - kp * Tr4 * std::exp(-d.tau);
    case GrainBalance::EmitterField: {
      const double k_sum = k_gas + kZ * kp;
      const double w_gas = k_sum > 0.0 ? k_gas / k_sum : 1.0;
      return kp * d.esc * (Td4 - Tr4) - nH * L - kp * (1.0 - d.esc) * w_gas * (Tg4 - Td4);
    }
  }
  return 0.0;
}

const char* name(GrainBalance b) {
  return b == GrainBalance::TgasField ? "tgas_field"
         : b == GrainBalance::Omukai2005 ? "omukai2005" : "emitter_field";
}

}  // namespace

int main(int argc, char** argv) {
  std::string out;
  for (int k = 1; k < argc; ++k) {
    if (std::strcmp(argv[k], "--out") == 0 && k + 1 < argc) {
      out = argv[++k];
    } else {
      std::fprintf(stderr, "usage: grain_temperature_bound [--out DIR]\n");
      return 2;
    }
  }
  std::FILE* tsv = nullptr;
  if (!out.empty()) {
    std::error_code ec;
    std::filesystem::create_directories(out, ec);
    tsv = std::fopen((out + "/grain_temperature_bound.tsv").c_str(), "w");
    if (tsv) std::fprintf(tsv, "part\tcall\tbalance\tnH_cm-3\tT_gas_K\tT_rad_K\ttau\tT_gr_K\n");
  }

  struct Case { const char* part; double T_rad; std::vector<double> T_gas; };
  const std::vector<double> nHs = {1.0, 1.0e2, 1.0e4, 1.0e6, 1.0e8, 1.0e10};
  const std::vector<Case> cases = {
      {"a", 57.2, {10.0, 30.0, 50.0}},
      {"b", 2.725, {30.0, 100.0, 300.0}},
  };
  const GrainBalance bals[3] = {GrainBalance::TgasField, GrainBalance::Omukai2005,
                                GrainBalance::EmitterField};

  for (const Case& c : cases) {
    const bool below = c.part[0] == 'a';
    for (double T_gas : c.T_gas) {
      for (double nH : nHs) {
        const double rho = kMH * arche::phys::m_p * nH;
        const double kp0 = arche::detail::kp_gr(rho, c.T_rad);
        const double k_gas = 0.0;  // no gas continuum opacity: tau from the grains only
        const double column = kTauTarget / (kZ * kp0);  // [g cm^-2]
        const Depth fixed = depth_at(kp0, k_gas, column);
        const double T_hi = std::max(T_gas, c.T_rad);

        for (int call = 0; call < 2; ++call) {
          for (GrainBalance b : bals) {
            // grtemp has one balance, the TgasField one: call 0 only for it.
            if (call == 0 && b != GrainBalance::TgasField) continue;
            double T_gr = 0.5 * (T_gas + c.T_rad);  // initial guess [K]
            double tau = fixed.tau;
            if (call == 0) {
              arche::grtemp(nH, T_gas, fixed.tau, fixed.esc, fixed.fact, c.T_rad, kMH, T_gr);
            } else {
              double esc = 0.0, fact = 0.0;
              arche::grtemp_consistent(nH, T_gas, column, k_gas, kZ, c.T_rad, kMH, b, T_gr,
                                       tau, esc, fact);
            }
            char buf[200];
            std::snprintf(buf, sizeof buf, "[%s] %s %s nH=%.0e T_gas=%g T_rad=%g: T_gr=%.9g",
                          c.part, call == 0 ? "grtemp" : "grtemp_consistent", name(b), nH,
                          T_gas, c.T_rad, T_gr);
            const bool in_bound = T_gr <= T_hi * (1.0 + 1.0e-12);
            check(in_bound, std::string(buf) + " within max(T_gas, T_rad)");
            if (below) {
              check(T_gr > T_gas * (1.0 + 1.0e-6),
                    std::string(buf) + " above T_gas (not clamped to it)");
            }
            const bool follows = call == 1;
            const double fm = balance_f(b, follows, fixed, nH, T_gas, c.T_rad, k_gas,
                                        column, T_gr * (1.0 - 1.0e-9));
            const double fp = balance_f(b, follows, fixed, nH, T_gas, c.T_rad, k_gas,
                                        column, T_gr * (1.0 + 1.0e-9));
            char rb[80];
            std::snprintf(rb, sizeof rb, " is a root (f- = %.3e, f+ = %.3e)", fm, fp);
            // TgasField has no root below T_gas where beta < 1 - exp(-tau) and is then
            // clamped at T_gas (documented); the depth follows the hot grains in [b].
            const bool clamped = !below && b == GrainBalance::TgasField && T_gr == T_gas;
            check((fm < 0.0 && fp > 0.0) || clamped, std::string(buf) + rb);
            if (tsv)
              std::fprintf(tsv, "%s\t%s\t%s\t%.3e\t%.6g\t%.6g\t%.6e\t%.12g\n", c.part,
                           call == 0 ? "grtemp" : "grtemp_consistent", name(b), nH, T_gas,
                           c.T_rad, tau, T_gr);
          }
        }
      }
    }
  }
  // [c]
  long n_c = 0, n_clamped = 0, n_other = 0;
  for (GrainBalance b : bals) {
    for (double T_gas : {10.0, 30.0, 50.0}) {
      for (double nH : {1.0, 1.0e4, 1.0e8, 1.0e10}) {
        for (double tau_aim : {3.0, 10.0, 100.0}) {
          const double T_rad = 57.2;
          const double rho = kMH * arche::phys::m_p * nH;
          const double column = tau_aim / (kZ * arche::detail::kp_gr(rho, T_rad));
          const double seeds[5] = {T_gas, 0.5 * (T_gas + T_rad), T_rad, 2.0 * T_rad, 5.0};
          double res[5], taus[5];
          for (int i = 0; i < 5; ++i) {
            double T = seeds[i], tau = 0.0, esc = 0.0, fact = 0.0;
            arche::grtemp_consistent(nH, T_gas, column, 0.0, kZ, T_rad, kMH, b, T, tau, esc,
                                     fact);
            res[i] = T;
            taus[i] = tau;
          }
          const double mn = *std::min_element(res, res + 5), mx = *std::max_element(res, res + 5);
          char buf[200];
          std::snprintf(buf, sizeof buf, "[c] %s T_gas=%g nH=%.0e tau=%g: T_gr in %.10g .. %.10g",
                        name(b), T_gas, nH, tau_aim, mn, mx);
          ++n_c;
          check(mn > 0.0 && mx <= T_rad, std::string(buf) + " within (0, T_rad]");
          check(mx - mn <= 1.0e-9 * T_rad, std::string(buf) + " independent of the guess");
          const Depth none{0.0, 1.0, 0.0};
          const double fm = balance_f(b, true, none, nH, T_gas, T_rad, 0.0, column, res[2] * (1.0 - 1.0e-9));
          const double fp = balance_f(b, true, none, nH, T_gas, T_rad, 0.0, column, res[2] * (1.0 + 1.0e-9));
          if (fm < 0.0 && fp > 0.0) {
            // a root
          } else if (std::abs(res[2] - T_rad) <= 1.0e-12 * T_rad) {
            ++n_clamped;
          } else {
            ++n_other;
            check(false, std::string(buf) + " neither a root nor the bound");
          }
          if (tsv)
            std::fprintf(tsv, "c\tgrtemp_consistent\t%s\t%.3e\t%.6g\t%.6g\t%.6e\t%.12g\n",
                         name(b), nH, T_gas, T_rad, taus[2], res[2]);
        }
      }
    }
  }
  std::printf("[c] %ld cases at high depth, %ld at the bound T_rad (no root in (T_gas, T_rad]), "
              "%ld neither\n", n_c, n_clamped, n_other);
  check(n_clamped > 0, "[c] some cases reach the bound (the test covers the no-root regime)");
  if (tsv) std::fclose(tsv);
  std::printf("grain_temperature_bound: %d checks, %d failed\n", g_total, g_fail);
  return g_fail == 0 ? 0 : 1;
}
