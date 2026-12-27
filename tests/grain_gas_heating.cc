// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// grain_gas_heating.cc — CTest gate for the grain term of the gas energy equation
// (cooling/cooling_grain.h, grain_term) where the grain temperature is at its upper
// bound T_gr = T_rad (T_gas < T_rad, balance root above T_rad).
//
//   [a] Bound active, T_gas < T_rad (T_rad = 57.225 K, z = 20; T_gas = T_rad - 0.75 K
//       and T_rad - 0.01 K; n_H = 8e5, 1e7 cm^-3; tau aimed at 1.05, 3, 10):
//       cnt_cool_metal (fixed depth) and cnt_cool_metal_consistent_solve return
//       T_gr = T_rad, and Lambda_gr is the collisional transfer
//         Lambda_gr = Z n_H 4 sigma_SB 4.9e-2 vol_gr(rho, T_gr) sqrt(T / 1e3 K)
//                     * (1 - 0.8 exp(-75 K / T)) * (T - T_gr)   [erg g^-1 s^-1]
//       written here from the formula (relative 1e-12), within 2e-3 of the same with
//       the published coefficient 1.11e-5, negative (heats the gas), and
//       Lambda_cnt = Lambda_gr + Lambda_gas.
//   [b] Bound not reached at T_rad: T_gas >= T_rad (T_rad = 57.225 K: T_gas = T_rad,
//       T_rad + 0.01 K, 100 K; T_rad = 2.725 K: T_gas = 30, 300 K), and T_gas < T_rad
//       at tau = 1e-2 (root in (T_gas, T_rad)); same n_H and both calls: Lambda_gr is
//       the radiative form 4 sigma_SB (T_gr^4 - T_rad^4) k_gr beta (to 1e-14 of
//       4 sigma_SB max(T_gr, T_rad)^4 k_gr beta).
//       Each tau of [a] is also run here for T_gas >= T_rad.
//   [c] MassPerH::Composition (m_H / m_p = 1 + 4 y_He with y_He = 0.0789, 1.3156):
//       the cases of [a] with that m_H.  T_gr = T_rad, Lambda_gr is the transfer of [a]
//       at rho = n_H m_H times dust_per_gram_factor = kMassPerHConstant / (m_H / m_p)
//       (relative 1e-12: vol_gr is per gram of gas of the reference composition and
//       the dust per H nucleus is fixed), and its ratio to the [a] value is that factor
//       (relative 1e-9; vol_gr(rho, T_rad) does not depend on rho below the ice
//       sublimation temperature).
//
// Exit 0 when every check passes, 1 otherwise.  Header-only and data-free.
// Usage: grain_gas_heating [--out DIR]  (default: no file; DIR/grain_gas_heating.tsv
// gets one row per call)

#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>
#include <vector>

#include "cooling/cooling_grain.h"
#include "core/state.h"

namespace {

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
constexpr double kZ = 1.0;  // metallicity Z_metal [Z_sun]

bool close_rel(double a, double b, double rel) {
  return std::abs(a - b) <= rel * std::max(std::abs(a), std::abs(b));
}

// The continuum outputs of one call.
struct Out {
  double T_gr = 0.0, k_gr = 0.0, k_gas = 0.0, L_gr = 0.0, L_gas = 0.0, L_cnt = 0.0;
  double tau = 0.0, esc = 0.0;
};

// call 0: cnt_cool_metal on the depth tau of the grains at T_rad and the gas;
// call 1: cnt_cool_metal_consistent_solve on the column of that depth.
// mH: m_H / m_p (kMH for the default MassPerH::Constant).
Out run(int call, double nH, double T_gas, double T_rad, double tau_aim,
        double mH = kMH) {
  const double rho = mH * arche::phys::m_p * nH;
  const double k_gas = arche::detail::eval_opacity(T_gas, rho);
  const double column =
      tau_aim / (k_gas + kZ * arche::detail::kp_gr(rho, T_rad) *
                             arche::dust_per_gram_factor(mH));
  Out o;
  o.T_gr = 0.5 * (T_gas + T_rad);  // initial guess [K]
  if (call == 0) {
    o.tau = tau_aim;
    o.esc = tau_aim > 1.0 ? 1.0 / (tau_aim * tau_aim) : 1.0;
    arche::cnt_cool_metal(nH, T_gas, T_rad, o.tau, o.esc, kZ, mH, o.T_gr, o.k_gr,
                          o.k_gas, o.L_gr, o.L_gas, o.L_cnt);
  } else {
    arche::cnt_cool_metal_consistent_solve(nH, T_gas, T_rad, column, kZ, mH,
                                           arche::GrainBalance::TgasField, o.T_gr, o.k_gr,
                                           o.k_gas, o.L_gr, o.L_gas, o.L_cnt, o.tau,
                                           o.esc);
  }
  return o;
}

// Collisional transfer to the gas [erg g^-1 s^-1], positive when it cools the gas,
// with the coefficient `c` = 4 sigma_SB 4.9e-2 or the published 1.11e-5, per gram of a
// gas with m_H = mH m_p (the dust per H nucleus fixed: kMH / mH of the table's value).
double transfer(double c, double nH, double T_gas, double T_gr, double mH = kMH) {
  const double rho = mH * arche::phys::m_p * nH;
  return c * kZ * nH * arche::detail::vol_gr(rho, T_gr) * std::sqrt(T_gas * 1.0e-3) *
         (1.0 - 0.8 * std::exp(-75.0 / T_gas)) * (T_gas - T_gr) * (kMH / mH);
}

// Radiative form [erg g^-1 s^-1] at the call's T_gr, k_gr and beta.
double radiative(const Out& o, double T_rad) {
  const double Tg4 = o.T_gr * o.T_gr * o.T_gr * o.T_gr;
  const double Tr4 = T_rad * T_rad * T_rad * T_rad;
  return 4.0 * arche::phys::sigma_B * (Tg4 - Tr4) * o.k_gr * o.esc;
}

// Rounding scale of the radiative form: 4 sigma_SB max(T_gr, T_rad)^4 k_gr beta, so the
// comparison does not depend on the cancellation in T_gr^4 - T_rad^4 near T_rad.
double radiative_scale(const Out& o, double T_rad) {
  const double T = std::max(o.T_gr, T_rad);
  return 4.0 * arche::phys::sigma_B * T * T * T * T * o.k_gr * o.esc;
}

}  // namespace

int main(int argc, char** argv) {
  std::string out;
  for (int k = 1; k < argc; ++k) {
    if (std::strcmp(argv[k], "--out") == 0 && k + 1 < argc) {
      out = argv[++k];
    } else {
      std::fprintf(stderr, "usage: grain_gas_heating [--out DIR]\n");
      return 2;
    }
  }
  std::FILE* tsv = nullptr;
  if (!out.empty()) {
    std::error_code ec;
    std::filesystem::create_directories(out, ec);
    tsv = std::fopen((out + "/grain_gas_heating.tsv").c_str(), "w");
    if (tsv)
      std::fprintf(tsv,
                   "part\tcall\tnH_cm-3\tT_gas_K\tT_rad_K\ttau\tT_gr_K\tLambda_gr\t"
                   "transfer\tradiative\n");
  }
  const char* names[2] = {"cnt_cool_metal", "cnt_cool_metal_consistent_solve"};
  const double c_code = 4.0 * arche::phys::sigma_B * 4.9e-2;  // [erg s^-1 K^-1]
  const double T_rad20 = 2.725 * 21.0;                        // z = 20 [K]
  const std::vector<double> nHs = {8.0e5, 1.0e7};             // [cm^-3]
  const std::vector<double> taus = {1.05, 3.0, 10.0};

  auto row = [&](const char* part, int call, double nH, double T_gas, double T_rad,
                 const Out& o, double mH = kMH) {
    if (tsv)
      std::fprintf(tsv, "%s\t%s\t%.3e\t%.9g\t%.9g\t%.6e\t%.12g\t%.6e\t%.6e\t%.6e\n", part,
                   names[call], nH, T_gas, T_rad, o.tau, o.T_gr, o.L_gr,
                   transfer(c_code, nH, T_gas, o.T_gr, mH), radiative(o, T_rad));
  };

  // [a]
  for (double dT : {0.75, 0.01}) {
    for (double nH : nHs) {
      for (double tau : taus) {
        for (int call = 0; call < 2; ++call) {
          const double T_gas = T_rad20 - dT;
          const Out o = run(call, nH, T_gas, T_rad20, tau);
          const double H = transfer(c_code, nH, T_gas, o.T_gr);
          char buf[220];
          std::snprintf(buf, sizeof buf,
                        "[a] %s nH=%.0e T_gas=T_rad-%g tau=%g: T_gr=%.12g Lambda_gr=%.6e "
                        "transfer=%.6e",
                        names[call], nH, dT, tau, o.T_gr, o.L_gr, H);
          check(o.T_gr == T_rad20, std::string(buf) + " at the bound T_rad");
          check(close_rel(o.L_gr, H, 1.0e-12), std::string(buf) + " Lambda_gr = transfer");
          check(close_rel(o.L_gr, transfer(1.11e-5, nH, T_gas, o.T_gr), 2.0e-3),
                std::string(buf) + " Lambda_gr = transfer with 1.11e-5");
          check(o.L_gr < 0.0, std::string(buf) + " heats the gas");
          check(o.L_cnt == o.L_gr + o.L_gas, std::string(buf) + " Lambda_cnt sum");
          row("a", call, nH, T_gas, T_rad20, o);
        }
      }
    }
  }

  // [b]
  struct Unbound {
    double T_rad, T_gas, tau;
  };
  std::vector<Unbound> ub;
  for (double tau : {1.0e-2, 1.05, 3.0, 10.0}) {
    for (double T_gas : {T_rad20, T_rad20 + 0.01, 100.0}) ub.push_back({T_rad20, T_gas, tau});
    for (double T_gas : {30.0, 300.0}) ub.push_back({2.725, T_gas, tau});
  }
  for (double dT : {0.75, 0.01}) ub.push_back({T_rad20, T_rad20 - dT, 1.0e-2});
  for (const Unbound& u : ub) {
    for (double nH : nHs) {
      for (int call = 0; call < 2; ++call) {
        const Out o = run(call, nH, u.T_gas, u.T_rad, u.tau);
        char buf[220];
        std::snprintf(buf, sizeof buf,
                      "[b] %s nH=%.0e T_gas=%.9g T_rad=%.9g tau=%g: T_gr=%.12g "
                      "Lambda_gr=%.6e radiative=%.6e",
                      names[call], nH, u.T_gas, u.T_rad, u.tau, o.T_gr, o.L_gr,
                      radiative(o, u.T_rad));
        if (u.T_gas < u.T_rad)
          check(o.T_gr < u.T_rad, std::string(buf) + " below the bound T_rad");
        check(std::abs(o.L_gr - radiative(o, u.T_rad)) <=
                  1.0e-14 * radiative_scale(o, u.T_rad),
              std::string(buf) + " Lambda_gr = radiative form");
        row("b", call, nH, u.T_gas, u.T_rad, o);
      }
    }
  }

  // [c]
  const double mH_c = 1.0 + 4.0 * 0.0789;  // m_H / m_p for y_He = 0.0789
  for (double dT : {0.75, 0.01}) {
    for (double nH : nHs) {
      for (double tau : taus) {
        for (int call = 0; call < 2; ++call) {
          const double T_gas = T_rad20 - dT;
          const Out o = run(call, nH, T_gas, T_rad20, tau, mH_c);
          const Out o0 = run(call, nH, T_gas, T_rad20, tau);
          const double H = transfer(c_code, nH, T_gas, o.T_gr, mH_c);
          char buf[240];
          std::snprintf(buf, sizeof buf,
                        "[c] %s nH=%.0e T_gas=T_rad-%g tau=%g mH=%.4f: T_gr=%.12g "
                        "Lambda_gr=%.6e transfer=%.6e",
                        names[call], nH, dT, tau, mH_c, o.T_gr, o.L_gr, H);
          check(o.T_gr == T_rad20, std::string(buf) + " at the bound T_rad");
          check(close_rel(o.L_gr, H, 1.0e-12),
                std::string(buf) + " Lambda_gr = transfer per gram of the cell's gas");
          check(close_rel(o.L_gr / o0.L_gr, arche::dust_per_gram_factor(mH_c), 1.0e-9),
                std::string(buf) + " ratio to the Constant value = dust_per_gram_factor");
          row("c", call, nH, T_gas, T_rad20, o, mH_c);
        }
      }
    }
  }

  if (tsv) std::fclose(tsv);
  std::printf("grain_gas_heating: %d checks, %d failed\n", g_total, g_fail);
  return g_fail == 0 ? 0 : 1;
}
