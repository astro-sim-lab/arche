// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// hd_cooling_option — CTest gate for ChemParams::hd_cooling, the HD line cooling
// coefficient per molecule (cooling/cooling.h hd_cooling_coeff).
//
//   [a] lipovka2005 is bit-identical to the expression used before the option
//       (Lipovka et al. 2005 eq. 4, written out below), on a grid of n_H =
//       1e-3-1e12 cm^-3 (including 1 and 1e8) and T = 2.725-2.725e4 K.
//   [b] The pieces of ncr against values computed by hand from the sources:
//       L_LTE (Coppola et al. 2011 eq. 7, Table 1) at 10, 100, 1e3, 1e4 K;
//       L_low (Lipovka et al. 2005 eq. 5) at 300 K and 1e4 K; L_low (Galli & Palla
//       1998 eq. A.8 with Table A.3 / 1.27) at 20 K and 100 K (relative 1e-12 for
//       L_LTE, 1e-13 otherwise).
//   [c] Limits and shape of ncr on n_H = 1e-6-1e24 cm^-3, T = 1-1e5 K:
//       never above L_LTE (exactly); increasing in n_H; L / (n_H L_low) and L / L_LTE
//       equal (1 + 1e-6^0.55)^(-1/0.55) at n_cr / n_H = 1e6 and 1e-6 and tend to 1 (to
//       1e-5 at 1e10 and 1e-10); L = 2^(-1/0.55) L_LTE at n_cr; against Lipovka et al.
//       (2005) eq. 4 on 100-1e3 K, 1-1e8 cm^-3: rms < 0.06 dex, max < 0.18 dex; 0 at n_H = 0 and T = 0; finite and >= 0 at T = 0.1 K; NaN for a
//       NaN T or n_H and for T < 0; increasing in T on 2.725-1e4 K at 1e5 cm^-3; the
//       net term L(T) - L(T_rad) is 0 at T_rad, < 0 below and > 0 above.
//   [d] Continuity of L_LTE and L_low in T at the joins (10 K, 1e4 K for L_LTE;
//       181.868 K and 2e4 K for L_low): f(T) against f one ulp below T, relative
//       1e-13; L_LTE(5 K) = L_LTE(10 K) exp[-128.385 K (1/T - 1/10 K)] (1e-13).
//   [e] Wiring: ChemParams{}.hd_cooling == ncr; lines_at<Nakauchi2019> gives r.HD
//       and r.per_HD of hd_cooling with the chosen form (relative 1e-12);
//       chem_full_step<Nakauchi2019> with both forms succeeds and the HD cooling
//       differs at a cold dense state; a cast value outside the enumeration throws
//       std::invalid_argument; chem_full_step<Nakauchi2021> runs with both forms.
//   [f] The reader of the collapse applications: unset, "ncr" -> ncr;
//       "lipovka2005" -> lipovka2005.
// Abundances are per H nucleus.  Reads data/primordial.h5 and data/metal_grain.h5;
// runs from the project root.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include "collapse_driver.h"
#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "thermo/eos.h"

using arche::HdCooling;

namespace {

int g_fail = 0;

void check(bool ok, const char* what, double v) {
  std::printf("%s %s (%.6e)\n", ok ? "ok  " : "FAIL", what, v);
  if (!ok) ++g_fail;
}

double rel(double a, double b) { return std::abs(a / b - 1.0); }

// The HD coefficient as coded in cooling.h before the option.
double lipovka_old(double nH, double T_K) {
  double lgT = std::log10(T_K);
  double L0_HD;
  if (nH < 1.0) {
    double lgL = -42.57688 + 21.93385 * lgT - 10.19097 * (lgT * lgT) +
                 2.19906 * (lgT * lgT * lgT) -
                 0.17334 * (lgT * lgT * lgT * lgT);
    L0_HD = std::pow(10.0, lgL) * nH;
  } else {
    double lgn = (nH < 1.0e8) ? std::log10(nH) : std::log10(1.0e8);
    double lgL =
        -42.57688 + 0.92433 * lgn + 0.54962 * (lgn * lgn) -
        0.07676 * (lgn * lgn * lgn) + 0.00275 * (lgn * lgn * lgn * lgn) +
        (21.93385 + 0.77952 * lgn - 1.06447 * (lgn * lgn) +
         0.11864 * (lgn * lgn * lgn) - 0.00366 * (lgn * lgn * lgn * lgn)) *
            lgT +
        (-10.19097 - 0.54263 * lgn + 0.62343 * (lgn * lgn) -
         0.07366 * (lgn * lgn * lgn) + 0.002514 * (lgn * lgn * lgn * lgn)) *
            (lgT * lgT) +
        (2.19906 + 0.11711 * lgn - 0.13768 * (lgn * lgn) +
         0.01759 * (lgn * lgn * lgn) - 0.000666317 * (lgn * lgn * lgn * lgn)) *
            (lgT * lgT * lgT) +
        (-0.17334 - 0.00835 * lgn + 0.0106 * (lgn * lgn) -
         0.001482 * (lgn * lgn * lgn) + 0.000061926 * (lgn * lgn * lgn * lgn)) *
            (lgT * lgT * lgT * lgT);
    L0_HD = std::pow(10.0, lgL);
  }
  return L0_HD;
}

void check_old_form() {
  std::printf("[a] lipovka2005 bit-identical to the expression before the option\n");
  bool same = true;
  for (int i = 0; i <= 60; ++i) {
    const double nH = std::pow(10.0, -3.0 + 0.25 * i);  // 1e-3 .. 1e12, with 1 and 1e8
    for (int j = 0; j <= 40; ++j) {
      const double T = 2.725 * std::pow(10.0, 0.1 * j);  // 2.725 .. 2.725e4 K
      same = same && arche::hd_cooling_coeff(nH, T, HdCooling::lipovka2005) ==
                         lipovka_old(nH, T);
      same = same && arche::hd_lipovka2005_coeff(nH, T) == lipovka_old(nH, T);
    }
  }
  check(same, "hd_cooling_coeff(lipovka2005) == old expression on the grid", 0.0);
  // hd_cooling with the old form is the old coefficient times the same factors.
  const double nH = 1.0e5, T = 40.0, rho = 1.0e5 * 1.4 * arche::phys::m_p;
  const double a = arche::hd_cooling(nH, T, rho, 1.0e-5, 1.0e18, 0.1, HdCooling::lipovka2005);
  const double b = lipovka_old(nH, T) * 1.0e-5 * nH * arche::fesc_HD(1.0e18, T) *
                   std::exp(-0.1) / rho;
  // Relative 1e-13: the compiler may contract the product to FMA differently here than
  // in hd_cooling (observed ~1e-16).  The applications' bit-identity is checked on runs.
  check(rel(a, b) <= 1.0e-13, "hd_cooling(lipovka2005) = old product", a);
}

void check_pieces() {
  std::printf("[b] the pieces of ncr against hand values\n");
  // Coppola et al. (2011) Table 1, HD: log10 W = sum a_n x^n.
  auto cop = [](double T) {
    const double a[] = {-55.5725, 56.649, -37.9102, 12.698, -2.02424, 0.122393};
    const double x = std::log10(T);
    double s = 0.0, xn = 1.0;
    for (double c : a) { s += c * xn; xn *= x; }
    return std::pow(10.0, s);
  };
  for (double T : {10.0, 100.0, 1.0e3, 1.0e4})
    check(rel(arche::hd_lte_coeff(T), cop(T)) <= 1.0e-12, "L_LTE = Coppola eq. 7",
          arche::hd_lte_coeff(T));
  check(rel(arche::hd_lte_coeff(3.0e4), cop(1.0e4)) <= 1.0e-13,
        "L_LTE held at its 1e4 K value above 1e4 K", arche::hd_lte_coeff(3.0e4));
  auto lip5 = [](double T) {
    const double x = std::log10(T);
    return std::pow(10.0, -42.45906 + 21.90083 * x - 10.1954 * x * x +
                              2.19788 * x * x * x - 0.17286 * x * x * x * x);
  };
  for (double T : {300.0, 1.0e4})
    check(rel(arche::hd_low_coeff(T), lip5(T)) <= 1.0e-13, "L_low = Lipovka eq. 5",
          arche::hd_low_coeff(T));
  check(rel(arche::hd_low_coeff(5.0e4), lip5(2.0e4)) <= 1.0e-13,
        "L_low held at its 2e4 K value above 2e4 K", arche::hd_low_coeff(5.0e4));
  auto gp = [](double T) {
    const double kB = 1.380649e-16;
    const double g10 = (4.4e-12 + 3.6e-13 * std::pow(T, 0.77)) / 1.27;
    const double g21 = (4.1e-12 + 2.1e-13 * std::pow(T, 0.92)) / 1.27;
    return 2.0 * g10 * 128.0 * kB * std::exp(-128.0 / T) +
           5.0 / 3.0 * g21 * 255.0 * kB * std::exp(-255.0 / T);
  };
  for (double T : {20.0, 100.0})
    check(rel(arche::hd_low_coeff(T), gp(T)) <= 1.0e-13, "L_low = Galli & Palla eq. A.8",
          arche::hd_low_coeff(T));
  // Hand evaluation of GP98 eq. A.8 at 100 K: g10 = (4.4e-12 + 3.6e-13 * 100^0.77)/1.27,
  // log10 L_low = -24.704 (to 1e-3 dex).
  check(std::abs(std::log10(arche::hd_low_coeff(100.0)) + 24.704) < 1.0e-3,
        "log10 L_low(100 K) = -24.704", std::log10(arche::hd_low_coeff(100.0)));
}

void check_limits() {
  std::printf("[c] limits and shape of ncr\n");
  bool below_lte = true, mono = true, finite = true;
  double worst_low = 0.0, worst_high = 0.0, worst_far = 0.0, worst_ncr = 0.0;
  for (int j = 0; j <= 50; ++j) {
    const double T = std::pow(10.0, 0.1 * j);  // 1 .. 1e5 K
    const double lte = arche::hd_lte_coeff(T), low = arche::hd_low_coeff(T);
    double prev = 0.0;
    for (int i = 0; i <= 120; ++i) {
      const double nH = std::pow(10.0, -6.0 + 0.25 * i);  // 1e-6 .. 1e24
      const double L = arche::hd_cooling_coeff(nH, T);
      below_lte = below_lte && L <= lte;
      mono = mono && L >= prev;
      finite = finite && std::isfinite(L) && L >= 0.0;
      prev = L;
    }
    // x = n_cr / n_H = 1e6: L / (n_H L_low) = x (1 + x^b)^(-1/b) = (1 + x^-b)^(-1/b);
    // x = 1e-6: L / L_LTE is the same number.
    const double b = 0.55, f = std::pow(1.0 + std::pow(1.0e-6, b), -1.0 / b);
    const double n_lo = 1.0e-6 * lte / low;
    worst_low = std::max(worst_low, rel(arche::hd_cooling_coeff(n_lo, T) / (n_lo * low), f));
    const double n_hi = 1.0e6 * lte / low;
    worst_high = std::max(worst_high, rel(arche::hd_cooling_coeff(n_hi, T) / lte, f));
    worst_far = std::max(worst_far,
                         rel(arche::hd_cooling_coeff(1.0e-10 * lte / low, T) / (1.0e-10 * lte), 1.0));
    worst_far = std::max(worst_far, rel(arche::hd_cooling_coeff(1.0e10 * lte / low, T) / lte, 1.0));
    worst_ncr = std::max(worst_ncr, rel(arche::hd_cooling_coeff(lte / low, T) / lte,
                                        std::pow(2.0, -1.0 / b)));
  }
  double sum2 = 0.0, dmax = 0.0;
  int count = 0;
  for (int j = 0; j <= 40; ++j)
    for (int i = 0; i <= 32; ++i) {
      const double T = std::pow(10.0, 2.0 + 0.025 * j), nH = std::pow(10.0, 0.25 * i);
      const double d = std::log10(arche::hd_cooling_coeff(nH, T) / lipovka_old(nH, T));
      sum2 += d * d;
      dmax = std::max(dmax, std::abs(d));
      ++count;
    }
  const double rms = std::sqrt(sum2 / count);
  check(rms < 0.06, "rms against Lipovka eq. 4, 100-1e3 K, 1-1e8 cm^-3 [dex]", rms);
  check(dmax < 0.18, "max against Lipovka eq. 4, 100-1e3 K, 1-1e8 cm^-3 [dex]", dmax);
  check(below_lte, "L <= L_LTE on the grid", 0.0);
  check(mono, "L non-decreasing in n_H on the grid", 0.0);
  check(finite, "L finite and >= 0", 0.0);
  check(worst_low <= 1.0e-12, "n_cr / n_H = 1e6: fraction of n_H L_low", worst_low);
  check(worst_high <= 1.0e-12, "n_cr / n_H = 1e-6: fraction of L_LTE", worst_high);
  check(worst_far <= 1.0e-5, "limits n_H L_low and L_LTE at n_cr / n_H = 1e10, 1e-10", worst_far);
  check(worst_ncr <= 1.0e-12, "L = 2^(-1/0.55) L_LTE at n_cr", worst_ncr);
  check(arche::hd_cooling_coeff(0.0, 100.0) == 0.0, "L = 0 at n_H = 0", 0.0);
  const double cold = arche::hd_cooling_coeff(1.0e4, 0.1);
  check(std::isfinite(cold) && cold >= 0.0, "finite at T = 0.1 K", cold);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  check(std::isnan(arche::hd_cooling_coeff(1.0e4, nan)) &&
            std::isnan(arche::hd_cooling_coeff(nan, 100.0)) &&
            std::isnan(arche::hd_cooling_coeff(1.0e4, -1.0)),
        "NaN for a NaN T or n_H and for T < 0", 0.0);
  check(arche::hd_cooling_coeff(1.0e4, 0.0) == 0.0, "L = 0 at T = 0", 0.0);
  // The net HD cooling L(T) - L(T_rad) with the same n_H: 0 at T = T_rad, negative
  // (heating) below, positive above (L increases with T on 2.725-1e4 K).
  {
    const double nH = 1.0e5, rho = nH * 1.4 * arche::phys::m_p, Tr = 57.2;
    auto net = [&](double T) {
      return arche::hd_cooling(nH, T, rho, 1.0e-6, 0.0, 0.0) -
             arche::hd_cooling(nH, Tr, rho, 1.0e-6, 0.0, 0.0);
    };
    check(net(Tr) == 0.0 && net(40.0) < 0.0 && net(80.0) > 0.0,
          "net CMB term: 0 at T_rad, < 0 below, > 0 above", net(40.0));
  }
  bool rising = true;
  for (int j = 0; j < 160; ++j) {
    const double T0 = 2.725 * std::pow(10.0, 0.0225 * j), T1 = 2.725 * std::pow(10.0, 0.0225 * (j + 1));
    rising = rising && arche::hd_cooling_coeff(1.0e5, T1) > arche::hd_cooling_coeff(1.0e5, T0);
  }
  check(rising, "L increasing in T on 2.725-1e4 K (n_H = 1e5 cm^-3)", 0.0);
  // The CMB term: at 2.725 K, the LTE value is ~1e-41 erg s^-1 (not the 1e-26 of the
  // old form held at 10^8 cm^-3).
  const double cmb = arche::hd_cooling_coeff(1.0e8, 2.725);
  check(cmb < 1.0e-40, "L(n_H = 1e8, 2.725 K) < 1e-40 erg s^-1", cmb);
}

void check_continuity() {
  std::printf("[d] continuity at the joins\n");
  // f at the join against f one ulp below it: a slope of order 10 gives ~1e-15.
  auto jump = [](double (*f)(double), double T) {
    return rel(f(T), f(std::nextafter(T, 0.0)));
  };
  for (double T : {10.0, 1.0e4})
    check(jump(arche::hd_lte_coeff, T) < 1.0e-13, "L_LTE continuous", jump(arche::hd_lte_coeff, T));
  for (double T : {181.868473812699, 2.0e4})
    check(jump(arche::hd_low_coeff, T) < 1.0e-13, "L_low continuous", jump(arche::hd_low_coeff, T));
  // Below 10 K: L_LTE(10 K) exp[-128.385 (1/T - 1/10)].
  const double r = arche::hd_lte_coeff(5.0) /
                   (arche::hd_lte_coeff(10.0) * std::exp(-128.385 * (0.2 - 0.1)));
  check(rel(r, 1.0) < 1.0e-13, "L_LTE(5 K) = edge value times the J = 1 factor", r);
}

using M = arche::Nakauchi2019;
using Sp = M::Sp;

arche::ChemCell<M> make_cell(double nH, double T, double yH2, double ye) {
  arche::ChemCell<M> c;
  c.state.y.fill(0.0);
  c.state.y[Sp::H2] = yH2;
  c.state.y[Sp::e] = ye;
  c.state.y[Sp::Hp] = ye;
  c.state.y[Sp::HD] = 1.0e-6;
  c.state.y[Sp::D] = 2.527e-5 - 1.0e-6;
  c.state.y[Sp::H] = 1.0 - 2.0 * yH2 - ye - 1.0e-6;
  c.state.y[Sp::He] = 0.081888;
  c.state.nH = nH;
  c.state.T_K = T;
  auto ec = arche::thermo::make_eos_composition<M>(c.state.y, arche::kMassPerHConstant);
  c.state.mu = arche::thermo::mean_molecular_weight(ec);
  c.state.gamma = arche::thermo::adiabatic_index(ec, T);
  return c;
}

void check_wiring(const std::string& prim_h5, const std::string& metal_h5) {
  std::printf("[e] wiring\n");
  check(arche::ChemParams{}.hd_cooling == HdCooling::ncr, "ChemParams{}.hd_cooling == ncr", 0.0);
  const double nH = 1.0e5, T = 40.0;
  for (HdCooling f : {HdCooling::ncr, HdCooling::lipovka2005}) {
    auto c = make_cell(nH, T, 1.0e-3, 1.0e-7);
    arche::ChemParams p{};
    p.T_rad = 57.2;
    p.hd_cooling = f;
    arche::ChemShielding sh{};
    sh.Nc_HD = 1.0e16;
    arche::integ::Radiative r;
    arche::integ::EscOf<M> es{};
    arche::integ::lines_at<M>(c.state.y, nH, T, p, sh, es, r, true);
    const double rho = nH * (p.mass_factor_per_h_nucleus * arche::phys::m_p);
    const double hd = arche::hd_cooling(nH, T, rho, 1.0e-6, sh.Nc_HD, r.tau, f) -
                      arche::hd_cooling(nH, p.T_rad, rho, 1.0e-6, sh.Nc_HD, r.tau, f);
    const double per = arche::hd_cooling(nH, T, rho, 1.0, sh.Nc_HD, r.tau, f) -
                       arche::hd_cooling(nH, p.T_rad, rho, 1.0, sh.Nc_HD, r.tau, f);
    // Relative 1e-12, not bit for bit: inlined into lines_at the polynomials may be
    // contracted to FMA differently (observed 1e-14).
    check(rel(r.HD, hd) <= 1.0e-12 && rel(r.per_HD, per) <= 1.0e-12,
          f == HdCooling::ncr ? "lines_at: r.HD, r.per_HD of ncr"
                              : "lines_at: r.HD, r.per_HD of lipovka2005",
          r.HD);
  }
  auto tbl = arche::make_zero_metal_table(prim_h5);
  double lam[2] = {0.0, 0.0};
  int k = 0;
  for (HdCooling f : {HdCooling::ncr, HdCooling::lipovka2005}) {
    auto c = make_cell(nH, T, 1.0e-3, 1.0e-7);
    arche::ChemParams p{};
    p.T_rad = 57.2;
    p.hd_cooling = f;
    arche::ChemShielding sh{};
    auto r = arche::chem_full_step<M>(c, 1.0e8, p, sh, tbl);
    check(!r.solver_failed, "chem_full_step<Nakauchi2019> succeeds", r.Lambda_HD);
    lam[k++] = r.Lambda_HD;
  }
  check(lam[0] != lam[1], "Lambda_HD differs between the forms (40 K, 1e5 cm^-3)",
        lam[0] / lam[1]);
  {
    auto c = make_cell(nH, T, 1.0e-3, 1.0e-7);
    arche::ChemParams p{};
    p.T_rad = 57.2;
    p.hd_cooling = static_cast<HdCooling>(7);
    arche::ChemShielding sh{};
    bool threw = false;
    try {
      (void)arche::chem_full_step<M>(c, 1.0e2, p, sh, tbl);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "cast value 7 throws std::invalid_argument", 0.0);
  }
  {
    using MG = arche::Nakauchi2021;
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table(metal_h5));
    for (HdCooling f : {HdCooling::ncr, HdCooling::lipovka2005}) {
      auto cell = std::make_unique<arche::ChemCell<MG>>();
      cell->state.y.fill(0.0);
      cell->state.nH = 1.0e11;
      cell->state.T_K = 600.0;
      cell->state.mu = 2.27;
      cell->state.y[MG::Sp::H] = 1.0e-3 - 1.0e-8;
      cell->state.y[MG::Sp::H2] = 0.4995;
      cell->state.y[MG::Sp::Hp] = 1.0e-8;
      cell->state.y[MG::Sp::e] = 1.0e-8;
      cell->state.y[MG::Sp::He] = 0.0833;
      cell->state.y[MG::Sp::HD] = 1.0e-5;
      arche::ChemParams p{};
      p.T_rad = 57.0;
      p.T_gr_K = 50.0;
      p.Z_metal = 1.0e-4;
      p.hd_cooling = f;
      arche::ChemShielding sh{};
      auto r = arche::chem_full_step<MG>(*cell, 1.0e3, p, sh, *mt);
      check(!r.solver_failed, "chem_full_step<Nakauchi2021> succeeds", r.Lambda_HD);
    }
  }
}

void check_reader() {
  std::printf("[f] reader of the collapse applications\n");
  unsetenv("TEST_HD_COOLING");
  check(collapse_driver::hd_cooling_from_env("TEST_HD_COOLING", false) == HdCooling::ncr,
        "unset -> ncr", 0.0);
  setenv("TEST_HD_COOLING", "ncr", 1);
  check(collapse_driver::hd_cooling_from_env("TEST_HD_COOLING", false) == HdCooling::ncr,
        "ncr -> ncr", 0.0);
  setenv("TEST_HD_COOLING", "lipovka2005", 1);
  check(collapse_driver::hd_cooling_from_env("TEST_HD_COOLING", false) ==
            HdCooling::lipovka2005,
        "lipovka2005 -> lipovka2005", 0.0);
}

}  // namespace

int main() {
  try {
    check_old_form();
    check_pieces();
    check_limits();
    check_continuity();
    check_wiring("data/primordial.h5", "data/metal_grain.h5");
    check_reader();
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_fail == 0 ? "PASS" : "FAIL", g_fail,
              g_fail == 1 ? "" : "s");
  return g_fail == 0 ? 0 : 1;
}
