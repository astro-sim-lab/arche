// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// surface_site_count.cc — the adsorption-site density of the grain-surface network
// (surface_site_density, grain_coef_rates in
// models/metal_grain/reaction_metal_grain_surface.h).
//
//   [a] cold solar grains (Z = 1, V = V_0): n_s = 4e-5 nH / 9 bit for bit.
//   [b] n_s = 4 alpha_MRN nH / d_pp^2 (d_pp = 3e-8 cm), so n_s is proportional to Z
//       and to the evaporation factor V / V_0.
//   [c] the sites use the adsorption cross-section: H(g) + H(p) -> H2 (kgr[124] =
//       kgr[0] / n_s), whose rate per site does not depend on the amount of dust,
//       gives the same nH kgr[124] at Z = 1 and 1e-3 and at V / V_0 = 1 and < 1.
//   [d] metallicity r times smaller with the surface abundances r times smaller (the
//       same coverages): adsorption and the simple formulae scale with r, the
//       coefficients divided by n_s with 1 / r, and the others are unchanged.
//   [e] no sites (Z = 0, or evaporated grains): every coefficient is 0.
//   [f] chemisorption into empty sites, kgr[1], kgr[116] and kgr[119], carries
//       1 - f_chem for f_chem <= 1 and 0 for f_chem > 1; every coefficient is finite
//       and nonnegative at f_chem = 2.
//   [g] invalid nH or Z is rejected with std::invalid_argument.
//
// Exit 0 when every check passes, 1 otherwise.

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

#include "models/metal_grain/reaction_metal_grain_surface.h"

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

using Rates = std::array<double, 151>;

constexpr double kMH = 1.3332;  // m_H / m_p
constexpr double kT = 100.0;    // gas temperature [K]
// Surface abundances per H nucleus: H2(p), H2O(p) and H(c) + D(c), each well below
// a monolayer of solar cold grains (4.4e-6).
constexpr double kJH2 = 2.0e-7, kJH2O = 3.0e-7, kJtot = 1.0e-7;

double rho_of(double nH) { return nH * kMH * arche::phys::m_p; }

double volume_ratio(double nH, double T_gr) {
  return arche::detail::vol_gr(rho_of(nH), T_gr) /
         arche::detail::vol_gr(rho_of(nH), 2.725);
}

Rates rates(double nH, double Z, double T_gr, double JH2, double JH2O, double Jtot) {
  Rates k;
  k.fill(std::numeric_limits<double>::quiet_NaN());
  arche::grain_coef_rates(nH, kT, T_gr, Z, JH2, JH2O, Jtot, 1.0e-17, 70.0, kMH, k);
  return k;
}

bool near(double a, double b, double rel) {
  return b == 0.0 ? a == 0.0 : std::abs(a / b - 1.0) <= rel;
}

}  // namespace

int main() {
  using arche::surface_site_density;
  constexpr double nH = 1.23456789e10;  // [cm^-3]
  constexpr double cold = 10.0, warm = 200.0, evaporated = 1.0e4;  // T_gr [K]
  constexpr double eps = std::numeric_limits<double>::epsilon();
  const double vwarm = volume_ratio(nH, warm);
  char buf[300];

  // [a]
  check(volume_ratio(nH, cold) == 1.0, "[a] no evaporation at 10 K");
  check(surface_site_density(nH, 1.0e-21) == 4.0e-5 * nH / 9.0,
        "[a] n_s = 4e-5 nH / 9 bit for bit at alpha_MRN = 1e-21 cm^2");

  // [b]
  constexpr double dpp = 3.0e-8;  // [cm]
  constexpr double Z = 1.0e-3;
  for (const double alpha : {1.0e-21, 1.0e-21 * Z, 1.0e-21 * Z * vwarm}) {
    const double ns = surface_site_density(nH, alpha);
    std::snprintf(buf, sizeof buf,
                  "[b] n_s = %.6e cm^-3 = 4 alpha nH / d_pp^2 at alpha = %.6e cm^2", ns,
                  alpha);
    check(near(ns, 4.0 * alpha * nH / (dpp * dpp), 8.0 * eps), buf);
  }
  check(vwarm > 0.0 && vwarm < 1.0, "[b] grains partly evaporated at 200 K");

  // [c] nH kgr[124] at (Z, V / V_0) = (1, 1), (1e-3, 1) and, at the same grain
  // temperature T_gr = 150 K, (1, < 1) at a density whose ice evaporates below 150 K.
  {
    constexpr double Tgr = 150.0, n_lo = 1.0e4, n_hi = 1.0e14;
    const double v_lo = volume_ratio(n_lo, Tgr), v_hi = volume_ratio(n_hi, Tgr);
    const double ref = n_hi * rates(n_hi, 1.0, Tgr, 0, 0, 0)[124];
    const double lowZ = n_hi * rates(n_hi, Z, Tgr, 0, 0, 0)[124];
    const double evap = n_lo * rates(n_lo, 1.0, Tgr, 0, 0, 0)[124];
    std::snprintf(buf, sizeof buf,
                  "[c] nH kgr[124] independent of Z and V/V_0 (V/V_0 = %.4f, %.4f; "
                  "%.6e, %.6e, %.6e)",
                  v_hi, v_lo, ref, lowZ, evap);
    check(ref > 0.0 && v_hi > 0.99 && v_lo < 0.8 && near(lowZ, ref, 16.0 * eps) &&
              near(evap, ref, 16.0 * eps),
          buf);
  }

  // [d]
  {
    constexpr double r = 1.0e-3;
    const Rates a = rates(nH, 1.0, warm, kJH2, kJH2O, kJtot);
    const Rates b = rates(nH, r, warm, r * kJH2, r * kJH2O, r * kJtot);
    int bad = -1;
    for (int i = 0; i < 151 && bad < 0; ++i) {
      double scale = 1.0;
      if (i <= 20 || i == 127 || i == 128) scale = r;  // proportional to alpha_MRN
      if ((42 <= i && i <= 115) || i == 118 || i == 122 || i == 123)
        scale = 1.0 / r;  // divided by n_s
      if (!(a[i] >= 0.0) || !near(b[i], a[i] * scale, 1.0e-12)) bad = i;
    }
    std::snprintf(buf, sizeof buf,
                  "[d] coefficients scale with Z as alpha_MRN, 1 / n_s or not at all "
                  "(first mismatch: %d)",
                  bad);
    check(bad < 0, buf);
  }

  // [e]
  check(arche::detail::vol_gr(rho_of(nH), evaporated) == 0.0,
        "[e] grains fully evaporated at 1e4 K");
  for (const Rates& k : {rates(nH, 0.0, cold, kJH2, kJH2O, kJtot),
                         rates(nH, 1.0, evaporated, kJH2, kJH2O, kJtot)}) {
    bool zero = true;
    for (double v : k) zero = zero && v == 0.0;
    check(zero, "[e] every coefficient is 0 without sites");
  }

  // [f] f_chem = Jtot nH / n_s at Z = 1e-3, T_gr = 200 K.
  {
    const double ns_per_H = surface_site_density(nH, 1.0e-21 * Z * vwarm) / nH;
    const Rates empty = rates(nH, Z, warm, kJH2 * Z, kJH2O * Z, 0.0);
    const Rates half = rates(nH, Z, warm, kJH2 * Z, kJH2O * Z, 0.5 * ns_per_H);
    const Rates over = rates(nH, Z, warm, kJH2 * Z, kJH2O * Z, 2.0 * ns_per_H);
    for (const int i : {1, 116, 119}) {
      std::snprintf(buf, sizeof buf,
                    "[f] kgr[%d]: %.6e at f_chem = 0, %.6e at 0.5, %.6e at 2", i,
                    empty[i], half[i], over[i]);
      check(empty[i] > 0.0 && near(half[i], 0.5 * empty[i], 8.0 * eps) &&
                over[i] == 0.0,
            buf);
    }
    bool nonneg = true;
    for (double v : over) nonneg = nonneg && std::isfinite(v) && v >= 0.0;
    check(nonneg, "[f] every coefficient finite and nonnegative at f_chem = 2");
  }

  // [g]
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const auto rejects = [&](double n, double metallicity) {
    try {
      rates(n, metallicity, cold, kJH2, kJH2O, kJtot);
    } catch (const std::invalid_argument&) {
      return true;
    }
    return false;
  };
  for (const double n : {0.0, -nH, nan, inf}) {
    std::snprintf(buf, sizeof buf, "[g] nH = %g rejected", n);
    check(rejects(n, 1.0), buf);
  }
  for (const double z : {-Z, nan, inf}) {
    std::snprintf(buf, sizeof buf, "[g] Z = %g rejected", z);
    check(rejects(nH, z), buf);
  }

  std::printf("surface_site_count: %d/%d checks passed\n", g_total - g_fail, g_total);
  return g_fail == 0 ? 0 : 1;
}
