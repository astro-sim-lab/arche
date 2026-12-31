// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// coverage_kink_root.cc — CTest gate for the backward-Euler solves (solve/integrator.h)
// whose root lies just below one monolayer of water ice, closer to the kink of the
// coverage f_ice = min(1, n[H2O(p)] / n_s) than the step kFdYRel of the difference that
// gives the coverage part of the Jacobian (add_coverage_jacobian).
//
// State: one-zone collapse of metal_grain at Z = 1e-2 Z_sun, zeta_0 = 1e-15 s^-1,
// f_ret = 10, n_H = 8.366e4 cm^-3, T = 49.3 K, T_gr = 7.47 K. Cosmic-ray desorption of
// H2O(p) (1.6e-14 s^-1) is balanced by H2(p) + OH(p) -> H2O(p), whose coefficient falls
// by 7 orders of magnitude between the bare and the ice-covered surface, and by adsorption
// of H2O. With u = n[H2O(p)] / n_s - 1, and with T and all other abundances held at this
// state, the rate next to the kink is, to first order below it and to zeroth order above,
//   d(u)/dt = -3.1e-7 u - 5.0e-15 s^-1 (u < 0),   -5.0e-15 s^-1 (0 <= u << 1).
// It is continuous and falls with u, and is zero at u = -1.6e-8. In this local model the
// backward-Euler residual u - u_0 - h du/dt rises with u, so it has one root for every h;
// the root is not the zero of the rate, but tends to it for large h.
//
//   [a] the diagonal element of H2O(p) in the Jacobian is the slope of the rate on the
//       side of the state, for u from -1e-6 to -1e-9 and at 1e-9 and 1e-6: within 1 % of
//       the difference of the rates at two points of that side.
//   [b] coupled_step solves the step in at most 3 Newton iterations and
//       species_at_T (through fixed_T_step) solves it too, for h = 1e7 to 6e9 s.
//   [c] both end states lie below the kink and within kNewtonKappa (weighted RMS)
//       of the coupled solve at tolerances 1e4 times smaller.
//   [d] add_coverage_jacobian alone, for H2O(p), H2(p) and the sum H(c) + D(c), which
//       have one kink each: just below the kink every column is the slope of the lower
//       side, at the kink and just above it (the saturated side) exactly zero. The columns
//       of H(c) and D(c) are equal, also where one of the two is a trace or absent.
//   [e] the same for H(c) + D(c) where one monolayer is less than the smallest step of the
//       difference (kFdYRel * kFdYFloor = 1e-19 per H nucleus), from 0 to the kink.
// With a forward difference across the kink, [a] fails at the tested u of -5e-8, -1e-8
// and -1e-9, and [b] for h = 3e7 to 1.2e8 s. [d] and [e] compare with the coefficients at
// a second point of the same side, computed by base_rates.
//
// Exit 0 when every check passes, 1 otherwise. Reads data/metal_grain.h5
// (METAL_CHEM_TABLE).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>

#include "models/metal_grain/traits.h"
#include "solve/chemistry.h"

#ifndef METAL_CHEM_TABLE
#error "METAL_CHEM_TABLE must name data/metal_grain.h5"
#endif

namespace {

namespace ig = arche::integ;
using Model = arche::Nakauchi2021;
using Sp = Model::Sp;
constexpr int kN = Model::N_sp;
using Abundances = std::array<double, kN>;

int g_fail = 0;
int g_total = 0;

void check(bool ok, const std::string& what) {
  ++g_total;
  if (!ok) {
    ++g_fail;
    std::printf("  FAIL: %s\n", what.c_str());
  }
}

struct Entry {
  Sp sp;
  double y;
};

// Abundances per H nucleus above 1e-22; the others are 0. H2O(p) is set by ice().
constexpr Entry kY[] = {
    {Sp::H, 0.0597273751},
    {Sp::H2, 0.470122571},
    {Sp::e, 1.40359489e-06},
    {Sp::Hp, 1.26612075e-06},
    {Sp::H2p, 5.52834997e-12},
    {Sp::H3p, 2.19591946e-08},
    {Sp::Hm, 2.39765036e-14},
    {Sp::He, 0.0832999202},
    {Sp::Hep, 7.97775239e-08},
    {Sp::HeHp, 2.50201747e-17},
    {Sp::D, 3.45218126e-10},
    {Sp::HD, 2.57996548e-05},
    {Sp::Dp, 2.77090599e-15},
    {Sp::HDp, 1.50447304e-16},
    {Sp::Dm, 1.693205e-22},
    {Sp::C, 5.55137283e-07},
    {Sp::C2, 2.16133807e-13},
    {Sp::CH, 2.67926867e-11},
    {Sp::CH2, 7.17784711e-13},
    {Sp::CH3, 3.29775927e-11},
    {Sp::CH4, 1.97479709e-12},
    {Sp::Cp, 2.66581977e-08},
    {Sp::C2p, 1.49381056e-15},
    {Sp::CHp, 3.94770214e-14},
    {Sp::CH2p, 5.13008165e-14},
    {Sp::CH3p, 2.53034305e-11},
    {Sp::CH4p, 8.32703486e-17},
    {Sp::CH5p, 1.93260638e-13},
    {Sp::O, 1.7577383e-06},
    {Sp::O2, 5.73124013e-09},
    {Sp::OH, 1.89321004e-07},
    {Sp::CO, 1.65601776e-07},
    {Sp::H2O, 1.83915248e-08},
    {Sp::HCO, 5.74143003e-16},
    {Sp::O2H, 8.65960021e-19},
    {Sp::CO2, 1.25577206e-13},
    {Sp::H2CO, 3.42512628e-13},
    {Sp::H2O2, 6.73822653e-19},
    {Sp::Op, 6.5119867e-14},
    {Sp::O2p, 1.50038013e-11},
    {Sp::OHp, 2.81094419e-12},
    {Sp::COp, 2.42379704e-14},
    {Sp::H2Op, 5.82675241e-12},
    {Sp::HCOp, 1.40625531e-11},
    {Sp::O2Hp, 7.66245496e-17},
    {Sp::H3Op, 1.16709536e-09},
    {Sp::H2COp, 6.64266525e-15},
    {Sp::HOCOp, 1.23823961e-15},
    {Sp::H2COHp, 3.38868898e-17},
    {Sp::Li, 4.6211388e-10},
    {Sp::LiH, 2.57534703e-19},
    {Sp::Lip, 2.88611963e-12},
    {Sp::Lim, 1.55635625e-20},
    {Sp::LiHp, 7.52121053e-20},
    {Sp::Mg, 1.17474881e-10},
    {Sp::Mgp, 7.84252512e-09},
    {Sp::Gr, 5.44388244e-13},
    {Sp::Grp, 1.57329878e-15},
    {Sp::Gr2p, 8.23095129e-20},
    {Sp::Grm, 1.93499719e-12},
    {Sp::Gr2m, 1.24505432e-13},
    {Sp::H_p, 1.47318292e-17},
    {Sp::H_c, 2.222222e-08},
    {Sp::H2_p, 2.3991235e-14},
    {Sp::O_p, 4.41328502e-07},
    {Sp::O2_p, 3.326325e-11},
    {Sp::OH_p, 1.07607873e-08},
    {Sp::CO_p, 5.66411903e-09},
    {Sp::CO2_p, 4.40920871e-15},
    {Sp::HO2_p, 3.62007049e-20},
    {Sp::H2O2_p, 7.91034018e-17},
    {Sp::HCO_p, 1.47994823e-14},
    {Sp::H2CO_p, 1.19472735e-14},
    {Sp::C_p, 3.54918378e-11},
    {Sp::CH_p, 4.46656114e-15},
    {Sp::CH2_p, 3.36030225e-16},
    {Sp::CH3_p, 4.05125882e-14},
    {Sp::CH4_p, 6.28682433e-15},
    {Sp::C_s, 1.9368e-06},
    {Sp::O_s, 2.254e-06},
    {Sp::Mg_s, 3.9004e-07},
    {Sp::Na_s, 1.74e-08},
    {Sp::K_s, 1.07e-09},
    {Sp::Gr_v, 1},
};

constexpr double kNH = 83655.764401465276;    // [cm^-3]
constexpr double kT = 49.278679366107;        // [K]
constexpr double kUStart = -4.236425e-8;      // u of the state

Abundances abundances() {
  Abundances y{};
  for (const Entry& e : kY) y[e.sp] = e.y;
  return y;
}

arche::ChemShielding shielding() {  // column densities [cm^-2]
  arche::ChemShielding s{};
  s.zeta = 1.0753326092067643e-15;
  s.Nc_H = 1.71697e21;
  s.Nc_H2 = 1.35117e22;
  s.Nc_HD = 7.41512e17;
  s.Nc_CO = 4.75400e15;
  s.Nc_OH = 5.43563e15;
  s.Nc_H2O = 5.27929e14;
  s.Nc_CII = 7.66159e14;
  s.Nc_CI = 1.59610e16;
  s.Nc_OI = 5.05333e16;
  s.cnt_column = 6.40910e-2;  // [g cm^-2]
  return s;
}

}  // namespace

int main() {
  const arche::MetalGrainTable tbl = arche::make_metal_grain_table(METAL_CHEM_TABLE);
  const arche::ChemShielding s = shielding();
  arche::ChemParams p{};
  p.T_rad = 2.725;
  p.Z_metal = 1.0e-2;
  p.zeta = s.zeta;
  p.T_gr_K = 7.47;  // seed of the grain-temperature solve
  Abundances y = abundances();
  ig::Radiative rad;
  ig::continuum_at<Model>(y, kNH, kT, p, s, rad);
  p.T_gr_K = rad.T_gr;
  const double rho = kNH * p.mass_factor_per_h_nucleus * arche::phys::m_p;
  const double monolayer =
      arche::surface_site_density(
          kNH, arche::grain_cross_section(p.Z_metal, rho, rad.T_gr)) /
      kNH;
  auto ice = [&](double u) { return monolayer * (1.0 + u); };
  y[Sp::H2O_p] = ice(kUStart);
  const ig::Tolerance tol{p.rtol, p.atol, p.rtol_T};
  const ig::Tolerance tight{1.0e-4 * p.rtol, 1.0e-4 * p.atol, 1.0e-4 * p.rtol_T};
  const ig::EscOf<Model> es = arche::ChemCell<Model>{}.es;
  char what[200];

  // [a]
  ig::Context<Model> c;
  check(ig::make_context<Model>(kNH, y, kT, 1.0e7, p, s, tbl, es, nullptr, c, nullptr,
                                true, false),
        "make_context");
  constexpr int kIce = Sp::H2O_p;
  auto rate = [&](double u) {
    Abundances yu = y;
    yu[kIce] = ice(u);
    ig::Eval<Model> ev;
    ig::evaluate<Model>(c, yu, kT, &ev);
    return ev.r[kIce];
  };
  for (const double u : {-1.0e-6, -1.0e-7, -5.0e-8, -1.0e-8, -1.0e-9, 1.0e-9, 1.0e-6}) {
    Abundances yu = y;
    yu[kIce] = ice(u);
    ig::Eval<Model> ev;
    ig::evaluate<Model>(c, yu, kT, &ev);
    ig::ensure_jacobian<Model>(c, yu, kT, ev);
    const double J = ev.J[kIce * kN + kIce];
    const double u1 = u < 0.0 ? -2.0e-6 : 1.0e-3;  // the second point of the side
    const double slope = (rate(u1) - rate(u)) / (ice(u1) - yu[kIce]);
    std::snprintf(what, sizeof what,
                  "[a] u = %+.0e: Jacobian %.4e s^-1, slope on its side %.4e s^-1", u, J,
                  slope);
    check(std::abs(J - slope) <= 0.01 * std::abs(slope), what);
  }

  // [b], [c]
  int solved = 0, steps = 0;
  for (const double h : {1.0e7, 3.0e7, 6.0e7, 1.2e8, 2.4e8, 6.0e8, 2.0e9, 6.0e9}) {
    ++steps;
    const auto a = ig::coupled_step<Model>(kNH, y, kT, h, p, s, es, tbl, tol);
    const auto f = ig::fixed_T_step<Model>(kNH, y, kT, h, p, s, es, tbl, tol);
    const auto z = ig::coupled_step<Model>(kNH, y, kT, h, p, s, es, tbl, tight);
    solved += int(a.ok && f.ok);
    std::snprintf(what, sizeof what,
                  "[b] h = %.1e s: coupled_step ok %d (%d iterations), fixed_T_step ok %d",
                  h, int(a.ok), a.newton, int(f.ok));
    check(a.ok && a.newton <= 3 && f.ok, what);
    if (!(a.ok && f.ok && z.ok)) {
      check(false, "[c] a solve failed");
      continue;
    }
    const double wa = ig::weighted_rms<kN>(a.y, a.T, z.y, z.T, tol);
    const double wf = ig::weighted_rms<kN>(f.y, f.T, z.y, z.T, tol);
    std::snprintf(what, sizeof what,
                  "[c] h = %.1e s: distance to the tight solve %.2e, %.2e; u = %+.3e, "
                  "%+.3e",
                  h, wa, wf, a.y[kIce] / monolayer - 1.0, f.y[kIce] / monolayer - 1.0);
    check(wa <= ig::kNewtonKappa && wf <= ig::kNewtonKappa && a.y[kIce] < monolayer &&
              f.y[kIce] < monolayer,
          what);
  }

  // [d], [e]: the columns of add_coverage_jacobian at yq against the slope of the
  // coefficients' part of the rates between yq and yq with species j moved to q2.
  using Matrix = std::array<double, kN * kN>;
  using Rates = std::array<double, 2 * Model::N_react>;
  auto coverage_columns = [](const ig::Context<Model>& cx, const Abundances& yq,
                             const ig::Radiative& rd) {
    Rates k{};
    ig::base_rates<Model>(cx, yq, kT, rd, k);
    Matrix J{};
    ig::add_coverage_jacobian<Model>(cx, yq, kT, rd.T_gr, k, J);
    return J;
  };
  // Largest difference between column j of J and that slope, relative to the largest slope
  auto column_error = [](const ig::Context<Model>& cx, const Abundances& yq,
                         const ig::Radiative& rd, const Matrix& J, int j, double q2) {
    Abundances y2 = yq, r1{}, r2{};
    y2[j] = q2;
    Rates k1{}, k2{}, var{};
    ig::base_rates<Model>(cx, yq, kT, rd, k1);
    ig::base_rates<Model>(cx, y2, kT, rd, k2);
    arche::compute_rhs<Model>(k1, cx.nH, yq, *cx.tbl, r1, var);
    arche::compute_rhs<Model>(k2, cx.nH, yq, *cx.tbl, r2, var);
    double diff = 0.0, scale = 0.0;
    for (int i = 0; i < kN; ++i) {
      const double slope = (r2[i] - r1[i]) / (q2 - yq[j]);
      diff = std::max(diff, std::abs(J[i * kN + j] - slope));
      scale = std::max(scale, std::abs(slope));
    }
    return scale > 0.0 ? diff / scale : 1.0;
  };
  auto columns_differ = [](const Matrix& J, int j1, int j2) {
    for (int i = 0; i < kN; ++i)
      if (J[i * kN + j1] != J[i * kN + j2]) return true;
    return false;
  };
  auto column_is_zero = [](const Matrix& J, int j) {
    for (int i = 0; i < kN; ++i)
      if (J[i * kN + j] != 0.0) return false;
    return true;
  };
  // [d] all three abundances the same distance from their kinks
  double at_kink = monolayer;  // the smallest abundance on the saturated side
  const double n_s = ig::monolayer_density<Model>(c, rad.T_gr);
  while (at_kink * kNH < n_s) at_kink = std::nextafter(at_kink, 1.0);
  while (std::nextafter(at_kink, 0.0) * kNH >= n_s)
    at_kink = std::nextafter(at_kink, 0.0);
  const double just_below = std::nextafter(at_kink, 0.0);
  for (const double q : {monolayer - 5.0e-20, ice(-1.0e-9), just_below}) {
    for (const double d_c : {0.0, 1.0e-25, 1.0e-10}) {
      Abundances yq = y;
      yq[Sp::H2O_p] = yq[Sp::H2_p] = q;
      yq[Sp::D_c] = d_c;
      yq[Sp::H_c] = q - d_c;
      const Matrix J = coverage_columns(c, yq, rad);
      const double e1 = column_error(c, yq, rad, J, Sp::H2O_p, ice(-1.0e-6));
      const double e2 = column_error(c, yq, rad, J, Sp::H2_p, ice(-1.0e-6));
      const double e3 = column_error(c, yq, rad, J, Sp::H_c, 0.5 * monolayer);
      std::snprintf(what, sizeof what,
                    "[d] u = %+.1e, D(c) = %.0e: relative errors H2O(p) %.1e, H2(p) "
                    "%.1e, H(c) %.1e",
                    q / monolayer - 1.0, d_c, e1, e2, e3);
      check(ig::coverage_side<Model>(c, yq, rad.T_gr) == 7u && e1 <= 0.01 &&
                e2 <= 0.01 && e3 <= 0.01,
            what);
      check(!columns_differ(J, Sp::H_c, Sp::D_c), "[d] columns of H(c) and D(c) differ");
    }
  }
  for (const double q : {at_kink, ice(1.0e-9)}) {
    Abundances yq = y;
    yq[Sp::H2O_p] = yq[Sp::H2_p] = yq[Sp::H_c] = q;
    const Matrix J = coverage_columns(c, yq, rad);
    std::snprintf(what, sizeof what, "[d] u = %+.1e: a column is not zero",
                  q / monolayer - 1.0);
    check(ig::coverage_side<Model>(c, yq, rad.T_gr) == 0u &&
              column_is_zero(J, Sp::H2O_p) && column_is_zero(J, Sp::H2_p) &&
              column_is_zero(J, Sp::H_c) && column_is_zero(J, Sp::D_c),
          what);
  }

  // [e]
  arche::ChemParams p_low = p;
  p_low.Z_metal = 2.0e-14;
  ig::Context<Model> c_low;
  check(ig::make_context<Model>(kNH, y, kT, 1.0e7, p_low, s, tbl, es, nullptr, c_low,
                                nullptr, true, false),
        "make_context, Z = 2e-14");
  const double low = ig::monolayer_density<Model>(c_low, rad.T_gr) / kNH;
  check(low > 0.0 && low < ig::kFdYRel * ig::kFdYFloor, "[e] monolayer < smallest step");
  for (const double f : {0.0, 1.0e-20, 0.3, 0.5, 0.7, 1.0 - 1.0e-9}) {
    Abundances yq = y;
    yq[Sp::H_c] = f * low;
    yq[Sp::D_c] = 0.0;
    const Matrix J = coverage_columns(c_low, yq, rad);
    const double q2 = f < 0.5 ? 0.9 * low : 0.1 * low;
    const double e = column_error(c_low, yq, rad, J, Sp::H_c, q2);
    std::snprintf(what, sizeof what, "[e] coverage %.1e: relative error %.1e", f, e);
    check(e <= 0.01, what);
    check(!columns_differ(J, Sp::H_c, Sp::D_c), "[e] columns of H(c) and D(c) differ");
  }
  std::printf("coverage_kink_root: %d of %d steps solved\n", solved, steps);
  std::printf("coverage_kink_root: %d/%d checks passed\n", g_total - g_fail, g_total);
  return g_fail == 0 ? 0 : 1;
}
