// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// mass_per_h_kernel.cc — internal checks of the mass per H nucleus m_H
// (ChemParams::mass_factor_per_h_nucleus, core/state.h) at the kernel parts the
// one-step checks of mass_per_h.cc cannot reach: the parts that act only where
// the gas is optically thick, only in the Jacobian, or only near the grain
// sublimation temperatures.  Uses the internal headers (solve/chemistry.h and
// what it includes), so it is tied to their signatures.
//
// m1 = 1.5 below is a test value of m_H / m_p far from the constant
// m0 = kMassPerHConstant = 1.3332, so that a part left at m0 shows.
//
// Checks:
//   K1 rate kernel (every model): compute_base_rates at n_H = 1e14 cm^-3,
//      T = 4000 K, fixed mu, reads rho = n_H m_H (Jeans length, opacity and
//      continuum depth of the reverse photo rates, on the column rho lambda_J / 2):
//      some coefficient changes by more than 1e-6 relative between m0 and m1.  Z_metal = 0, so that the
//      grain-surface rates (K3) stay out.
//   K2 integrator mean molecular weight (every model): integ::base_rates gives,
//      to 1e-12, compute_base_rates with mu = m1 / (particle sum) of y, and
//      not the coefficients of mu = m0 / (particle sum).  The two paths build
//      mu in different orders: g++ 11.4 differs by 2.8e-14 (clang by 0); the
//      bound leaves room for other compilers; mu enters through the Jeans length of the
//      H level populations, and the sensitivity is at least 2e-3.
//   K3 dust per H nucleus (metal models): Z_metal fixes the dust per H nucleus,
//      so it does not depend on m_H (m1 = 1 + 4 * 0.0789 here).
//      dust_per_gram_factor(kMassPerHConstant) is exactly 1.0, which keeps the
//      MassPerH::Constant results bit-identical.
//      (a) The grain-surface cross section per H nucleus (kgr[0] of
//      grain_coef_rates) is the same for m0 and m1 at T_gr = 20 K (1e-14); at
//      the T_gr where vol_gr depends most on rho (n_H = 1e12 cm^-3; below
//      rho = 1e-18 g cm^-3 the sublimation temperatures do not depend on rho)
//      the ratio is that of vol_gr(rho, T_gr) / vol_gr(rho, 2.725) at
//      rho = n_H m1 m_p and n_H m0 m_p (1e-14).
//      (b) The grain opacity per gram, k_gr of cnt_cool_metal and
//      cnt_cool_metal_consistent_solve, is Z kp_gr(rho, T_gr) m0 / m_H at the
//      T_gr each returns (1e-14).  Per H nucleus (k_gr m_H) the lagged
//      function gives the same value for m0 and m1; the consistent one does
//      not (1e-5 relative): its fixed column mass (1e-3 g cm^-2) holds fewer H
//      nuclei for the larger m_H, so tau and T_gr differ.
//      (c) grtemp_consistent at n_H = 1e4 cm^-3 (rho below the sublimation
//      dependence), no gas opacity and the same column of H nuclei
//      (column = N_H m_H m_p) gives the same T_gr (1e-11) and tau_cnt (3e-11)
//      for m0 and m1.  The Illinois iteration stops at a bracket width of
//      1e-12 relative, so a change in the iteration count moves T_gr by up to
//      that; tau follows T_gr through kp_gr (d ln tau / d ln T_gr about 2 at
//      these T_gr).  The sensitivity (a part left per gram) is 1e-2.
//   K4 grain release (metal models): plan_grain_release depends on (n_H, m_H)
//      only through rho, so (n_H, m1) and (n_H m1 / m0, m0) give the same plan
//      (1e-12), at the T_gr where (n_H, m0) and (n_H, m1) differ most.
//   K5 energy residual (every model): at the start state of a context with
//      h = 1e-20 s, the residual's energy row (evaluate, F[N]) and the
//      Jacobian's energy row (energy_row) are below 1e-14: the start energy e0
//      and the energy of both rows use the same m_H (a row left at the
//      constant gives m0 / m1 - 1 = -0.11).
//   K6 HD line slope (every model): lines_at(slopes = true) gives per_HD =
//      hd_cooling at rho = n_H m1 m_p (1e-13), and not the one at m0.
//   K7 grain temperature (metal models): grtemp_consistent with the same
//      column of H nuclei and the same gas depth for m0 and m1, at the T_gas
//      where the sublimation makes the grain opacity depend on rho, gives a
//      T_gr that changes between m0 and m1 (more than 1e-9 relative): the
//      tables are read at rho = n_H m_H.
//   K8 rate-kernel dust depth (Nakauchi2021): the photo reverse rates of
//      compute_base_rates at n_H = 1e6 .. 1e12 cm^-3, T = 4000 K,
//      T_gr = 20 K change between Z = 0 and Z = 1e-3 by
//      esc(tau_gas + tau_dust) / esc(tau_gas), with
//      tau_dust = Z kp_gr(rho, T_gr) (m0 / m_H) x the column rho lambda_J / 2, for m0 and m1
//      (1e-12).  With METAL_PHOTO_REVERSE_FIELD's tgas (set here; the default
//      is mix).
//
// Usage:  mass_per_h_kernel [primordial.h5] [metal_grain.h5]
// Exit status 0 on success, 1 on a failure.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <type_traits>

#include "../half_jeans_column.h"
#include "solve/chemistry.h"

namespace {

using namespace arche;

constexpr double kM1 = 1.5;  // test m_H / m_p (K1, K2, K5, K6)

int g_failures = 0;

void fail(const std::string& what) {
  std::fprintf(stderr, "mass_per_h_kernel: FAIL: %s\n", what.c_str());
  ++g_failures;
}

double rel(double a, double b) {
  const double s = std::max(std::abs(a), std::abs(b));
  return s > 0.0 ? std::abs(a - b) / s : 0.0;
}

template <std::size_t N>
double max_rel(const std::array<double, N>& a, const std::array<double, N>& b) {
  double d = 0.0;
  for (std::size_t i = 0; i < N; ++i) d = std::max(d, rel(a[i], b[i]));
  return d;
}

// A neutral molecular composition with He/H = 0.0789 and, for the grain models,
// C/O in the gas and the dust and neutral grains.
template <class Model>
std::array<double, Model::N_sp> composition_y() {
  using Sp = typename Model::Sp;
  std::array<double, Model::N_sp> y{};
  y[Sp::H2] = 0.3;
  y[Sp::Hp] = 1.0e-6;
  y[Sp::e] = 1.0e-6;
  y[Sp::He] = 0.0789;
  y[Sp::H] = 1.0 - 0.6 - 1.0e-6;
  if constexpr (Model::has_grain) {
    y[Sp::C] = 1.0e-7;
    y[Sp::O] = 2.0e-7;
    y[Sp::C_s] = 1.5e-7;
    y[Sp::O_s] = 2.5e-7;
    y[Sp::Mg_s] = 3.0e-8;
    y[Sp::Gr] = 1.0e-12;
    y[Sp::Gr_v] = 1.0;
  }
  return y;
}

template <class Model>
ChemParams params_with(double m) {
  ChemParams p;
  p.T_rad = 2.725;
  p.T_gr_K = Model::has_grain ? 20.0 : 0.0;
  p.Z_metal = 0.0;
  p.mass_factor_per_h_nucleus = m;
  // The LTE table's photon factor: K2 compares base_rates (which copies Hm, Hp into
  // the parameters) with the kernel called here without them (abundances_tau reads
  // them).
  p.cont_emission = ContEmission::lte_table;
  return p;
}

template <class Model, class Table>
void check_rates(const char* nm, const Table& tbl) {
  using Sp = typename Model::Sp;
  constexpr int NR = 2 * Model::N_react;
  const auto y = composition_y<Model>();
  const double nH = 1.0e14, T = 4000.0;
  // K1
  {
    std::array<double, NR> k0{}, k1{};
    ChemParams p0 = params_with<Model>(kMassPerHConstant);
    p0.electron_fraction = y[Sp::e];
    p0.H = y[Sp::H];
    p0.H2 = 2.0 * y[Sp::H2];
    p0.He = y[Sp::He];
    ChemParams p1 = p0;
    p1.mass_factor_per_h_nucleus = kM1;
    compute_base_rates<Model>(nH, T, 1.2, p0, tbl, k0,
                              half_jeans_column(nH, T, 1.2, kMassPerHConstant));
    compute_base_rates<Model>(nH, T, 1.2, p1, tbl, k1, half_jeans_column(nH, T, 1.2, kM1));
    const double d = max_rel(k0, k1);
    std::printf("[%-20s] K1 rate kernel: max rel dk(m0 -> m1) = %.3e\n", nm, d);
    if (!(d > 1.0e-6)) fail(std::string(nm) + ": K1 rates do not read m_H");
  }
  // K2
  {
    const ChemParams p = params_with<Model>(kM1);
    integ::Context<Model> c;
    ChemShielding sh;
    sh.cnt_column = half_jeans_column(nH, T, 1.2, kM1);
    c.nH = nH;
    c.p = &p;
    c.shield = &sh;
    c.tbl = &tbl;
    std::array<double, NR> kb{}, k1{}, k0{};
    integ::Radiative rad;
    rad.T_gr = p.T_gr_K;
    integ::base_rates<Model>(c, y, T, rad, kb);
    ChemParams pl = p;
    pl.electron_fraction = y[Sp::e];
    pl.H = y[Sp::H];
    pl.H2 = 2.0 * y[Sp::H2];
    pl.He = y[Sp::He];
    if constexpr (Model::has_uv_shield) {
      pl.J_H2 = y[Sp::H2_p];
      pl.J_H2O = y[Sp::H2O_p];
      pl.J_tot = y[Sp::H_c] + y[Sp::D_c];
    }
    const double mu1 = thermo::mean_molecular_weight(
        thermo::make_eos_composition<Model>(y, kM1));
    const double mu0 = thermo::mean_molecular_weight(
        thermo::make_eos_composition<Model>(y, kMassPerHConstant));
    compute_base_rates<Model>(nH, T, mu1, pl, tbl, k1, sh.cnt_column);
    compute_base_rates<Model>(nH, T, mu0, pl, tbl, k0, sh.cnt_column);
    const double d1 = max_rel(kb, k1), d0 = max_rel(kb, k0);
    std::printf("[%-20s] K2 base_rates mu: vs mu(m1) %.3e, vs mu(m0) %.3e\n",
                nm, d1, d0);
    if (!(d1 <= 1.0e-12))
      fail(std::string(nm) + ": K2 base_rates mu is not m_H's");
    if (!(d0 > 1.0e-6)) fail(std::string(nm) + ": K2 not sensitive to mu");
  }
  // K8
  if constexpr (std::is_same_v<Model, Nakauchi2021>) {
    // The reverse rates whose product is a photon carry the continuum escape
    // factor of tau_cnt = (kap + k_gr) rho lambda_J / 2.  Their ratio between
    // Z = 1e-3 and Z = 0 is esc(tau_gas + tau_dust) / esc(tau_gas), with the
    // dust per H nucleus fixed by Z: k_gr = Z kp_gr(rho, T_gr) m0 / m_H.
    constexpr double pi = phys::pi, k_B = phys::k_B, G = phys::G;
    constexpr double m_p = phys::m_p;
    const double mu = 1.2, Z = 1.0e-3;
    auto esc = [](double tau) {
      return tau <= 1.0e-3 ? tau - 0.5 * tau * tau : 1.0 - std::exp(-tau);
    };
    double worst = 0.0, sens = 0.0;
    int n_photo = 0;
    // n_H from optically thin to thick dust; the largest sensitivity counts.
    for (const double nH8 : {1.0e6, 1.0e8, 1.0e10, 1.0e12}) {
      for (const double m : {kMassPerHConstant, kM1}) {
        const double nH = nH8;  // in place of the n_H of K1 and K2
        ChemParams pz = params_with<Model>(m);
        // The expected ratio is that of the field tgas (the default before
        // mix); mix also weights the field by T_gr.
        pz.photo_reverse_field = PhotoReverseField::Tgas;
        pz.electron_fraction = y[Sp::e];
        pz.H = y[Sp::H];
        pz.H2 = 2.0 * y[Sp::H2];
        pz.He = y[Sp::He];
        ChemParams pd = pz;
        pd.Z_metal = Z;
        std::array<double, NR> kz{}, kd{};
        compute_base_rates<Model>(nH, T, mu, pz, tbl, kz, half_jeans_column(nH, T, mu, m));
        compute_base_rates<Model>(nH, T, mu, pd, tbl, kd, half_jeans_column(nH, T, mu, m));
        const double rho = nH * m * m_p;
        const double lJ = std::sqrt(pi * k_B * T / (G * mu * m_p * rho));
        const double t_gas = detail::eval_opacity(T, rho) * rho * (0.5 * lJ);
        const double t_dust = Z * detail::kp_gr(rho, pd.T_gr_K) *
                              (kMassPerHConstant / m) * rho * (0.5 * lJ);
        const double expect = esc(t_gas + t_dust) / esc(t_gas);
        // the same ratio with the dust left per gram of the reference gas
        const double other =
            esc(t_gas + t_dust * m / kMassPerHConstant) / esc(t_gas);
        sens = std::max(sens, rel(expect, other));
        n_photo = 0;
        for (int ire = 0; ire < metal_grain::loop::n_std; ++ire) {
          const auto& rx = tbl.reactions[ire];
          if (rx.products[2] != Table::IDX_PHOTON) continue;
          const int n = rx.num - 1 + Model::N_react;
          if (!(kz[n] > 0.0) || !std::isfinite(kd[n])) continue;
          ++n_photo;
          worst = std::max(worst, rel(kd[n] / kz[n], expect));
        }
      }
    }
    std::printf("[%-20s] K8 photo reverse rates (%d): max rel d(ratio) %.3e, "
                "per-gram dust would give %.3e\n",
                nm, n_photo, worst, sens);
    if (!(n_photo > 0)) fail(std::string(nm) + ": K8 no photo reverse rate");
    if (!(sens > 1.0e-6))
      fail(std::string(nm) + ": K8 not sensitive to the dust");
    if (!(worst <= 1.0e-12))
      fail(std::string(nm) + ": K8 rate-kernel dust depth is not per H");
  }
}

template <class Model, class Table>
void check_energy_rows(const char* nm, const Table& tbl) {
  using Sp = typename Model::Sp;
  const auto y = composition_y<Model>();
  const double nH = 1.0e4, T = 300.0;
  const ChemParams p = params_with<Model>(kM1);
  ChemShielding sh;
  integ::EscOf<Model> es0{};
  // K5
  {
    integ::Context<Model> c;
    if (!integ::make_context<Model>(nH, y, T, 1.0e-20, p, sh, tbl, es0, nullptr,
                                    c)) {
      fail(std::string(nm) + ": K5 make_context failed");
      return;
    }
    integ::Eval<Model> ev;
    integ::evaluate<Model>(c, y, T, &ev);
    integ::RowTerms tt;
    tt.cool = chemistry_cooling_terms(nH, T, p.h2heat_ncr, &p.h2heat_cascade);
    const double row = integ::energy_row<Model>(c, y, T, ev, tt, false);
    std::printf("[%-20s] K5 energy rows at the start, h = 1e-20 s: F[N] = %.3e, "
                "energy_row = %.3e\n",
                nm, ev.F[Model::N_sp], row);
    if (!(std::abs(ev.F[Model::N_sp]) <= 1.0e-14))
      fail(std::string(nm) + ": K5 residual energy row != 0 at the start");
    if (!(std::abs(row) <= 1.0e-14))
      fail(std::string(nm) + ": K5 Jacobian energy row != 0 at the start");
  }
  // K6
  {
    std::array<double, Model::N_sp> yh = y;
    yh[Sp::HD] = 1.0e-6;
    const double nH6 = 1.0e8, T6 = 200.0;
    integ::Radiative r;
    integ::continuum_at<Model>(nH6, T6, p, sh, r);
    integ::EscOf<Model> es = es0;
    integ::lines_at<Model>(yh, nH6, T6, p, sh, es, r, true);
    auto slope = [&](double m) {
      const double rho = nH6 * (m * phys::m_p);
      return hd_cooling(nH6, T6, rho, 1.0, sh.Nc_HD, r.tau) -
             hd_cooling(nH6, p.T_rad, rho, 1.0, sh.Nc_HD, r.tau);
    };
    const double s1 = slope(kM1), s0 = slope(kMassPerHConstant);
    std::printf("[%-20s] K6 per_HD: vs m1 %.3e, vs m0 %.3e\n", nm,
                rel(r.per_HD, s1), rel(r.per_HD, s0));
    if (!(rel(r.per_HD, s1) <= 1.0e-13))
      fail(std::string(nm) + ": K6 per_HD is not m_H's");
    if (!(rel(s1, s0) > 1.0e-6)) fail(std::string(nm) + ": K6 not sensitive");
  }
}

// Grain checks K3, K4, K7 (Model: a grain model).
template <class Model>
void check_grains(const char* nm) {
  constexpr double m_p = phys::m_p;
  const double m0 = kMassPerHConstant;
  // K3
  {
    if (!(dust_per_gram_factor(m0) == 1.0))
      fail(std::string(nm) + ": K3 dust_per_gram_factor(m0) is not exactly 1");
    const double mc = 1.0 + 4.0 * 0.0789;
    const double nH = 1.0e4, T = 100.0, Z = 1.0e-3;
    // (a) grain-surface cross section per H nucleus
    auto all = [](int) { return true; };
    auto alpha_at = [&](double n, double m, double T_gr) {
      std::array<double, 151> kgr{};
      grain_coef_rates(n, T, T_gr, Z, 0.0, 0.0, 0.0, 0.0, 70.0, m, kgr, all);
      return kgr[0];
    };
    const double ra = alpha_at(nH, mc, 20.0) / alpha_at(nH, m0, 20.0);
    std::printf("[%-20s] K3a surface per H, m_c / m0 = %.10f: ratio %.16f\n",
                nm, mc / m0, ra);
    if (!(rel(ra, 1.0) <= 1.0e-14))
      fail(std::string(nm) + ": K3a surface dust per H nucleus reads m_H");
    const double nHs = 1.0e12;
    auto vol_rel = [&](double m, double T_gr) {
      const double rho = nHs * m * m_p;
      return detail::vol_gr(rho, T_gr) / detail::vol_gr(rho, 2.725);
    };
    double T_s = 0.0, worst = 0.0;
    for (int i = 0; i <= 2000; ++i) {
      const double Tg = 30.0 + i;  // 30 .. 2030 K
      const double a = vol_rel(mc, Tg), b = vol_rel(m0, Tg);
      if (a > 1.0e-6 && b > 1.0e-6 && rel(a, b) > worst) {
        worst = rel(a, b);
        T_s = Tg;
      }
    }
    const double expect = vol_rel(mc, T_s) / vol_rel(m0, T_s);
    const double got = alpha_at(nHs, mc, T_s) / alpha_at(nHs, m0, T_s);
    std::printf("[%-20s] K3a at T_gr = %.0f K (vol_gr depends on rho by %.3e): "
                "surface ratio %.10f, expected %.10f\n",
                nm, T_s, worst, got, expect);
    if (!(worst > 1.0e-6))
      fail(std::string(nm) + ": K3a no rho-sensitive T_gr");
    if (!(rel(got, expect) <= 1.0e-14))
      fail(std::string(nm) + ": K3a surface rates do not read rho = n_H m_H");
    // (b) grain opacity per gram of gas of the two continuum functions
    double kpH[2][2] = {};  // [function][m0, mc]: k_gr m_H, per H nucleus / m_p
    const double ms[2] = {m0, mc};
    for (int j = 0; j < 2; ++j) {
      const double m = ms[j], rho = nH * m * m_p;
      double T_gr = 20.0, k_gr = 0.0, k_gas = 0.0, Lg = 0.0, Lgas = 0.0,
             Lc = 0.0, tau = 0.0, esc = 0.0;
      cnt_cool_metal_consistent_solve(nH, T, 2.725, 1.0e-3, Z, m,
                                      GrainBalance::TgasField, T_gr, k_gr,
                                      k_gas, Lg, Lgas, Lc, tau, esc);
      const double e1 = Z * detail::kp_gr(rho, T_gr) * m0 / m;
      kpH[0][j] = k_gr * m;
      double T_gr2 = 20.0, k_gr2 = 0.0;
      cnt_cool_metal(nH, T, 2.725, 1.0e-3, 1.0, Z, m, T_gr2, k_gr2, k_gas, Lg,
                     Lgas, Lc);
      const double e2 = Z * detail::kp_gr(rho, T_gr2) * m0 / m;
      kpH[1][j] = k_gr2 * m;
      if (!(rel(k_gr, e1) <= 1.0e-14) || !(rel(k_gr2, e2) <= 1.0e-14))
        fail(std::string(nm) + ": K3b grain opacity is not Z kp_gr m0 / m_H");
    }
    std::printf("[%-20s] K3b k_gr m_H (m0, m_c): consistent %.10e %.10e, "
                "lagged %.10e %.10e\n",
                nm, kpH[0][0], kpH[0][1], kpH[1][0], kpH[1][1]);
    // (c) continuum depth of grtemp_consistent for the same column of H nuclei
    {
      const double N_H = 1.0e21;  // [cm^-2]
      double Tg[2], ta[2];
      for (int j = 0; j < 2; ++j) {
        double T_gr = 20.0, tau = 0.0, esc = 0.0, fact = 0.0;
        grtemp_consistent(nH, T, N_H * ms[j] * m_p, 0.0, Z, 2.725, ms[j],
                          GrainBalance::TgasField, T_gr,
                          tau, esc, fact);
        Tg[j] = T_gr;
        ta[j] = tau;
      }
      std::printf("[%-20s] K3c same N_H: tau %.10e %.10e, T_gr %.10f %.10f\n",
                  nm, ta[0], ta[1], Tg[0], Tg[1]);
      if (!(ta[0] > 0.0) || !(rel(ta[0], ta[1]) <= 3.0e-11) ||
          !(rel(Tg[0], Tg[1]) <= 1.0e-11))
        fail(std::string(nm) + ": K3c grain depth per H nucleus reads m_H");
    }
  }
  // K4
  {
    const double nH = 1.0e12, dt = 1.0e6;
    auto plan = [&](double n, double m, double T_gr) {
      std::array<double, Model::N_sp> y = composition_y<Model>();
      return plan_grain_release<Model>(n, T_gr, dt, m, y);
    };
    auto diff = [](const GrainRelease<Model>& a, const GrainRelease<Model>& b) {
      double d = std::max(rel(a.k, b.k), max_rel(a.src, b.src));
      if (a.complete != b.complete || a.k_share != b.k_share ||
          a.active != b.active)
        d = 1.0;
      return d;
    };
    double T_s = 0.0, worst = 0.0;
    for (int i = 0; i <= 2000; ++i) {
      const double Tg = 30.0 + i;
      const double d = diff(plan(nH, m0, Tg), plan(nH, kM1, Tg));
      if (d > worst && d < 1.0) {
        worst = d;
        T_s = Tg;
      }
    }
    const double inv = diff(plan(nH, kM1, T_s), plan(nH * kM1 / m0, m0, T_s));
    std::printf("[%-20s] K4 grain release at T_gr = %.0f K: (n_H, m0) vs "
                "(n_H, m1) %.3e, (n_H, m1) vs (n_H m1/m0, m0) %.3e\n",
                nm, T_s, worst, inv);
    if (!(worst > 1.0e-6)) fail(std::string(nm) + ": K4 no rho-sensitive T_gr");
    if (!(inv <= 1.0e-12))
      fail(std::string(nm) + ": K4 grain release does not read rho = n_H m_H");
  }
  // K7
  {
    const double nH = 1.0e12, Z = 1.0e-3;
    double worst = 0.0, T_s = 0.0;
    for (int i = 0; i <= 300; ++i) {
      const double Tgas = 100.0 + 10.0 * i;  // 100 .. 3100 K
      double T0g = 20.0, T1g = 20.0, tau = 0.0, esc = 0.0, fact = 0.0;
      // The same column of H nuclei (column = m_H / m0 g cm^-2) and the same gas
      // depth (k_gas column) in both, so that the dust depth is the same and
      // only rho = n_H m_H of the tables differs.
      const double k0 = detail::eval_opacity(Tgas, nH * m0 * m_p);
      grtemp_consistent(nH, Tgas, 1.0, k0, Z, 2.725, m0, GrainBalance::TgasField,
                        T0g, tau, esc, fact);
      grtemp_consistent(nH, Tgas, kM1 / m0, k0 * m0 / kM1, Z, 2.725, kM1,
                        GrainBalance::TgasField, T1g,
                        tau, esc, fact);
      if (rel(T0g, T1g) > worst) {
        worst = rel(T0g, T1g);
        T_s = Tgas;
      }
    }
    std::printf("[%-20s] K7 grain temperature: max rel dT_gr(m0 -> m1) = %.3e "
                "at T_gas = %.0f K\n",
                nm, worst, T_s);
    if (!(worst > 1.0e-9))
      fail(std::string(nm) + ": K7 grain temperature does not read m_H");
  }
}

}  // namespace

int main(int argc, char** argv) {
  const std::string prim_table = (argc > 1) ? argv[1] : PRIM_CHEM_TABLE;
  const std::string metal_table = (argc > 2) ? argv[2] : METAL_CHEM_TABLE;
  try {
    {
      const auto t = make_zero_metal_table(prim_table);
      check_rates<Nakauchi2019>("Nakauchi2019", t);
      check_energy_rows<Nakauchi2019>("Nakauchi2019", t);
    }
    {
      const auto t = make_minimal_table(prim_table);
      check_rates<Nakauchi2019_Minimal>("Nakauchi2019_Minimal", t);
      check_energy_rows<Nakauchi2019_Minimal>("Nakauchi2019_Minimal", t);
    }
    {
      const auto t = make_metal_grain_table(metal_table);
      check_rates<Nakauchi2021>("Nakauchi2021", t);
      check_energy_rows<Nakauchi2021>("Nakauchi2021", t);
      check_grains<Nakauchi2021>("Nakauchi2021");
      const auto tm = make_metal_minimal_table(t);
      check_rates<Nakauchi2021_Minimal>("Nakauchi2021_Minimal", tm);
      check_energy_rows<Nakauchi2021_Minimal>("Nakauchi2021_Minimal", tm);
      check_grains<Nakauchi2021_Minimal>("Nakauchi2021_Minimal");
    }
  } catch (const std::exception& e) {
    fail(std::string("exception: ") + e.what());
  }
  if (g_failures) {
    std::fprintf(stderr, "mass_per_h_kernel: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("mass_per_h_kernel: OK\n");
  return 0;
}
