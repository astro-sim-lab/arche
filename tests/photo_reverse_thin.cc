// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// photo_reverse_thin.cc — the photon reverses in optically thin gas.  Their
// coefficient is e1(tau) k_f K with e1 = 1 - exp(-tau) (compute_reverse_loop,
// kinetics/rates.h; apply_photo_reverse_mix, models/rate_kernel.h), so it is
// proportional to tau for tau << 1.  A cut to 0 below some depth makes the
// photoionization rates jump there, which the step control cannot pass at
// T ~ 7000 K.
//
// Checks, at T = 7800 K:
//   [a] compute_reverse_loop with both expression forms: for tau from 1e-30 to
//       1e-2, every photon reverse divided by e1(tau) is its value at tau = 1e-2
//       within 1e-11 (the exponential of a logarithm of up to ~100 loses ~1e-14
//       relative); every other coefficient is bit-identical; tau = 0 gives 0.
//   [b] Nakauchi2021 and Nakauchi2021_Minimal with PhotoReverseField::Tgas and
//       Mix (grains at 30 K), the depth passed to compute_base_rates: the same.
//   [c] Nakauchi2019 and Nakauchi2019_Minimal on the column rho lambda_J / 2:
//       along n_H the depth passes 1e-10, and the reverse of H- + photon changes
//       by less than 5 % for each step of 1 % in n_H.
//   [d] the column is ChemShielding::cnt_column, the one of the continuum cooling
//       (every model, both continuum choices of the models without grains), through
//       the integrator (integ::continuum_at, integ::base_rates): every photon
//       reverse is 0 at cnt_column = 0 and is e1(tau) times a constant (1e-11) for
//       cnt_column = 1e-6 to 1e6 g cm^-2, with tau the depth that the cooling
//       returns (abundances_tau: prim_photon_tau on that column).  At a fixed column
//       the photon reverses do not depend on the Jeans length: they are bit-identical
//       for mu = 1.2 and 2.4 (PhotoReverseLevels::lte, since the line escape of the H
//       level populations does depend on it).
//
// Usage:  photo_reverse_thin [primordial.h5] [metal_grain.h5]

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "half_jeans_column.h"
#include "solve/chemistry.h"

namespace {

using namespace arche;

constexpr double kT = 7800.0;    // gas temperature [K]
constexpr double kTol = 1.0e-11;  // relative tolerance of reverse / e1
constexpr double kTauRef = 1.0e-2;
constexpr std::array<double, 9> kTau = {1.0e-30, 1.0e-20, 1.0e-12, 0.999e-10, 1.0e-10,
                                        1.001e-10, 1.0e-8, 1.0e-4, 1.0e-3};

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool bit_eq(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

// Compares rates(tau) with rates(kTauRef); slots n_loop rows of tbl.
template <int N_sp, int N, class Rates>
void check_proportional(const std::string& name, const ReactionTable<N_sp, N>& tbl,
                        int n_loop, Rates&& rates) {
  std::vector<int> photon;
  std::vector<char> is_reverse(2 * N, 0);
  for (int i = 0; i < n_loop; ++i) {
    const auto& r = tbl.reactions[i];
    if (r.num < 1 || r.num > N) continue;
    if (r.products[2] != ReactionTable<N_sp, N>::IDX_PHOTON) continue;
    photon.push_back(r.num - 1 + N);
    is_reverse[r.num - 1 + N] = 1;
  }
  const std::vector<double> ref = rates(kTauRef);
  double worst = 0.0;
  int n_positive = 0;
  bool others = true;
  for (const int s : photon) n_positive += ref[s] > 0.0;
  for (const double tau : kTau) {
    const std::vector<double> k = rates(tau);
    for (const int s : photon) {
      const double a = k[s] / field_dilution(tau), b = ref[s] / field_dilution(kTauRef);
      if (b > 0.0) worst = std::max(worst, std::abs(a / b - 1.0));
      else others = others && a == 0.0;
    }
    for (int s = 0; s < 2 * N; ++s)
      if (!is_reverse[s]) others = others && bit_eq(k[s], ref[s]);
  }
  bool zero = true;
  const std::vector<double> k0 = rates(0.0);
  for (const int s : photon) zero = zero && k0[s] == 0.0;
  char buf[260];
  std::snprintf(buf, sizeof buf,
                "%s: %d photon reverses / e1(tau) constant from tau = 1e-30 to 1e-2 "
                "(max rel %.2e), the rest unchanged, 0 at tau = 0",
                name.c_str(), n_positive, worst);
  check(n_positive > 0 && worst < kTol && others && zero, buf);
}

template <RateForm Form, int N_sp, int N>
void check_loop(const std::string& name, const ReactionTable<N_sp, N>& tbl, int n_loop) {
  std::array<double, N_sp + 3> pf;
  pf.fill(1.0);
  check_proportional(name, tbl, n_loop, [&](double tau) {
    auto k = std::make_unique<std::array<double, 2 * N>>();
    auto lnK = std::make_unique<std::array<double, N>>();
    std::fill(k->begin(), k->begin() + N, 1.0e-12);
    compute_reverse_loop<Form, N_sp, N>(*k, kT, tau, n_loop, tbl, pf, *lnK);
    return std::vector<double>(k->begin(), k->end());
  });
}

ChemParams params_of(PhotoReverseField field) {
  ChemParams p;
  p.T_rad = 2.725;
  p.T_gr_K = 30.0;
  p.Z_metal = 1.0e-3;
  p.photo_reverse_field = field;
  p.H = 0.99;
  p.H2 = 2.0e-8;
  p.He = 0.08;
  p.electron_fraction = p.Hp = 1.0e-2;
  p.Hm = 1.0e-9;
  return p;
}

template <class Model, class Table>
void check_metal(const std::string& name, const Table& tbl, int n_loop) {
  for (const auto field : {PhotoReverseField::Tgas, PhotoReverseField::Mix}) {
    const ChemParams p = params_of(field);
    check_proportional(
        name + (field == PhotoReverseField::Mix ? " mix" : " tgas"), tbl, n_loop,
        [&](double tau) {
          auto k = std::make_unique<std::array<double, 2 * Model::N_react>>();
          const ContinuumPhotons photons{tau, 1.0e-4, 3.0e-4};
          compute_base_rates<Model>(1.0, kT, 1.23, p, tbl, *k, 0.0, &photons);
          return std::vector<double>(k->begin(), k->end());
        });
  }
}

template <class Model, class Table>
void check_prim(const std::string& name, const Table& tbl, int slot_Hm) {
  const ChemParams p = params_of(PhotoReverseField::Mix);
  constexpr double step = 1.01;
  double prev = 0.0, worst = 0.0, tau_first = 0.0, tau = 0.0;
  bool positive = true;
  for (double nH = 1.0e-2; nH < 1.0e10; nH *= step) {
    auto k = std::make_unique<std::array<double, 2 * Model::N_react>>();
    const double column = half_jeans_column(nH, kT, 1.23);
    compute_base_rates<Model>(nH, kT, 1.23, p, tbl, *k, column);
    tau = prim_photon_tau(nH, kT, nH * kMassPerHConstant * phys::m_p, column, p);
    if (prev == 0.0) tau_first = tau;
    const double rev = (*k)[slot_Hm + Model::N_react];
    positive = positive && rev > 0.0;
    if (prev > 0.0) worst = std::max(worst, std::abs(rev / prev - 1.0));
    prev = rev;
  }
  char buf[260];
  std::snprintf(buf, sizeof buf,
                "%s: tau %.1e to %.1e along n_H; H- + photon > 0, largest change per 1 %% "
                "step in n_H %.2f %%",
                name.c_str(), tau_first, tau, 100.0 * worst);
  check(positive && tau_first < 1.0e-11 && tau > 1.0e-9 && worst < 0.05, buf);
}

template <class Model, class Table>
void check_column(const std::string& name, const Table& tbl, int n_loop, double nH, double T,
                  ContEmission emission) {
  using Sp = typename Model::Sp;
  constexpr int N = Model::N_react;
  std::vector<int> photon;
  for (int i = 0; i < n_loop; ++i) {
    const auto& r = tbl.reactions[i];
    if (r.num < 1 || r.num > N || r.products[2] != Table::IDX_PHOTON) continue;
    photon.push_back(r.num - 1 + N);
  }
  ChemParams p = params_of(PhotoReverseField::Tgas);
  p.cont_emission = emission;
  p.photo_reverse_levels = PhotoReverseLevels::lte;
  std::array<double, Model::N_sp> y{};
  y[Sp::H] = p.H;
  y[Sp::H2] = 0.5 * p.H2;
  y[Sp::He] = p.He;
  y[Sp::e] = p.electron_fraction;
  y[Sp::Hp] = p.Hp;
  y[Sp::Hm] = p.Hm;

  ChemShielding shield;
  integ::Context<Model> c;
  c.nH = nH;
  c.p = &p;
  c.shield = &shield;
  c.tbl = &tbl;
  using Rates = std::array<double, 2 * N>;
  auto at_column = [&](double column, double& tau) {
    shield.cnt_column = column;
    integ::Radiative rad;
    integ::continuum_at<Model>(y, nH, T, p, shield, rad);
    tau = cont_tau_at_abundances(emission, Model::has_grain)
              ? prim_photon_tau(nH, T, nH * (kMassPerHConstant * phys::m_p), column, p)
              : rad.tau;
    auto k = std::make_unique<Rates>();
    integ::base_rates<Model>(c, y, T, rad, *k);
    return k;
  };

  double tau_ref = 0.0, tau_lo = 0.0, tau_hi = 0.0, tau = 0.0, worst = 0.0;
  const auto ref = at_column(1.0, tau_ref);
  int n_positive = 0;
  for (const int s : photon) n_positive += (*ref)[s] > 0.0;
  for (double column = 1.0e-6; column < 2.0e6; column *= 10.0) {
    const auto k = at_column(column, tau);
    if (tau_lo == 0.0) tau_lo = tau;
    tau_hi = tau;
    for (const int s : photon)
      if ((*ref)[s] > 1.0e-290)
        worst = std::max(worst, std::abs((*k)[s] / (*ref)[s] * field_dilution(tau_ref) /
                                             field_dilution(tau) - 1.0));
  }
  const auto none = at_column(0.0, tau);
  bool zero = tau == 0.0;
  for (const int s : photon) zero = zero && (*none)[s] == 0.0;

  auto k1 = std::make_unique<Rates>(), k2 = std::make_unique<Rates>();
  compute_base_rates<Model>(nH, T, 1.2, p, tbl, *k1, 1.0);
  compute_base_rates<Model>(nH, T, 2.4, p, tbl, *k2, 1.0);
  bool same = true;
  for (const int s : photon) same = same && bit_eq((*k1)[s], (*k2)[s]);

  char buf[300];
  std::snprintf(buf, sizeof buf,
                "%s n_H %.0e T %.0f: %d photon reverses on cnt_column: 0 at 0, / e1(tau) constant "
                "for tau = %.1e to %.1e (max rel %.2e), %s of lambda_J",
                name.c_str(), nH, T, n_positive, tau_lo, tau_hi, worst,
                same ? "independent" : "NOT independent");
  check(n_positive > 0 && zero && worst < kTol && tau_lo < 1.0e-3 && tau_hi > 1.0 && same, buf);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string prim_table = (argc > 1) ? argv[1] : PRIM_CHEM_TABLE;
  const std::string metal_table = (argc > 2) ? argv[2] : METAL_CHEM_TABLE;
  try {
    const auto prim = std::make_unique<ZeroMetalTable>(make_zero_metal_table(prim_table));
    const auto prim_min =
        std::make_unique<zero_metal_minimal::MinimalTable>(make_minimal_table(prim_table));
    const auto metal =
        std::make_unique<MetalGrainTable>(make_metal_grain_table(metal_table));
    const auto metal_min = std::make_unique<metal_grain_minimal::MinimalTable>(
        make_metal_minimal_table(*metal));
    constexpr int n_metal = metal_grain::loop::n_std;
    std::printf("[a] compute_reverse_loop\n");
    check_loop<RateForm::Primordial>("Primordial form", *prim_min,
                                     zero_metal_minimal::loop::n_std);
    check_loop<RateForm::MetalGrain>("MetalGrain form", *metal, n_metal);
    std::printf("[b] metal models\n");
    check_metal<Nakauchi2021>("Nakauchi2021", *metal, n_metal);
    check_metal<Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *metal_min,
                                      Nakauchi2021_Minimal::N_react);
    std::printf("[c] models without grains\n");
    check_prim<Nakauchi2019>("Nakauchi2019", *prim, 7 - 1);
    check_prim<Nakauchi2019_Minimal>("Nakauchi2019_Minimal", *prim_min, 1);
    std::printf("[d] the column is ChemShielding::cnt_column\n");
    for (const auto e : {ContEmission::abundances_tau, ContEmission::lte_table}) {
      const std::string tag = e == ContEmission::lte_table ? " lte_table" : " abundances_tau";
      check_column<Nakauchi2019>("Nakauchi2019" + tag, *prim, zero_metal::loop::n_std, 1.0e16,
                                 3000.0, e);
      check_column<Nakauchi2019_Minimal>("Nakauchi2019_Minimal" + tag, *prim_min,
                                         zero_metal_minimal::loop::n_std, 1.0e16, 3000.0, e);
    }
    // gas-dominated, then dust-dominated opacity
    for (const auto& [nH, T] : {std::pair{1.0e16, 3000.0}, std::pair{1.0e14, 500.0}}) {
      check_column<Nakauchi2021>("Nakauchi2021", *metal, n_metal, nH, T, ContEmission::lte_table);
      check_column<Nakauchi2021_Minimal>("Nakauchi2021_Minimal", *metal_min,
                                         Nakauchi2021_Minimal::N_react, nH, T,
                                         ContEmission::lte_table);
    }
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
