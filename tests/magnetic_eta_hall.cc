// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// magnetic_eta_hall.cc — CTest gate for the signed Hall diffusivity eta_H of
// arche::model_resistivity / arche_model_resistivity (magnetic/resistivity.h).
//
//   [a] eta_O and eta_A against a stored table: 4 models x 4 states x 4 field
//       strengths (the cells of magnetic_eta_hall_cells.inc; each Minimal model
//       gives its full model's numbers and the primordial and metal models agree
//       in 4 cells, so the 64 cells hold 28 distinct values).  The table below
//       is the output of `magnetic_eta_hall --print-table` (g++ 11.4, -O3
//       -march=x86-64-v3).  The bound is a relative 1e-12, because a compiler
//       may fuse a product differently on another CPU.
//   [b] an independent two-fluid evaluation (e and H+ colliding with H, H2 and
//       He; long double, sigma_H from the sign-exact form r_i - r_e or
//       s_e - s_i) of eta_O, eta_H and the identity
//         (eta_O + eta_A)^2 + eta_H^2 = (c^2/4pi)^2 / (sigma_P^2 + sigma_H^2)
//       for nH = 1e4, 1e8, 1e12 cm^-3, T = 150, 500, 1000 K and 12 field
//       strengths from 1e-9 to 1e3 G; relative 1e-12 (the worst is printed).
//   [c] eta_H = 0 and eta_A = 0 at B = 0; eta_H > 0 for e and H+ (electrons
//       the more magnetised); eta_H < 0 for H+ and Gr- without electrons (the
//       heavy grains the less magnetised); eta_H = 0 with no charged particle
//       (eta_O = eta_A = +inf); NaN in all three for invalid input.
//   [d] eta_H proportional to B for |beta| >> 1 of every carrier (nH = 1e4
//       cm^-3, T = 150 K, B = 1e2 and 1e3 G): the ratio is 10 to 1e-6.
//   [f] the sign and amplitude of eta_H: for e and H+ the closed form
//       eta_H = (cB/4 pi e n)(beta_e - beta_i)/(beta_e + beta_i), and the limit
//       eta_H -> cB/(4 pi e n_e) of magnetised electrons and unmagnetised ions
//       within its own error 2/R, R = beta_e/beta_i.
//   [e] the C ABI: sizeof(ArcheMagneticDiffusivities) == 24, eta_H at offset
//       16, the three values bit-identical to the C++ facade for every cell of
//       [a], three NaN for a NULL cell.
//
// Usage:  magnetic_eta_hall   (run from the source root, as data/*.h5 are read
//         by relative path)
//         magnetic_eta_hall --print-table   (prints the table of [a] from the
//         library linked, in the layout of kRef)
// Exit status 0 on success, 1 on a failure.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

#include "api/arche_api.h"
#include "api/arche_capi.h"
#include "core/species_catalog.h"
#include "magnetic/momentum_transfer_rates.h"
#include "magnetic/resistivity.h"
#include "magnetic_eta_hall_cells.inc"

namespace {

int g_fail = 0;
void check(bool ok, const char* what) {
  if (!ok) {
    std::printf("FAIL: %s\n", what);
    ++g_fail;
  }
}
bool same_bits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}
double rel(double a, double b) { return std::abs(a - b) / std::abs(b); }

constexpr const char* kModels[4] = {"Nakauchi2019", "Nakauchi2019_Minimal",
                                    "Nakauchi2021", "Nakauchi2021_Minimal"};
const char* table_of(int m) {
  return m < 2 ? "data/primordial.h5" : "data/metal_grain.h5";
}

// eta_O, eta_A of the library: [model][state][B] (see [a]).
struct Ref {
  double eta_O;
  double eta_A;
};
constexpr Ref kRef[4 * kNEtaStates * kNEtaB] = {
    // Nakauchi2019: state-major, B-minor, {eta_O, eta_A}
    {0x1.a371c4c59cf3dp+36, 0x1.5b2d45b09c454p+47},
    {0x1.a371c4c59cf3dp+36, 0x1.4b17f8ca21c81p+67},
    {0x1.a371c4c59cf3dp+36, 0x1.3bc1687fa49f8p+87},
    {0x1.a371c4c59cf3dp+36, 0x1.2d20becc5adb1p+107},
    {0x1.2fdf848a084d9p+40, 0x1.186a7a1333359p+24},
    {0x1.2fdf848a084d9p+40, 0x1.0b6ceb5377826p+44},
    {0x1.2fdf848a084d9p+40, 0x1.fe12d7394b49ep+63},
    {0x1.2fdf848a084d9p+40, 0x1.e671afc8dfd0fp+83},
    {0x1.8e11b4d340ffcp+52, 0x1.f1ba6f559a411p+11},
    {0x1.8e11b4d340ffcp+52, 0x1.daabb0553f0fdp+31},
    {0x1.8e11b4d340ffcp+52, 0x1.c4ae64360c17fp+51},
    {0x1.8e11b4d340ffcp+52, 0x1.afb5e0099b209p+71},
    {0x1.b7d074058b348p+42, 0x1.afbfce4a302dbp+14},
    {0x1.b7d074058b348p+42, 0x1.9bbf8797b85a6p+34},
    {0x1.b7d074058b348p+42, 0x1.88ac742bad0bfp+54},
    {0x1.b7d074058b348p+42, 0x1.767b96f9f713bp+74},
    // Nakauchi2019_Minimal: state-major, B-minor, {eta_O, eta_A}
    {0x1.a371c4c59cf3dp+36, 0x1.5b2d45b09c454p+47},
    {0x1.a371c4c59cf3dp+36, 0x1.4b17f8ca21c81p+67},
    {0x1.a371c4c59cf3dp+36, 0x1.3bc1687fa49f8p+87},
    {0x1.a371c4c59cf3dp+36, 0x1.2d20becc5adb1p+107},
    {0x1.2fdf848a084d9p+40, 0x1.186a7a1333359p+24},
    {0x1.2fdf848a084d9p+40, 0x1.0b6ceb5377826p+44},
    {0x1.2fdf848a084d9p+40, 0x1.fe12d7394b49ep+63},
    {0x1.2fdf848a084d9p+40, 0x1.e671afc8dfd0fp+83},
    {0x1.8e11b4d340ffcp+52, 0x1.f1ba6f559a411p+11},
    {0x1.8e11b4d340ffcp+52, 0x1.daabb0553f0fdp+31},
    {0x1.8e11b4d340ffcp+52, 0x1.c4ae64360c17fp+51},
    {0x1.8e11b4d340ffcp+52, 0x1.afb5e0099b209p+71},
    {0x1.b7d074058b348p+42, 0x1.afbfce4a302dbp+14},
    {0x1.b7d074058b348p+42, 0x1.9bbf8797b85a6p+34},
    {0x1.b7d074058b348p+42, 0x1.88ac742bad0bfp+54},
    {0x1.b7d074058b348p+42, 0x1.767b96f9f713bp+74},
    // Nakauchi2021: state-major, B-minor, {eta_O, eta_A}
    {0x1.a371c4c59cf3dp+36, 0x1.5b2d45b09c454p+47},
    {0x1.a371c4c59cf3dp+36, 0x1.4b17f8ca21c81p+67},
    {0x1.a371c4c59cf3dp+36, 0x1.3bc1687fa49f8p+87},
    {0x1.a371c4c59cf3dp+36, 0x1.2d20becc5adb1p+107},
    {0x1.1430c3b6b19bcp+40, 0x1.04534ebb8416cp+24},
    {0x1.1430c3b6b19bcp+40, 0x1.f03779c3e12fap+43},
    {0x1.1430c3b6b19bcp+40, 0x1.d7c4d345039a8p+63},
    {0x1.1430c3b6b19bcp+40, 0x1.c1e9f0826ad17p+83},
    {0x1.6a05cfcb686ep+52, 0x1.b54a2d55dae6p+11},
    {0x1.6a05cfcb686ep+52, 0x1.a10831a3d66e6p+31},
    {0x1.6a05cfcb686ep+52, 0x1.8db11c66dbp+51},
    {0x1.6a05cfcb686ep+52, 0x1.7445c11fe0ec2p+71},
    {0x1.a2be427e5bacfp+42, 0x1.a965922eb3b2cp+14},
    {0x1.a2be427e5bacfp+42, 0x1.95b09ec79f18cp+34},
    {0x1.a2be427e5bacfp+42, 0x1.6849d6d5dccecp+54},
    {0x1.a2be427e5bacfp+42, 0x1.7800f46090bc1p+69},
    // Nakauchi2021_Minimal: state-major, B-minor, {eta_O, eta_A}
    {0x1.a371c4c59cf3dp+36, 0x1.5b2d45b09c454p+47},
    {0x1.a371c4c59cf3dp+36, 0x1.4b17f8ca21c81p+67},
    {0x1.a371c4c59cf3dp+36, 0x1.3bc1687fa49f8p+87},
    {0x1.a371c4c59cf3dp+36, 0x1.2d20becc5adb1p+107},
    {0x1.1430c3b6b19bcp+40, 0x1.04534ebb8416cp+24},
    {0x1.1430c3b6b19bcp+40, 0x1.f03779c3e12fap+43},
    {0x1.1430c3b6b19bcp+40, 0x1.d7c4d345039a8p+63},
    {0x1.1430c3b6b19bcp+40, 0x1.c1e9f0826ad17p+83},
    {0x1.6a05cfcb686ep+52, 0x1.b54a2d55dae6p+11},
    {0x1.6a05cfcb686ep+52, 0x1.a10831a3d66e6p+31},
    {0x1.6a05cfcb686ep+52, 0x1.8db11c66dbp+51},
    {0x1.6a05cfcb686ep+52, 0x1.7445c11fe0ec2p+71},
    {0x1.a2be427e5bacfp+42, 0x1.a965922eb3b2cp+14},
    {0x1.a2be427e5bacfp+42, 0x1.95b09ec79f18cp+34},
    {0x1.a2be427e5bacfp+42, 0x1.6849d6d5dccecp+54},
    {0x1.a2be427e5bacfp+42, 0x1.7800f46090bc1p+69},
};

// ---- [b] independent two-fluid evaluation ---------------------------------
using LD = long double;
struct TwoFluid {
  LD eta_O;
  LD eta_H;
  LD sum_sq;  // (c^2/4pi)^2 / (sigma_P^2 + sigma_H^2)
  LD beta_e;  // |beta| of the electrons
  LD beta_i;  // |beta| of H+
  LD n_e;     // electron density [cm^-3]
};

TwoFluid two_fluid(double nH, double T_K, double y_H, double y_H2, double y_He,
                   double y_ion, double B_G) {
  using arche::SpId;
  using arche::species_mass;
  const LD c = arche::magnetic::kSpeedOfLight;
  const LD E = c * c / (4.0L * 3.14159265358979323846264338327950288L);
  const LD m_u = arche::phys::m_u;  // catalog masses are in u
  const LD q = arche::phys::qe;
  const LD m_n[3] = {species_mass(SpId::H) * m_u, species_mass(SpId::H2) * m_u,
                     species_mass(SpId::He) * m_u};
  const LD rho_n[3] = {y_H * nH * m_n[0], y_H2 * nH * m_n[1],
                       y_He * nH * m_n[2]};
  using arche::magnetic::MtPair;
  const MtPair pe[3] = {MtPair::e_H, MtPair::e_H2, MtPair::e_He};
  const MtPair pi[3] = {MtPair::Hp_H, MtPair::Hp_H2, MtPair::Hp_He};
  const LD m_c[2] = {species_mass(SpId::e) * m_u,
                     species_mass(SpId::Hp) * m_u};
  LD inv_tau[2] = {0.0L, 0.0L};
  for (int k = 0; k < 3; ++k) {
    inv_tau[0] += rho_n[k] * arche::magnetic::mt_rate(pe[k], T_K) /
                  (m_c[0] + m_n[k]);
    inv_tau[1] += rho_n[k] * arche::magnetic::mt_rate(pi[k], T_K) /
                  (m_c[1] + m_n[k]);
  }
  const LD n = y_ion * nH;
  LD g[2], r[2], s[2], bt[2];
  for (int i = 0; i < 2; ++i) {
    const LD tau = 1.0L / inv_tau[i];
    g[i] = n * q * q * tau / m_c[i];
    const LD beta = q * B_G * tau / (m_c[i] * c);
    bt[i] = beta;
    r[i] = 1.0L / (1.0L + beta * beta);
    s[i] = beta * beta / (1.0L + beta * beta);
  }
  // sigma_H = (c/B) q n (r_i - r_e); the difference of the nearer-to-1 pair is
  // taken as s_e - s_i.
  const LD d = (r[1] > 0.5L) ? (s[0] - s[1]) : (r[1] - r[0]);
  const LD sigma_H = (c / B_G) * q * n * d;
  const LD sigma_P = g[0] * r[0] + g[1] * r[1];
  const LD sigma_O = g[0] + g[1];
  TwoFluid o;
  o.eta_O = E / sigma_O;
  o.eta_H = E * sigma_H / (sigma_P * sigma_P + sigma_H * sigma_H);
  o.sum_sq = E * E / (sigma_P * sigma_P + sigma_H * sigma_H);
  o.beta_e = bt[0];
  o.beta_i = bt[1];
  o.n_e = n;
  return o;
}

arche::MagneticDiffusivities eval(const arche::ModelRuntime& m,
                                  arche::ModelCell& cell, const EtaState& s,
                                  double B_G) {
  load_eta_cell(m, cell, s);
  return arche::model_resistivity(cell, s.T_K, B_G);
}

// Print the table of [a] (kRef) from the library linked.
void print_table() {
  for (int im = 0; im < 4; ++im) {
    arche::ModelRuntime* m = arche::model_create(kModels[im], table_of(im));
    arche::ModelCell* cell = arche::model_cell_create(*m);
    std::printf("    // %s: state-major, B-minor, {eta_O, eta_A}\n",
                kModels[im]);
    for (int is = 0; is < kNEtaStates; ++is)
      for (int ib = 0; ib < kNEtaB; ++ib) {
        const arche::MagneticDiffusivities d =
            eval(*m, *cell, kEtaStates[is], kEtaB_G[ib]);
        std::printf("    {%a, %a},\n", d.eta_O, d.eta_A);
      }
    arche::model_cell_destroy(cell);
    arche::model_destroy(m);
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::strcmp(argv[1], "--print-table") == 0) {
    print_table();
    return 0;
  }
  try {
    const double kNaN = std::numeric_limits<double>::quiet_NaN();
    const double kInf = std::numeric_limits<double>::infinity();

    // [a], [e]: every model, state and field strength.
    double worst_a = 0.0;
    int n_a = 0;
    int n_bits = 0;
    for (int im = 0; im < 4; ++im) {
      arche::ModelRuntime* m = arche::model_create(kModels[im], table_of(im));
      arche::ModelCell* cell = arche::model_cell_create(*m);
      ArcheModelRuntime* cm = arche_model_create(kModels[im], table_of(im));
      ArcheModelCell* ccell = arche_model_cell_create(cm);
      check(m && cell && cm && ccell, "model and cell creation");
      for (int is = 0; is < kNEtaStates; ++is) {
        for (int ib = 0; ib < kNEtaB; ++ib) {
          const arche::MagneticDiffusivities d =
              eval(*m, *cell, kEtaStates[is], kEtaB_G[ib]);
          const Ref& ref = kRef[(im * kNEtaStates + is) * kNEtaB + ib];
          worst_a = std::max({worst_a, rel(d.eta_O, ref.eta_O),
                              rel(d.eta_A, ref.eta_A)});
          ++n_a;
          check(std::isfinite(d.eta_H), "eta_H finite");
          // C ABI on the same cell.
          const int nsp = arche::model_n_species(*m);
          std::memcpy(arche_model_cell_y(ccell), arche::model_cell_y(*cell),
                      sizeof(double) * static_cast<std::size_t>(nsp));
          arche_model_cell_set_scalars(ccell, kEtaStates[is].nH,
                                       kEtaStates[is].T_K, 1.0, 1.0);
          const ArcheMagneticDiffusivities cd = arche_model_resistivity(
              ccell, kEtaStates[is].T_K, kEtaB_G[ib]);
          if (same_bits(cd.eta_O, d.eta_O) && same_bits(cd.eta_A, d.eta_A) &&
              same_bits(cd.eta_H, d.eta_H))
            ++n_bits;
          else
            check(false, "C ABI differs from the C++ facade");
        }
      }
      arche_model_cell_free(ccell);
      arche_model_destroy(cm);
      arche::model_cell_destroy(cell);
      arche::model_destroy(m);
    }
    std::printf("[a] %d cells, worst relative change of eta_O, eta_A %.3e\n",
                n_a, worst_a);
    check(worst_a < 1.0e-12, "[a] eta_O, eta_A unchanged");
    std::printf("[e] %d cells bit-identical C ABI vs C++\n", n_bits);
    {
      const ArcheMagneticDiffusivities nul =
          arche_model_resistivity(nullptr, 100.0, 1.0e-6);
      check(std::isnan(nul.eta_O) && std::isnan(nul.eta_A) &&
                std::isnan(nul.eta_H),
            "[e] NULL cell gives three NaN");
      check(sizeof(ArcheMagneticDiffusivities) == 24 &&
                offsetof(ArcheMagneticDiffusivities, eta_H) == 16,
            "[e] struct size 24, eta_H at offset 16");
    }

    // [b]: two-fluid cells in the primordial model.
    {
      arche::ModelRuntime* m = arche::model_create(kModels[0], table_of(0));
      arche::ModelCell* cell = arche::model_cell_create(*m);
      const double nHs[3] = {1.0e4, 1.0e8, 1.0e12};
      const double Ts[3] = {150.0, 500.0, 1000.0};
      const double y_H2 = 0.2;
      const double y_ion = 1.0e-8;
      const double y_H = 1.0 - 2.0 * y_H2 - y_ion;
      double worst_O = 0.0, worst_H = 0.0, worst_id = 0.0;
      int n_b = 0;
      bool positive = true;
      for (double nH : nHs) {
        for (double T : Ts) {
          for (int k = 0; k < 12; ++k) {
            const double B = std::pow(10.0, -9.0 + k);
            EtaState s{nH, T, y_H2, y_ion, 0.0, 0.0};
            const arche::MagneticDiffusivities d = eval(*m, *cell, s, B);
            const TwoFluid t = two_fluid(nH, T, y_H, y_H2,
                                         arche::abundance_ref::yHe, y_ion, B);
            const double a = d.eta_O + d.eta_A;
            const double lhs = a * a + d.eta_H * d.eta_H;
            worst_O = std::max(worst_O, rel(d.eta_O, static_cast<double>(t.eta_O)));
            worst_H = std::max(worst_H, rel(d.eta_H, static_cast<double>(t.eta_H)));
            worst_id = std::max(worst_id, rel(lhs, static_cast<double>(t.sum_sq)));
            positive = positive && d.eta_H > 0.0;
            ++n_b;
          }
        }
      }
      std::printf(
          "[b] %d cells, worst relative difference: eta_O %.3e, eta_H %.3e, "
          "identity %.3e\n",
          n_b, worst_O, worst_H, worst_id);
      check(worst_O < 1.0e-12, "[b] eta_O against the two-fluid value");
      check(worst_H < 1.0e-12, "[b] eta_H against the two-fluid value");
      check(worst_id < 1.0e-12, "[b] (eta_O+eta_A)^2 + eta_H^2 identity");
      check(positive, "[c] eta_H > 0 for e and H+");

      // [d] eta_H proportional to B at large |beta|.
      EtaState s{1.0e4, 150.0, y_H2, y_ion, 0.0, 0.0};
      const double h2 = eval(*m, *cell, s, 1.0e2).eta_H;
      const double h3 = eval(*m, *cell, s, 1.0e3).eta_H;
      // [f] For two carriers of charge -e and +e with equal density n,
      //   eta_H = (c B / (4 pi e n)) (beta_e - beta_i) / (beta_e + beta_i)
      // exactly (sigma_P^2 + sigma_H^2 = K^2 (beta_e+beta_i)^2 / ((1+beta_e^2)
      // (1+beta_i^2)), K = n e c / B).  The limit eta_H -> c B / (4 pi e n_e) > 0
      // of magnetised electrons and unmagnetised ions is the case beta_e >>
      // beta_i; its error is 2 beta_i / (beta_e + beta_i) ~ 2 / R with R =
      // beta_e / beta_i, which does not depend on B here (both beta are
      // proportional to B), so the amplitude is checked within 2 (1 + 1e-6) / R.
      // R is about 125 at 150 K, so the limit holds to 1.6 %, not better.
      {
        const double nH_f = 1.0e10;
        EtaState sf{nH_f, 150.0, y_H2, y_ion, 0.0, 0.0};
        double worst_f = 0.0, worst_lim = 0.0;
        bool within = true;
        for (int k = 0; k < 8; ++k) {
          const double B = std::pow(10.0, -8.0 + k);
          const double h = eval(*m, *cell, sf, B).eta_H;
          const TwoFluid t = two_fluid(nH_f, 150.0, y_H, y_H2,
                                       arche::abundance_ref::yHe, y_ion, B);
          const LD lim = static_cast<LD>(arche::magnetic::kSpeedOfLight) * B /
                         (4.0L * 3.14159265358979323846264338327950288L *
                          static_cast<LD>(arche::phys::qe) * t.n_e);
          const LD exact = lim * (t.beta_e - t.beta_i) / (t.beta_e + t.beta_i);
          worst_f = std::max(worst_f, rel(h, static_cast<double>(exact)));
          const double dev = std::abs(h / static_cast<double>(lim) - 1.0);
          const double bound = 2.0 * (1.0 + 1.0e-6) /
                               static_cast<double>(t.beta_e / t.beta_i);
          worst_lim = std::max(worst_lim, dev);
          within = within && h > 0.0 && dev <= bound;
        }
        std::printf(
            "[f] eta_H against (cB/4 pi e n)(be-bi)/(be+bi): worst relative "
            "difference %.3e; eta_H / (cB/4 pi e n_e) - 1 = %.4f (bound 2/R)\n",
            worst_f, worst_lim);
        check(worst_f < 1.0e-12, "[f] eta_H closed form of two carriers");
        check(within, "[f] eta_H -> cB/(4 pi e n_e) within 2/R");
      }

      // [d] eta_H = (cB/4 pi e n)(beta_e - beta_i)/(beta_e + beta_i) with a
      // beta_e/beta_i that does not depend on B, so this ratio of 10 tests the
      // linearity in B of this two-carrier cell, not the |beta| >> 1 limit of a
      // multi-carrier cell.
      std::printf("[d] eta_H(1e3 G) / eta_H(1e2 G) = %.12f (10 expected)\n",
                  h3 / h2);
      check(std::abs(h3 / h2 - 10.0) < 1.0e-6, "[d] eta_H ~ B at large |beta|");

      // [c] B = 0, no charge, invalid input.
      const arche::MagneticDiffusivities z = eval(*m, *cell, s, 0.0);
      check(z.eta_H == 0.0 && z.eta_A == 0.0 && z.eta_O > 0.0 &&
                std::isfinite(z.eta_O),
            "[c] B = 0 gives eta_H = eta_A = 0");
      EtaState none{1.0e8, 300.0, 0.1, 0.0, 0.0, 0.0};
      const arche::MagneticDiffusivities n1 = eval(*m, *cell, none, 1.0e-3);
      check(n1.eta_O == kInf && n1.eta_A == kInf && n1.eta_H == 0.0,
            "[c] no charged particle: eta_O = eta_A = inf, eta_H = 0");
      const arche::MagneticDiffusivities n0 = eval(*m, *cell, none, 0.0);
      check(n0.eta_O == kInf && n0.eta_A == 0.0 && n0.eta_H == 0.0,
            "[c] no charged particle, B = 0: eta_A = eta_H = 0");
      auto all_nan = [](const arche::MagneticDiffusivities& d) {
        return std::isnan(d.eta_O) && std::isnan(d.eta_A) &&
               std::isnan(d.eta_H);
      };
      check(all_nan(arche::model_resistivity(*cell, s.T_K, -1.0)),
            "[c] B < 0 gives NaN");
      check(all_nan(arche::model_resistivity(*cell, s.T_K, kNaN)),
            "[c] B = NaN gives NaN");
      check(all_nan(arche::model_resistivity(*cell, s.T_K, kInf)),
            "[c] B = inf gives NaN");
      check(all_nan(arche::model_resistivity(*cell, 0.0, 1.0e-3)),
            "[c] T = 0 gives NaN");
      check(all_nan(arche::model_resistivity(*cell, kNaN, 1.0e-3)),
            "[c] T = NaN gives NaN");
      arche::model_cell_nH(*cell) = 0.0;
      check(all_nan(arche::model_resistivity(*cell, 150.0, 1.0e-3)),
            "[c] nH = 0 gives NaN");
      arche::model_cell_destroy(cell);
      arche::model_destroy(m);
    }

    // [c] negative eta_H: H+ and grains, no electrons (metal model).
    {
      arche::ModelRuntime* m = arche::model_create(kModels[2], table_of(2));
      arche::ModelCell* cell = arche::model_cell_create(*m);
      EtaState s{1.0e10, 300.0, 0.3, 1.0e-10, 0.0, 1.0e-10};
      load_eta_cell(*m, *cell, s);
      arche::model_cell_y(*cell)[eta_species_index(*m, "e")] = 0.0;
      const arche::MagneticDiffusivities d =
          arche::model_resistivity(*cell, s.T_K, 1.0e-2);
      std::printf("[c] H+ and Gr-: eta_H = %.6e cm^2 s^-1\n", d.eta_H);
      check(d.eta_H < 0.0 && std::isfinite(d.eta_H), "[c] eta_H < 0");
      arche::model_cell_destroy(cell);
      arche::model_destroy(m);
    }
  } catch (const std::exception& e) {
    std::printf("FAIL: exception: %s\n", e.what());
    return 1;
  }
  std::printf(g_fail == 0 ? "magnetic_eta_hall: all passed\n"
                          : "magnetic_eta_hall: %d failed\n",
              g_fail);
  return g_fail == 0 ? 0 : 1;
}
