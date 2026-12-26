// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// api_capi_model_choices.cc — test of the three model choices of the C ABI
// (ArcheChemParams::grain_balance, photo_reverse_field, h2heat_ncr).
//
// Includes only the public headers api/arche_capi.h and api/arche_api.h and links
// only arche::arche.  For the metal model (Nakauchi2021), one step through the C ABI
// and one through the C++ facade from the same input (n_H = 1e8 cm^-3, T = 500 K,
// partly molecular, T_gr seed 30 K, a continuum column of 1 g cm^-2, zeta = 1e-17
// s^-1, dt = 1e6 s):
//   [a] the defaults of arche_chem_params_init (ARCHE_GRAIN_BALANCE_EMITTER_FIELD,
//       ARCHE_PHOTO_REVERSE_FIELD_MIX, ARCHE_H2HEAT_NCR_CASCADE) give the same end
//       state and rates (bit for bit) as ChemParams{};
//   [b] the other values, the defaults before (ARCHE_GRAIN_BALANCE_TGAS_FIELD,
//       ARCHE_PHOTO_REVERSE_FIELD_TGAS, ARCHE_H2HEAT_NCR_OMUKAI2000), give the
//       same end state and rates (bit for bit) as ChemParams with TgasField, Tgas
//       and Omukai2000: the values reach the C++ kernel;
//   [c] [a] and [b] differ (the fields are read): Lambda_net and T_gr_K, and each
//       field alone moves Lambda_net.
// Compared: the 95 abundances, mu, gamma, and Lambda_net, Lambda_cnt, Lambda_chem,
// Lambda_gr, T_gr_K, tau_cnt of the rates.
//
// Usage:  api_capi_model_choices [metal_grain.h5]  (default METAL_CHEM_TABLE)
// Exit status 0 on success, 1 on a failure.

#include <cstdio>
#include <cstring>
#include <string>

#include "api/arche_api.h"
#include "api/arche_capi.h"

namespace {

namespace mg = arche::metal_grain;

int g_failures = 0;
void check(bool ok, const std::string& what) {
  std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

constexpr double kNH = 1.0e8, kT = 500.0, kTgr = 30.0, kColumn = 1.0, kDt = 1.0e6;

void fill_y(double* y) {
  for (int i = 0; i < ARCHE_METAL_NSP; ++i) y[i] = 0.0;
  y[mg::H] = 0.4 - 2.0e-6;
  y[mg::H2] = 0.3;
  y[mg::e] = 2.0e-6;
  y[mg::Hp] = 2.0e-6;
  y[mg::He] = arche::abundance_ref::yHe;
}

struct End {
  double y[ARCHE_METAL_NSP];
  double mu, gamma, L_net, L_cnt, L_chem, L_gr, T_gr, tau;
  int status;
};

End step_c(const ArcheMetalTable* tbl, int gb, int prf, int ncr) {
  ArcheMetalCell* cell = arche_metal_cell_create();
  ArcheMetalState s;
  fill_y(s.y);
  s.nH = kNH;
  s.T_K = kT;
  s.mu = 1.6;
  s.gamma = 1.5;
  arche_metal_cell_set_state(cell, &s);
  ArcheChemParams p;
  arche_chem_params_init(&p);
  p.T_rad = 2.725;
  p.T_gr_K = kTgr;
  p.Z_metal = 1.0e-3;
  if (gb >= 0) p.grain_balance = gb;
  if (prf >= 0) p.photo_reverse_field = prf;
  if (ncr >= 0) p.h2heat_ncr = ncr;
  ArcheChemShielding sh;
  arche_chem_shielding_init(&sh);
  sh.zeta = 1.0e-17;
  sh.cnt_column = kColumn;
  ArcheChemFullRates r;
  End e{};
  e.status = arche_chem_full_step_metal(cell, kDt, &p, &sh, tbl, &r);
  if (e.status == ARCHE_OK && r.solver_failed) e.status = -1;
  arche_metal_cell_get_state(cell, &s);
  for (int i = 0; i < ARCHE_METAL_NSP; ++i) e.y[i] = s.y[i];
  e.mu = s.mu;
  e.gamma = s.gamma;
  e.L_net = r.Lambda_net;
  e.L_cnt = r.Lambda_cnt;
  e.L_chem = r.Lambda_chem;
  e.L_gr = r.Lambda_gr;
  e.T_gr = r.T_gr_K;
  e.tau = r.tau_cnt;
  arche_metal_cell_free(cell);
  return e;
}

End step_cpp(const arche::MetalTable& tbl, const arche::ChemParams& base) {
  arche::MetalCellPtr cell = arche::metal_cell_create_owned();
  arche::ChemStateMG& s = arche::metal_cell_state(*cell);
  fill_y(s.y.data());
  s.nH = kNH;
  s.T_K = kT;
  s.mu = 1.6;
  s.gamma = 1.5;
  arche::ChemParams p = base;
  p.T_rad = 2.725;
  p.T_gr_K = kTgr;
  p.Z_metal = 1.0e-3;
  arche::ChemShielding sh{};
  sh.zeta = 1.0e-17;
  sh.cnt_column = kColumn;
  End e{};
  const arche::ChemFullRates r = arche::chem_full_step_metal(*cell, kDt, p, sh, tbl);
  e.status = r.solver_failed ? -1 : ARCHE_OK;
  for (int i = 0; i < ARCHE_METAL_NSP; ++i) e.y[i] = s.y[static_cast<std::size_t>(i)];
  e.mu = s.mu;
  e.gamma = s.gamma;
  e.L_net = r.Lambda_net;
  e.L_cnt = r.Lambda_cnt;
  e.L_chem = r.Lambda_chem;
  e.L_gr = r.Lambda_gr;
  e.T_gr = r.T_gr_K;
  e.tau = r.tau_cnt;
  return e;
}

bool identical(const End& a, const End& b) {
  if (a.status != ARCHE_OK || b.status != ARCHE_OK) return false;
  for (int i = 0; i < ARCHE_METAL_NSP; ++i)
    if (!same_bits(a.y[i], b.y[i])) return false;
  return same_bits(a.mu, b.mu) && same_bits(a.gamma, b.gamma) && same_bits(a.L_net, b.L_net) &&
         same_bits(a.L_cnt, b.L_cnt) && same_bits(a.L_chem, b.L_chem) &&
         same_bits(a.L_gr, b.L_gr) && same_bits(a.T_gr, b.T_gr) && same_bits(a.tau, b.tau);
}

}  // namespace

int main(int argc, char** argv) {
  const char* path = argc > 1 ? argv[1] : METAL_CHEM_TABLE;
  ArcheMetalTable* ctbl = arche_metal_table_load(path);
  if (!ctbl) {
    std::fprintf(stderr, "api_capi_model_choices: table load failed: %s\n", arche_last_error());
    return 1;
  }
  arche::MetalTablePtr tbl = arche::load_metal_table_owned(path);

  const End c_def = step_c(ctbl, -1, -1, -1);
  const End cpp_def = step_cpp(*tbl, arche::ChemParams{});
  std::printf("[a] defaults: Lambda_net = %.10e erg g^-1 s^-1, T_gr = %.10f K\n", c_def.L_net,
              c_def.T_gr);
  check(identical(c_def, cpp_def), "[a] arche_chem_params_init == ChemParams{}, bit for bit");

  arche::ChemParams other{};
  other.grain_balance = arche::GrainBalance::TgasField;
  other.photo_reverse_field = arche::PhotoReverseField::Tgas;
  other.h2heat_ncr = arche::H2HeatNcr::Omukai2000;
  const End c_oth = step_c(ctbl, ARCHE_GRAIN_BALANCE_TGAS_FIELD, ARCHE_PHOTO_REVERSE_FIELD_TGAS,
                           ARCHE_H2HEAT_NCR_OMUKAI2000);
  const End cpp_oth = step_cpp(*tbl, other);
  std::printf("[b] other values: Lambda_net = %.10e erg g^-1 s^-1, T_gr = %.10f K\n",
              c_oth.L_net, c_oth.T_gr);
  check(identical(c_oth, cpp_oth),
        "[b] TGAS_FIELD, TGAS, OMUKAI2000 through the C ABI == ChemParams{TgasField, Tgas, "
        "Omukai2000}, bit for bit");

  check(!same_bits(c_def.L_net, c_oth.L_net) && !same_bits(c_def.T_gr, c_oth.T_gr),
        "[c] the defaults and the other values differ (Lambda_net, T_gr_K)");
  const End only_gb = step_c(ctbl, ARCHE_GRAIN_BALANCE_TGAS_FIELD, -1, -1);
  const End only_prf = step_c(ctbl, -1, ARCHE_PHOTO_REVERSE_FIELD_TGAS, -1);
  const End only_ncr = step_c(ctbl, -1, -1, ARCHE_H2HEAT_NCR_OMUKAI2000);
  std::printf("    one field each: Lambda_net = %.10e, %.10e, %.10e erg g^-1 s^-1\n",
              only_gb.L_net, only_prf.L_net, only_ncr.L_net);
  check(only_gb.status == ARCHE_OK && only_prf.status == ARCHE_OK && only_ncr.status == ARCHE_OK &&
            !same_bits(only_gb.L_net, c_def.L_net) && !same_bits(only_prf.L_net, c_def.L_net) &&
            !same_bits(only_ncr.L_net, c_def.L_net),
        "[c] each field alone moves Lambda_net");

  arche_metal_table_free(ctbl);
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
