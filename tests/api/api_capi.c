// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// api_capi.c — test of the C ABI of libarche (api/arche_capi.h).
//
// Compiled as C: includes only api/arche_capi.h and links only arche::arche.
// Checks that the per-model, runtime-dispatch and registry entry points load
// their tables and complete one step (status ARCHE_OK, solver_failed == 0) for
// every model, the NULL semantics of the registry thermo queries, the rejection
// of invalid temperatures by gamma and e_from_T, the T -> e -> T round trip,
// de/dT of e_from_T against the heat capacity of gamma, and the mass
// per H nucleus choice (ArcheChemParams::mass_per_h and the *_mass_per_h
// queries), the defaults and the rejection of the three model choices
// (grain_balance, photo_reverse_field, h2heat_ncr), and that
// ArcheChemShielding::Hm_photodetach reaches the step.  C++
// exceptions are translated to status codes at the boundary.  The host cells
// from plain C arrays (Nakauchi2019_Minimal): the sizes of ArcheHostCellF,
// ArcheHostCellD and ArcheChemFullRatesF (64-bit ABIs); a double host cell
// steps as arche_model_step bit for bit; a float host cell, with totals from
// arche_model_element_totals_f, gives the y and totals of
// arche_model_cell_set_y_float / get_y_float and the rates of the double step
// rounded; a float host cell without totals returns ARCHE_ERR_NULL;
// arche_model_cell_matches is 1 for a cell of the model and 0 for NULL.
//
// Usage:  api_capi [primordial.h5] [metal_grain.h5]
//   (defaults to the tables of the source tree, PRIM_CHEM_TABLE / METAL_CHEM_TABLE)
// Exit status 0 on success, 1 on a failure.

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

#include "api/arche_capi.h"

int main(int argc, char** argv) {
  const char* prim_table = (argc > 1) ? argv[1] : PRIM_CHEM_TABLE;
  const char* metal_table = (argc > 2) ? argv[2] : METAL_CHEM_TABLE;
  int rc;

  arche_model_cell_reset(NULL);
  if (!isnan(arche_model_mu_from_y(NULL)) ||
      !isnan(arche_model_gamma_from_y(NULL, 100.0)) ||
      !isnan(arche_model_T_from_e(NULL, 1.0)) ||
      !isnan(arche_model_e_from_T(NULL, 100.0))) {
    fprintf(stderr, "api_capi: FAIL: registry thermo NULL semantics failed\n");
    return 1;
  }

  // Layout of ArcheChemParams: 18 doubles, 2 ints, then the ints mass_per_h,
  // integrator, grain_balance, photo_reverse_field, h2heat_ncr and solver (176 bytes),
  // the doubles substep_eps, substep_max_n_nuclei, check_dlog_y, check_dlog_T,
  // check_T_min, check_dlog_T_cold, check_dlog_y_HD (232 bytes), then the ints
  // cont_emission, cont_escape, lw_cross_shield, photo_reverse_levels, hd_cooling and
  // dplus_h2_rate (offset 252, what was the tail padding) = 256 bytes on the 64-bit ABIs (x86-64 SysV, AArch64).  integrator took what was the tail padding of the 160-byte struct; the
  // three model choices follow it (offsets 160, 164, 168), so no earlier offset
  // moved, and solver takes the tail padding after them (172).  The six ints
  // follow the doubles (232, 236, 240, 244, 248, 252); no earlier offset moved, and
  // dplus_h2_rate (252) took the tail padding after hd_cooling.
  // The 2.0.1 header ended after saha_nonthermal_tol (152 bytes): a host built
  // against it, or against any shorter header, allocates less than
  // arche_chem_params_init writes.  A change of this size is an ABI change of the
  // same kind; update the numbers here and say so in the release notes.  The
  // numbers hold for 64-bit ABIs only; elsewhere the check is skipped and says so
  // on stderr.
  if (sizeof(void*) == 8) {
    if (sizeof(ArcheChemParams) != 256 ||
        offsetof(ArcheChemParams, saha_nonthermal_tol) != 144 ||
        offsetof(ArcheChemParams, mass_per_h) != 152 ||
        offsetof(ArcheChemParams, integrator) != 156 ||
        offsetof(ArcheChemParams, grain_balance) != 160 ||
        offsetof(ArcheChemParams, photo_reverse_field) != 164 ||
        offsetof(ArcheChemParams, h2heat_ncr) != 168 ||
        offsetof(ArcheChemParams, solver) != 172 ||
        offsetof(ArcheChemParams, substep_eps) != 176 ||
        offsetof(ArcheChemParams, check_dlog_y) != 192 ||
        offsetof(ArcheChemParams, check_dlog_T) != 200 ||
        offsetof(ArcheChemParams, check_T_min) != 208 ||
        offsetof(ArcheChemParams, check_dlog_T_cold) != 216 ||
        offsetof(ArcheChemParams, check_dlog_y_HD) != 224 ||
        offsetof(ArcheChemParams, cont_emission) != 232 ||
        offsetof(ArcheChemParams, cont_escape) != 236 ||
        offsetof(ArcheChemParams, lw_cross_shield) != 240 ||
        offsetof(ArcheChemParams, photo_reverse_levels) != 244 ||
        offsetof(ArcheChemParams, hd_cooling) != 248 ||
        offsetof(ArcheChemParams, dplus_h2_rate) != 252) {
      fprintf(stderr,
              "api_capi: FAIL: sizeof(ArcheChemParams) = %zu, offsetof("
              "saha_nonthermal_tol, mass_per_h, integrator, grain_balance, "
              "photo_reverse_field, h2heat_ncr, solver, substep_eps, check_dlog_y, "
              "check_dlog_T, check_T_min, check_dlog_T_cold, check_dlog_y_HD, "
              "cont_emission, cont_escape, lw_cross_shield, photo_reverse_levels, "
              "hd_cooling, dplus_h2_rate) = %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu, %zu "
              "(expected 256, 144, 152, 156, 160, 164, 168, 172, 176, 192, 200, 208, "
              "216, 224, 232, 236, 240, 244, 248, 252)\n",
              sizeof(ArcheChemParams),
              offsetof(ArcheChemParams, saha_nonthermal_tol),
              offsetof(ArcheChemParams, mass_per_h),
              offsetof(ArcheChemParams, integrator),
              offsetof(ArcheChemParams, grain_balance),
              offsetof(ArcheChemParams, photo_reverse_field),
              offsetof(ArcheChemParams, h2heat_ncr),
              offsetof(ArcheChemParams, solver),
              offsetof(ArcheChemParams, substep_eps),
              offsetof(ArcheChemParams, check_dlog_y),
              offsetof(ArcheChemParams, check_dlog_T),
              offsetof(ArcheChemParams, check_T_min),
              offsetof(ArcheChemParams, check_dlog_T_cold),
              offsetof(ArcheChemParams, check_dlog_y_HD),
              offsetof(ArcheChemParams, cont_emission),
              offsetof(ArcheChemParams, cont_escape),
              offsetof(ArcheChemParams, lw_cross_shield),
              offsetof(ArcheChemParams, photo_reverse_levels),
              offsetof(ArcheChemParams, hd_cooling),
              offsetof(ArcheChemParams, dplus_h2_rate));
      return 1;
    }
    // ArcheChemFullRates: 368 bytes before check_fallbacks and check_fallbacks_failed were
    // appended after last_failure_run_h (offset 360); 376 now. Same kind of ABI change.
    if (sizeof(ArcheChemFullRates) != 376 ||
        offsetof(ArcheChemFullRates, rejections_by_reason) != 300 ||
        offsetof(ArcheChemFullRates, last_failure_run_h) != 360 ||
        offsetof(ArcheChemFullRates, check_fallbacks) != 368 ||
        offsetof(ArcheChemFullRates, check_fallbacks_failed) != 372) {
      fprintf(stderr,
              "api_capi: FAIL: sizeof(ArcheChemFullRates) = %zu, offsetof(rejections_by_reason, "
              "last_failure_run_h, check_fallbacks, check_fallbacks_failed) = %zu, %zu, %zu, %zu "
              "(expected 376, 300, 360, 368, 372)\n",
              sizeof(ArcheChemFullRates), offsetof(ArcheChemFullRates, rejections_by_reason),
              offsetof(ArcheChemFullRates, last_failure_run_h),
              offsetof(ArcheChemFullRates, check_fallbacks),
              offsetof(ArcheChemFullRates, check_fallbacks_failed));
      return 1;
    }
  } else {
    fprintf(stderr,
            "api_capi: note: not a 64-bit ABI (sizeof(void*) = %zu); the "
            "ArcheChemParams and ArcheChemFullRates layout checks are skipped\n",
            sizeof(void*));
  }

  // The three model choices: arche_chem_params_init sets the C++ defaults.
  {
    ArcheChemParams d;
    arche_chem_params_init(&d);
    if (d.grain_balance != ARCHE_GRAIN_BALANCE_EMITTER_FIELD ||
        d.photo_reverse_field != ARCHE_PHOTO_REVERSE_FIELD_MIX ||
        d.h2heat_ncr != ARCHE_H2HEAT_NCR_CASCADE) {
      fprintf(stderr,
              "api_capi: FAIL: arche_chem_params_init set grain_balance %d, "
              "photo_reverse_field %d, h2heat_ncr %d (expected %d, %d, %d)\n",
              d.grain_balance, d.photo_reverse_field, d.h2heat_ncr,
              ARCHE_GRAIN_BALANCE_EMITTER_FIELD, ARCHE_PHOTO_REVERSE_FIELD_MIX,
              ARCHE_H2HEAT_NCR_CASCADE);
      return 1;
    }
  }

  // ── Primordial ─────────────────────────────────────────────────────────--
  ArchePrimTable* ptbl = arche_prim_table_load(prim_table);
  if (!ptbl) {
    fprintf(stderr, "api_capi: FAIL: prim table load failed: %s\n",
            arche_last_error());
    return 1;
  }
  ArchePrimCell* pcell = arche_prim_cell_create();

  ArchePrimState ps;
  for (int i = 0; i < ARCHE_PRIM_NSP; ++i) ps.y[i] = 0.0;
  ps.y[0] = 1.0 - 1.0e-4;  /* H  */
  ps.y[2] = 1.0e-4;        /* e- */
  ps.y[3] = 1.0e-4;        /* H+ */
  ps.y[7] = 8.33e-2;       /* He (yHe) */
  ps.nH = 1.0e4;
  ps.T_K = 200.0;
  ps.mu = 1.22;
  ps.gamma = 5.0 / 3.0;
  arche_prim_cell_set_state(pcell, &ps);

  ArcheChemParams pp;
  arche_chem_params_init(&pp); /* library defaults; T_rad must still be set */
  pp.T_rad = 2.725;
  ArcheChemShielding psh;
  arche_chem_shielding_init(&psh); /* esc_cnt = 1.0 (optically thin) etc. */
  psh.zeta = 1.0e-17;

  ArcheChemFullRates pr;
  rc = arche_chem_full_step_prim(pcell, 1.0e8, &pp, &psh, ptbl, &pr);
  if (rc != ARCHE_OK) {
    fprintf(stderr, "api_capi: FAIL: prim step error %d: %s\n", rc,
            arche_last_error());
    return 1;
  }
  printf("[prim ] L_net=%.6e  Gam_CR=%.6e  solver_failed=%d\n", pr.Lambda_net,
         pr.Gamma_CR, pr.solver_failed);
  if (pr.solver_failed) {
    fprintf(stderr, "api_capi: FAIL: prim step solver_failed\n");
    return 1;
  }
  // A value outside the three model choices, below or above each range, is
  // refused for every model, the primordial one included (which does not read
  // grain_balance or photo_reverse_field), and leaves the cell unchanged.
  {
    const int G = ARCHE_GRAIN_BALANCE_TGAS_FIELD, P = ARCHE_PHOTO_REVERSE_FIELD_TGAS,
              H = ARCHE_H2HEAT_NCR_OMUKAI2000;
    // {1, P, H}: omukai2005, disabled as a choice.
    const int bad[7][3] = {{-1, P, H}, {1, P, H},  {3, P, H}, {G, -1, H},
                           {G, 2, H},  {G, P, -1}, {G, P, 5}};
    ArchePrimState before;
    arche_prim_cell_get_state(pcell, &before);
    for (int k = 0; k < 7; ++k) {
      ArcheChemParams bp = pp;
      bp.grain_balance = bad[k][0];
      bp.photo_reverse_field = bad[k][1];
      bp.h2heat_ncr = bad[k][2];
      ArcheChemFullRates br;
      int rcb = arche_chem_full_step_prim(pcell, 1.0e8, &bp, &psh, ptbl, &br);
      ArchePrimState after;
      arche_prim_cell_get_state(pcell, &after);
      if (rcb != ARCHE_ERR_INVALID_ARGUMENT ||
          memcmp(&before, &after, sizeof before) != 0) {
        fprintf(stderr,
                "api_capi: FAIL: model choices (%d, %d, %d) gave status %d "
                "or changed the cell\n",
                bad[k][0], bad[k][1], bad[k][2], rcb);
        return 1;
      }
    }
  }

  // Hm_photodetach: the initialiser sets 1, and with J_LW21 > 0 the value
  // reaches the step (no H- detachment at 0 leaves more H- than the flat
  // spectrum at 1; the same input state and a fresh cell for both).  Layout of
  // the struct on 64-bit ABIs: Hm_photodetach is the appended last field (the
  // earlier fields keep their offsets; E_X_eV at 104).
  {
    if (sizeof(void*) == 8 &&
        (sizeof(ArcheChemShielding) != 120 || offsetof(ArcheChemShielding, E_X_eV) != 104 ||
         offsetof(ArcheChemShielding, Hm_photodetach) != 112)) {
      fprintf(stderr, "api_capi: FAIL: ArcheChemShielding layout %zu bytes, E_X_eV at %zu, Hm_photodetach at %zu\n",
              sizeof(ArcheChemShielding), offsetof(ArcheChemShielding, E_X_eV),
              offsetof(ArcheChemShielding, Hm_photodetach));
      return 1;
    }
    ArcheChemShielding hsh;
    arche_chem_shielding_init(&hsh);
    if (hsh.Hm_photodetach != 1.0) {
      fprintf(stderr, "api_capi: FAIL: Hm_photodetach default %g, expected 1\n",
              hsh.Hm_photodetach);
      return 1;
    }
    hsh.J_LW21 = 1.0e5; /* k_H- = 1.1e-5 s^-1, comparable to H- + H at n_H = 1e4 cm^-3 */
    double y_hm[2];
    for (int k = 0; k < 2; ++k) {
      ArchePrimCell* hcell = arche_prim_cell_create(); /* fresh cell: no step history */
      arche_prim_cell_set_state(hcell, &ps);
      hsh.Hm_photodetach = (k == 0) ? 1.0 : 0.0;
      ArcheChemFullRates hr;
      int rch = arche_chem_full_step_prim(hcell, 1.0e10, &pp, &hsh, ptbl, &hr);
      ArchePrimState hs;
      arche_prim_cell_get_state(hcell, &hs);
      arche_prim_cell_free(hcell);
      if (rch != ARCHE_OK || hr.solver_failed) {
        fprintf(stderr, "api_capi: FAIL: Hm_photodetach step status %d\n", rch);
        return 1;
      }
      y_hm[k] = hs.y[6]; /* H- */
    }
    printf("[prim ] y(H-) with Hm_photodetach 1 / 0: %.6e / %.6e\n", y_hm[0], y_hm[1]);
    if (!(y_hm[1] > 1.1 * y_hm[0])) {
      fprintf(stderr, "api_capi: FAIL: Hm_photodetach does not reach the step\n");
      return 1;
    }
  }

  // The integrator and continuum options through the C API: defaults are the
  // C++ ones; per_species_substep and cont_emission = abundances run on the
  // primordial cell (no CR: per_species_substep needs J_LW21 = 0 only); a value
  // outside the enums is refused.
  if (pp.solver != ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE ||
      pp.cont_emission != ARCHE_CONT_EMISSION_MODEL_DEFAULT ||
      pp.cont_escape != ARCHE_CONT_ESCAPE_MODEL_DEFAULT ||
      pp.lw_cross_shield != ARCHE_LW_CROSS_SHIELD_WG11 ||
      pp.photo_reverse_levels != ARCHE_PHOTO_REVERSE_LEVELS_POPULATIONS ||
      pp.hd_cooling != ARCHE_HD_COOLING_NCR ||
      pp.dplus_h2_rate != ARCHE_DPLUS_H2_RATE_GA08 ||
      !(pp.substep_eps > 0.0) || !(pp.substep_max_n_nuclei > 0.0) ||
      pp.check_dlog_y != 0.05 || pp.check_dlog_T != 0.005 || pp.check_T_min != 1000.0 ||
      pp.check_dlog_T_cold != 0.02 || pp.check_dlog_y_HD != 0.025) {
    fprintf(stderr, "api_capi: FAIL: solver/continuum defaults\n");
    return 1;
  }
  {
    ArcheChemParams sp = pp;
    sp.solver = ARCHE_SOLVER_PER_SPECIES_SUBSTEP;
    sp.cont_emission = ARCHE_CONT_EMISSION_ABUNDANCES;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    printf("[prim ] per_species_substep + abundances: rc=%d L_net=%.6e failed=%d\n",
           rc, pr.Lambda_net, pr.solver_failed);
    if (rc != ARCHE_OK || pr.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: per_species_substep step: %d %s\n", rc,
              arche_last_error());
      return 1;
    }
    sp.solver = ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE;
    sp.cont_emission = ARCHE_CONT_EMISSION_ABUNDANCES_TAU;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    printf("[prim ] abundances_tau: rc=%d L_net=%.6e failed=%d\n", rc, pr.Lambda_net,
           pr.solver_failed);
    if (rc != ARCHE_OK || pr.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: abundances_tau step: %d %s\n", rc,
              arche_last_error());
      return 1;
    }
    sp.solver = ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED;
    sp.cont_emission = ARCHE_CONT_EMISSION_LTE_TABLE;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    printf("[prim ] backward_euler_one_step_checked: rc=%d L_net=%.6e failed=%d fallbacks=%d\n",
           rc, pr.Lambda_net, pr.solver_failed, pr.check_fallbacks);
    if (rc != ARCHE_OK || pr.solver_failed ||
        (pr.check_fallbacks != 0 && pr.check_fallbacks != 1) ||
        pr.check_fallbacks_failed != 0) {
      fprintf(stderr, "api_capi: FAIL: backward_euler_one_step_checked step: %d %s\n", rc,
              arche_last_error());
      return 1;
    }
    sp.check_dlog_y = 0.0;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: check_dlog_y = 0 gave rc %d\n", rc);
      return 1;
    }
    sp.check_dlog_y = pp.check_dlog_y;
    sp.check_T_min = -1.0;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: check_T_min = -1 gave rc %d\n", rc);
      return 1;
    }
    sp.check_T_min = 0.0;  // valid: the T criterion at every T
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_OK) {
      fprintf(stderr, "api_capi: FAIL: check_T_min = 0 gave rc %d\n", rc);
      return 1;
    }
    sp.check_T_min = pp.check_T_min;
    sp.check_dlog_T_cold = 0.0;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: check_dlog_T_cold = 0 gave rc %d\n", rc);
      return 1;
    }
    sp.check_dlog_T_cold = pp.check_dlog_T_cold;
    sp.check_dlog_y_HD = -1.0;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: check_dlog_y_HD = -1 gave rc %d\n", rc);
      return 1;
    }
    sp.check_dlog_y_HD = pp.check_dlog_y_HD;
    sp.solver = 7;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: solver = 7 gave rc %d\n", rc);
      return 1;
    }
    sp.solver = ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE;
    sp.cont_emission = 5;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: cont_emission = 5 gave rc %d\n", rc);
      return 1;
    }
    sp.cont_emission = ARCHE_CONT_EMISSION_LTE_TABLE;
    sp.cont_escape = ARCHE_CONT_ESCAPE_SMOOTH;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_OK || pr.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: cont_escape = smooth step: %d %s\n", rc,
              arche_last_error());
      return 1;
    }
    sp.cont_escape = 5;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: cont_escape = 5 gave rc %d\n", rc);
      return 1;
    }
    /* The default of arche_chem_params_init (MODEL_DEFAULT) is SMOOTH on the primordial
       cell, bit for bit, and differs from STEP (the earlier default, also what a
       zero-filled field gives) where tau_cnt > 0: n_H = 1e16 cm^-3, 5000 K. */
    {
      ArchePrimState ds = ps;
      ds.nH = 1.0e16;
      ds.T_K = 5000.0;
      ArcheChemShielding dsh = psh;
      dsh.zeta = 0.0;
      dsh.cnt_column = 1.0e2; /* g cm^-2 */
      ArcheChemFullRates rd, rs, rt;
      ArcheChemParams q = pp;
      int rcs[3];
      const int laws[3] = {ARCHE_CONT_ESCAPE_MODEL_DEFAULT, ARCHE_CONT_ESCAPE_SMOOTH,
                           ARCHE_CONT_ESCAPE_STEP};
      ArcheChemFullRates* outs[3] = {&rd, &rs, &rt};
      for (int k = 0; k < 3; ++k) {
        q.cont_escape = laws[k];
        ArchePrimCell* dcell = arche_prim_cell_create(); /* fresh: no step history */
        arche_prim_cell_set_state(dcell, &ds);
        rcs[k] = arche_chem_full_step_prim(dcell, 1.0e2, &q, &dsh, ptbl, outs[k]);
        arche_prim_cell_free(dcell);
      }
      if (pp.cont_escape != ARCHE_CONT_ESCAPE_MODEL_DEFAULT || rcs[0] != ARCHE_OK ||
          rcs[1] != ARCHE_OK || rcs[2] != ARCHE_OK || rd.solver_failed ||
          !(rd.tau_cnt > 0.0) || rd.esc_cnt != rs.esc_cnt ||
          rd.Lambda_net != rs.Lambda_net || rt.esc_cnt == rs.esc_cnt) {
        fprintf(stderr,
                "api_capi: FAIL: cont_escape default vs smooth/step: rc %d %d %d, tau "
                "%.3e, esc %.6e %.6e %.6e\n",
                rcs[0], rcs[1], rcs[2], rd.tau_cnt, rd.esc_cnt, rs.esc_cnt, rt.esc_cnt);
        return 1;
      }
      printf("[prim ] cont_escape at tau_cnt = %.3e: default esc %.6e = smooth, step %.6e\n",
             rd.tau_cnt, rd.esc_cnt, rt.esc_cnt);
    }
    sp.cont_escape = ARCHE_CONT_ESCAPE_STEP;
    sp.lw_cross_shield = ARCHE_LW_CROSS_SHIELD_NONE;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_OK || pr.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: lw_cross_shield = none step: %d %s\n", rc,
              arche_last_error());
      return 1;
    }
    sp.lw_cross_shield = 3;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: lw_cross_shield = 3 gave rc %d\n", rc);
      return 1;
    }
    sp.lw_cross_shield = ARCHE_LW_CROSS_SHIELD_WG11;
    sp.photo_reverse_levels = ARCHE_PHOTO_REVERSE_LEVELS_LTE;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_OK || pr.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: photo_reverse_levels = lte step: %d %s\n", rc,
              arche_last_error());
      return 1;
    }
    sp.photo_reverse_levels = 3;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: photo_reverse_levels = 3 gave rc %d\n", rc);
      return 1;
    }
    sp.photo_reverse_levels = ARCHE_PHOTO_REVERSE_LEVELS_POPULATIONS;
    // hd_cooling: both forms run on a cell with HD and give a different HD cooling; 2 is
    // refused.
    {
      ArchePrimState hs = ps;
      const int forms[2] = {ARCHE_HD_COOLING_NCR, ARCHE_HD_COOLING_LIPOVKA2005};
      double lam[2] = {0.0, 0.0};
      int k;
      hs.y[12] = 1.0e-5; /* HD */
      hs.y[0] -= 1.0e-5;
      for (k = 0; k < 2; ++k) {
        sp.hd_cooling = forms[k];
        arche_prim_cell_set_state(pcell, &hs);
        rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
        if (rc != ARCHE_OK || pr.solver_failed) {
          fprintf(stderr, "api_capi: FAIL: hd_cooling = %d step: %d %s\n", forms[k], rc,
                  arche_last_error());
          return 1;
        }
        lam[k] = pr.Lambda_HD;
      }
      if (lam[0] == lam[1]) {
        fprintf(stderr, "api_capi: FAIL: hd_cooling has no effect: Lambda_HD %.17g\n", lam[0]);
        return 1;
      }
      printf("[prim ] hd_cooling: Lambda_HD ncr %.6e, lipovka2005 %.6e\n", lam[0], lam[1]);
    }
    sp.hd_cooling = ARCHE_HD_COOLING_NCR;
    // dplus_h2_rate: the four choices run on a cold cell (50 K) with D+, H2 and HD and give
    // y(HD) increasing with the rate coefficient, 1.46e-9 (ga08 at 50 K) < 1.5e-9
    // (faure2024) < 1.6e-9 (constant) < 2.1e-9 (langevin); 4 is refused.
    {
      ArchePrimState ds = ps;
      const int forms[4] = {ARCHE_DPLUS_H2_RATE_GA08, ARCHE_DPLUS_H2_RATE_FAURE2024,
                            ARCHE_DPLUS_H2_RATE_CONSTANT, ARCHE_DPLUS_H2_RATE_LANGEVIN};
      double yhd[4] = {0.0, 0.0, 0.0, 0.0};
      int k;
      ds.T_K = 50.0;
      ds.y[1] = 1.0e-3;  /* H2 */
      ds.y[13] = 1.0e-6; /* D+ */
      ds.y[2] += 1.0e-6; /* e- (neutral) */
      ds.y[12] = 1.0e-9; /* HD */
      ds.y[0] -= 2.0e-3 + 1.0e-9;
      for (k = 0; k < 4; ++k) {
        ArchePrimState out;
        sp.dplus_h2_rate = forms[k];
        arche_prim_cell_set_state(pcell, &ds);
        rc = arche_chem_full_step_prim(pcell, 1.0e5, &sp, &psh, ptbl, &pr);
        if (rc != ARCHE_OK || pr.solver_failed) {
          fprintf(stderr, "api_capi: FAIL: dplus_h2_rate = %d step: %d %s\n", forms[k], rc,
                  arche_last_error());
          return 1;
        }
        arche_prim_cell_get_state(pcell, &out);
        yhd[k] = out.y[12];
      }
      if (!(yhd[0] < yhd[1] && yhd[1] < yhd[2] && yhd[2] < yhd[3])) {
        fprintf(stderr, "api_capi: FAIL: dplus_h2_rate: y(HD) %.17g %.17g %.17g %.17g\n",
                yhd[0], yhd[1], yhd[2], yhd[3]);
        return 1;
      }
      printf("[prim ] dplus_h2_rate: y(HD) ga08 %.6e, faure2024 %.6e, constant %.6e, langevin %.6e\n",
             yhd[0], yhd[1], yhd[2], yhd[3]);
    }
    sp.dplus_h2_rate = 4;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: dplus_h2_rate = 4 gave rc %d\n", rc);
      return 1;
    }
    sp.dplus_h2_rate = ARCHE_DPLUS_H2_RATE_GA08;
    sp.hd_cooling = 2;
    arche_prim_cell_set_state(pcell, &ps);
    rc = arche_chem_full_step_prim(pcell, 1.0e8, &sp, &psh, ptbl, &pr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: hd_cooling = 2 gave rc %d\n", rc);
      return 1;
    }
  }

  arche_prim_cell_free(pcell);
  arche_prim_table_free(ptbl);

  // ── Metal+grain ────────────────────────────────────────────────────────--
  ArcheMetalTable* mtbl = arche_metal_table_load(metal_table);
  if (!mtbl) {
    fprintf(stderr, "api_capi: FAIL: metal table load failed: %s\n",
            arche_last_error());
    return 1;
  }
  ArcheMetalCell* mcell = arche_metal_cell_create();

  ArcheMetalState ms;
  for (int i = 0; i < ARCHE_METAL_NSP; ++i) ms.y[i] = 0.0;
  ms.y[0] = 1.0 - 1.0e-6;  /* H  */
  ms.y[2] = 1.0e-6;        /* e- */
  ms.y[3] = 1.0e-6;        /* H+ */
  ms.y[7] = 8.33e-2;       /* He */
  ms.nH = 1.0e8;
  ms.T_K = 500.0;
  ms.mu = 1.27;
  ms.gamma = 5.0 / 3.0;
  arche_metal_cell_set_state(mcell, &ms);

  ArcheChemParams mp;
  arche_chem_params_init(&mp);
  mp.T_rad = 2.725;
  mp.T_gr_K = 500.0;
  mp.Z_metal = 1.0e-3;
  ArcheChemShielding msh;
  arche_chem_shielding_init(&msh);
  msh.zeta = 1.0e-17;

  ArcheChemFullRates mr;
  rc = arche_chem_full_step_metal(mcell, 1.0e3, &mp, &msh, mtbl, &mr);
  if (rc != ARCHE_OK) {
    fprintf(stderr, "api_capi: FAIL: metal step error %d: %s\n", rc,
            arche_last_error());
    return 1;
  }
  printf("[metal] L_net=%.6e  Gam_CR=%.6e  T_gr=%.3f  solver_failed=%d\n",
         mr.Lambda_net, mr.Gamma_CR, mr.T_gr_K, mr.solver_failed);
  if (mr.solver_failed) {
    fprintf(stderr, "api_capi: FAIL: metal step solver_failed\n");
    return 1;
  }
  const double metal_default_cooling = mr.Lambda_net;
  // backward_euler_one_step_checked is refused for the grain models.
  {
    ArcheChemParams mq = mp;
    mq.solver = ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED;
    arche_metal_cell_set_state(mcell, &ms);
    rc = arche_chem_full_step_metal(mcell, 1.0e3, &mq, &msh, mtbl, &mr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: metal backward_euler_one_step_checked gave rc %d\n", rc);
      return 1;
    }
  }
  // Both continuum escape laws are available with the grain mixture.
  {
    ArcheChemParams mq = mp;
    mq.cont_emission = ARCHE_CONT_EMISSION_ABUNDANCES_TAU;
    for (int law = ARCHE_CONT_ESCAPE_STEP; law <= ARCHE_CONT_ESCAPE_SMOOTH; ++law) {
      mq.cont_escape = law;
      arche_metal_cell_set_state(mcell, &ms);
      rc = arche_chem_full_step_metal(mcell, 1.0e3, &mq, &msh, mtbl, &mr);
      if (rc != ARCHE_OK || mr.solver_failed || mr.Lambda_net == metal_default_cooling) {
        fprintf(stderr, "api_capi: FAIL: mixture with escape law %d: rc=%d, L_net=%g (default %g)\n",
                law, rc, mr.Lambda_net, metal_default_cooling);
        return 1;
      }
    }
    mq.cont_emission = ARCHE_CONT_EMISSION_ABUNDANCES;
    rc = arche_chem_full_step_metal(mcell, 1.0e3, &mq, &msh, mtbl, &mr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) return 1;
  }
  // With the metal LTE table, MODEL_DEFAULT and STEP are accepted.
  {
    ArcheChemParams mq = mp;
    mq.cont_escape = ARCHE_CONT_ESCAPE_MODEL_DEFAULT;
    arche_metal_cell_set_state(mcell, &ms);
    rc = arche_chem_full_step_metal(mcell, 1.0e3, &mq, &msh, mtbl, &mr);
    if (rc != ARCHE_OK || mr.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: metal cont_escape = model_default gave rc %d\n", rc);
      return 1;
    }
  }
  {
    ArcheChemParams mq = mp;
    mq.cont_escape = ARCHE_CONT_ESCAPE_SMOOTH;
    arche_metal_cell_set_state(mcell, &ms);
    rc = arche_chem_full_step_metal(mcell, 1.0e3, &mq, &msh, mtbl, &mr);
    if (rc != ARCHE_ERR_INVALID_ARGUMENT) {
      fprintf(stderr, "api_capi: FAIL: metal cont_escape = smooth gave rc %d\n", rc);
      return 1;
    }
  }

  arche_metal_cell_free(mcell);
  arche_metal_table_free(mtbl);

  // ── Runtime model dispatch: select each model at runtime, one path ──────
  {
    ArcheModel models[2] = {ARCHE_MODEL_PRIM, ARCHE_MODEL_METAL};
    const char* tables[2] = {prim_table, metal_table};
    double dts[2] = {1.0e8, 1.0e3};
    for (int mi = 0; mi < 2; ++mi) {
      ArcheTable* t = arche_table_load(models[mi], tables[mi]);
      if (!t) {
        fprintf(stderr, "api_capi: FAIL: dispatch table load failed: %s\n",
                arche_last_error());
        return 1;
      }
      ArcheCell* c = arche_cell_create(models[mi]);
      int nsp = arche_cell_nsp(c);
      double* y = arche_cell_y(c);
      for (int i = 0; i < nsp; ++i) y[i] = 0.0;
      y[0] = (models[mi] == ARCHE_MODEL_PRIM) ? 1.0 - 1.0e-4 : 1.0 - 1.0e-6;
      y[2] = (models[mi] == ARCHE_MODEL_PRIM) ? 1.0e-4 : 1.0e-6;
      y[3] = y[2];
      y[7] = 8.33e-2; /* yHe */
      arche_cell_set_scalars(c, (models[mi] == ARCHE_MODEL_PRIM) ? 1.0e4 : 1.0e8,
                             (models[mi] == ARCHE_MODEL_PRIM) ? 200.0 : 500.0,
                             (models[mi] == ARCHE_MODEL_PRIM) ? 1.22 : 1.27,
                             5.0 / 3.0);
      ArcheChemParams dp;
      arche_chem_params_init(&dp);
      dp.T_rad = 2.725;
      if (models[mi] == ARCHE_MODEL_METAL) {
        dp.T_gr_K = 500.0;
        dp.Z_metal = 1.0e-3;
      }
      ArcheChemShielding dsh;
      arche_chem_shielding_init(&dsh);
      dsh.zeta = 1.0e-17;
      ArcheChemFullRates dr;
      int rc2 = arche_chem_full_step(c, dts[mi], &dp, &dsh, t, &dr);
      if (rc2 != ARCHE_OK) {
        fprintf(stderr, "api_capi: FAIL: dispatch step error %d: %s\n", rc2,
                arche_last_error());
        return 1;
      }
      printf("[disp %-5s] nsp=%d  L_net=%.6e  solver_failed=%d\n",
             (models[mi] == ARCHE_MODEL_PRIM) ? "prim" : "metal", nsp,
             dr.Lambda_net, dr.solver_failed);
      if (dr.solver_failed) {
        fprintf(stderr, "api_capi: FAIL: dispatch step solver_failed\n");
        return 1;
      }
      arche_cell_free(c);
      arche_table_free(t);
    }
  }

  // ── Registry-backed, name-selected models (species metadata) ────────────--
  // Drive every registered model by name through the type-erased handle,
  // reading its species count + names (host stays N_sp-independent).
  {
    printf("[reg  ] %d models:", arche_model_count());
    for (int i = 0; i < arche_model_count(); ++i)
      printf(" %s", arche_model_registry_name(i));
    printf("\n");

    for (int mi = 0; mi < arche_model_count(); ++mi) {
      const char* nm = arche_model_registry_name(mi);
      int is_metal = (strcmp(nm, "Nakauchi2021") == 0 ||
                      strcmp(nm, "Nakauchi2021_Minimal") == 0);
      const char* tbl_path = is_metal ? metal_table : prim_table;

      ArcheModelRuntime* m = arche_model_create(nm, tbl_path);
      if (!m) {
        fprintf(stderr, "api_capi: FAIL: model_create('%s') failed: %s\n", nm,
                arche_last_error());
        return 1;
      }
      int nsp = arche_model_n_species(m);
      const char* const* names = arche_model_species(m);
      printf("[model] %-20s nsp=%2d  species=[", arche_model_name(m), nsp);
      for (int i = 0; i < nsp; ++i) printf("%s%s", i ? "," : "", names[i]);
      printf("]\n");

      ArcheModelCell* c = arche_model_cell_create(m);
      double* y = arche_model_cell_y(c);
      for (int i = 0; i < nsp; ++i) y[i] = 0.0;
      y[0] = is_metal ? 1.0 - 1.0e-6 : 1.0 - 1.0e-4;  /* H  (index 0) */
      y[2] = is_metal ? 1.0e-6 : 1.0e-4;              /* e- (index 2) */
      y[3] = y[2];                                    /* H+ (index 3) */
      y[7] = 8.33e-2;                                 /* He (index 7) */
      arche_model_cell_set_scalars(c, is_metal ? 1.0e8 : 1.0e4,
                                   is_metal ? 500.0 : 200.0,
                                   is_metal ? 1.27 : 1.22, 5.0 / 3.0);

      {
        double mu = arche_model_mu_from_y(c);
        double gamma = arche_model_gamma_from_y(c, is_metal ? 500.0 : 200.0);
        if (!isnan(arche_model_gamma_from_y(c, 0.0)) ||
            !isnan(arche_model_gamma_from_y(c, -100.0)) ||
            !isnan(arche_model_gamma_from_y(c, NAN)) ||
            !isnan(arche_model_gamma_from_y(c, INFINITY)) ||
            !isnan(arche_model_gamma_from_y(c, -INFINITY)) ||
            !isnan(arche_model_e_from_T(c, 0.0)) ||
            !isnan(arche_model_e_from_T(c, -100.0)) ||
            !isnan(arche_model_e_from_T(c, NAN)) ||
            !isnan(arche_model_e_from_T(c, INFINITY))) {
          fprintf(stderr,
                  "api_capi: FAIL: gamma or e accepted invalid temperature for "
                  "'%s'\n",
                  nm);
          return 1;
        }
        const double k_B = 1.380649e-16;
        const double m_p = 1.672621926e-24;
        const double T0 = is_metal ? 500.0 : 200.0;
        double e_cgs = arche_model_e_from_T(c, T0);
        double recovered = arche_model_T_from_e(c, e_cgs);
        /* de/dT is the heat capacity at constant volume of gamma,
           k_B / ((gamma - 1) mu m_p): central difference, relative step 1e-4. */
        const double h = 1.0e-4 * T0;
        const double dedT = (arche_model_e_from_T(c, T0 + h) -
                             arche_model_e_from_T(c, T0 - h)) / (2.0 * h);
        const double c_V = k_B / ((gamma - 1.0) * mu * m_p);
        if (!isfinite(mu) || !isfinite(gamma) || !isfinite(e_cgs) ||
            fabs(recovered - T0) / T0 > 1.0e-12 ||
            fabs(dedT / c_V - 1.0) > 1.0e-6) {
          fprintf(stderr, "api_capi: FAIL: thermo query failed for '%s'\n", nm);
          return 1;
        }
        arche_model_cell_reset(c);
      }

      ArcheChemParams gp;
      arche_chem_params_init(&gp);
      gp.T_rad = 2.725;
      gp.T_gr_K = 500.0;  /* required > 0 for metal; ignored otherwise */
      gp.Z_metal = is_metal ? 1.0e-3 : 0.0;
      ArcheChemShielding gsh;
      arche_chem_shielding_init(&gsh);
      gsh.zeta = 1.0e-17;

      /* Mass per H nucleus: the default, the two values of the queries, the
         rejection of other values (queries: NaN; step:
         ARCHE_ERR_INVALID_ARGUMENT), and a Composition step. */
      {
        const double T0 = is_metal ? 500.0 : 200.0;
        const double mk = arche_model_mass_per_h(c, ARCHE_MASS_PER_H_CONSTANT);
        const double mc =
            arche_model_mass_per_h(c, ARCHE_MASS_PER_H_COMPOSITION);
        /* sum_i A_i y_i of the state above: H 1, H+ 1, He 4, e- 0. */
        const double hand = y[0] + y[3] + 4.0 * y[7];
        if (gp.mass_per_h != ARCHE_MASS_PER_H_CONSTANT ||
            mk != 1.0 + 4.0 * 8.33e-2 || fabs(mc - hand) > 1.0e-14 * hand ||
            arche_model_mu_from_y_mass_per_h(c, ARCHE_MASS_PER_H_CONSTANT) !=
                arche_model_mu_from_y(c) ||
            fabs(arche_model_mu_from_y_mass_per_h(
                     c, ARCHE_MASS_PER_H_COMPOSITION) -
                 arche_model_mu_from_y(c) * mc / mk) >
                1.0e-15 * arche_model_mu_from_y(c)) {
          fprintf(stderr, "api_capi: FAIL: mass per H queries for '%s'\n", nm);
          return 1;
        }
        const double e_k = arche_model_e_from_T(c, T0);
        const double e_c =
            arche_model_e_from_T_mass_per_h(c, T0, ARCHE_MASS_PER_H_COMPOSITION);
        const double T_c =
            arche_model_T_from_e_mass_per_h(c, e_c, ARCHE_MASS_PER_H_COMPOSITION);
        if (arche_model_e_from_T_mass_per_h(c, T0, ARCHE_MASS_PER_H_CONSTANT) !=
                e_k ||
            fabs(e_c - e_k * mk / mc) > 1.0e-15 * e_k ||
            fabs(T_c - T0) / T0 > 1.0e-12) {
          fprintf(stderr,
                  "api_capi: FAIL: Composition T -> e -> T for '%s'\n", nm);
          return 1;
        }
        if (!isnan(arche_model_mass_per_h(c, 2)) ||
            !isnan(arche_model_mu_from_y_mass_per_h(c, -1)) ||
            !isnan(arche_model_gamma_from_y_mass_per_h(c, T0, 2)) ||
            !isnan(arche_model_T_from_e_mass_per_h(c, e_c, 2)) ||
            !isnan(arche_model_e_from_T_mass_per_h(c, T0, 2)) ||
            !isnan(arche_model_mass_per_h(NULL, ARCHE_MASS_PER_H_CONSTANT))) {
          fprintf(stderr,
                  "api_capi: FAIL: mass per H queries accepted an invalid "
                  "argument for '%s'\n",
                  nm);
          return 1;
        }
        ArcheChemParams bp = gp;
        bp.mass_per_h = 2;
        ArcheChemFullRates br;
        int rcb = arche_model_step(m, c, is_metal ? 1.0e3 : 1.0e8, &bp, &gsh,
                                   &br);
        if (rcb != ARCHE_ERR_INVALID_ARGUMENT) {
          fprintf(stderr,
                  "api_capi: FAIL: mass_per_h = 2 gave status %d for '%s'\n",
                  rcb, nm);
          return 1;
        }
        ArcheChemParams cp = gp;
        cp.mass_per_h = ARCHE_MASS_PER_H_COMPOSITION;
        ArcheChemFullRates cr;
        int rcc = arche_model_step(m, c, is_metal ? 1.0e3 : 1.0e8, &cp, &gsh,
                                   &cr);
        if (rcc != ARCHE_OK || cr.solver_failed) {
          fprintf(stderr,
                  "api_capi: FAIL: Composition step for '%s': status %d, "
                  "solver_failed %d\n",
                  nm, rcc, cr.solver_failed);
          return 1;
        }
        printf("[model] %-20s m_H/m_p const=%.6f comp=%.10f\n", nm, mk, mc);
        /* restore the state the default step below starts from */
        for (int i = 0; i < nsp; ++i) y[i] = 0.0;
        y[0] = is_metal ? 1.0 - 1.0e-6 : 1.0 - 1.0e-4;
        y[2] = is_metal ? 1.0e-6 : 1.0e-4;
        y[3] = y[2];
        y[7] = 8.33e-2;
        arche_model_cell_set_scalars(c, is_metal ? 1.0e8 : 1.0e4, T0,
                                     is_metal ? 1.27 : 1.22, 5.0 / 3.0);
        arche_model_cell_reset(c);
      }

      ArcheChemFullRates gr;
      int rc3 = arche_model_step(m, c, is_metal ? 1.0e3 : 1.0e8, &gp, &gsh, &gr);
      if (rc3 != ARCHE_OK) {
        fprintf(stderr, "api_capi: FAIL: model_step('%s') error %d: %s\n", nm, rc3,
                arche_last_error());
        return 1;
      }
      printf("[model] %-20s L_net=%.6e  solver_failed=%d\n", nm, gr.Lambda_net,
             gr.solver_failed);
      if (gr.solver_failed) {
        fprintf(stderr, "api_capi: FAIL: model_step('%s') solver_failed\n", nm);
        return 1;
      }

      arche_model_cell_free(c);
      arche_model_destroy(m);
    }
  }

  // ── Host cells from plain C arrays ─────────────────────────────────────────
  {
    if (sizeof(void*) == 8 &&
        (sizeof(ArcheHostCellF) != 32 || sizeof(ArcheHostCellD) != 48 ||
         sizeof(ArcheChemFullRatesF) != 288 ||
         offsetof(ArcheChemFullRatesF, solver_failed) != 88 ||
         offsetof(ArcheChemFullRatesF, check_fallbacks) != 280)) {
      fprintf(stderr,
              "api_capi: FAIL: sizeof(ArcheHostCellF, ArcheHostCellD, "
              "ArcheChemFullRatesF) = %zu, %zu, %zu (expected 32, 48, 288)\n",
              sizeof(ArcheHostCellF), sizeof(ArcheHostCellD),
              sizeof(ArcheChemFullRatesF));
      return 1;
    }
    ArcheModelRuntime* m =
        arche_model_create("Nakauchi2019_Minimal", prim_table);
    if (!m) {
      fprintf(stderr, "api_capi: FAIL: host cells: model_create: %s\n",
              arche_last_error());
      return 1;
    }
    const int n = arche_model_n_species(m);
    const char* const* names = arche_model_species(m);
    double y0[64];
    float yf0[64];
    for (int i = 0; i < n; ++i) {
      y0[i] = 0.0;
      if (strcmp(names[i], "H") == 0) y0[i] = 1.0 - 2.0 * 1.0e-3 - 2.0e-4;
      if (strcmp(names[i], "H2") == 0) y0[i] = 1.0e-3;
      if (strcmp(names[i], "H+") == 0) y0[i] = 2.0e-4;
      if (strcmp(names[i], "e") == 0) y0[i] = 2.0e-4;
      if (strcmp(names[i], "He") == 0) y0[i] = 8.33e-2;
      yf0[i] = (float)y0[i];
    }
    ArcheChemParams hp;
    arche_chem_params_init(&hp);
    hp.T_rad = 2.725;
    ArcheChemShielding hs;
    arche_chem_shielding_init(&hs);
    hs.zeta = 1.0e-17;
    ArcheModelCell* c1 = arche_model_cell_create(m);
    ArcheModelCell* c2 = arche_model_cell_create(m);
    if (arche_model_cell_matches(m, c1) != 1 ||
        arche_model_cell_matches(m, NULL) != 0) {
      fprintf(stderr, "api_capi: FAIL: arche_model_cell_matches\n");
      return 1;
    }
    // Double: arche_model_step of a registry cell, bit for bit.
    double yd[64];
    memcpy(yd, y0, sizeof(double) * (size_t)n);
    memcpy(arche_model_cell_y(c1), y0, sizeof(double) * (size_t)n);
    arche_model_cell_set_scalars(c1, 1.0e4, 300.0, 1.22, 5.0 / 3.0);
    ArcheChemFullRates r_ref, r_d;
    memset(&r_ref, 0, sizeof r_ref);
    memset(&r_d, 0, sizeof r_d);
    ArcheHostCellD hd = {yd, NULL, 1.0e4, 300.0, 1.22, 5.0 / 3.0};
    if (arche_model_step(m, c1, 1.0e8, &hp, &hs, &r_ref) != ARCHE_OK ||
        arche_model_step_host_d(m, c2, &hd, 1.0e8, &hp, &hs, &r_d) !=
            ARCHE_OK ||
        memcmp(&r_ref, &r_d, sizeof r_ref) != 0 ||
        memcmp(yd, arche_model_cell_y(c1), sizeof(double) * (size_t)n) != 0) {
      fprintf(stderr, "api_capi: FAIL: double host cell != arche_model_step\n");
      return 1;
    }
    // Float: the calls by hand on c1, the host cell on c2.
    float ya[64], yb[64], ta[ARCHE_N_ELEMENT_TOTALS],
        tb[ARCHE_N_ELEMENT_TOTALS];
    memcpy(ya, yf0, sizeof(float) * (size_t)n);
    memcpy(yb, yf0, sizeof(float) * (size_t)n);
    if (arche_model_element_totals_f(m, yf0, ta) != ARCHE_OK) {
      fprintf(stderr, "api_capi: FAIL: element_totals_f: %s\n",
              arche_last_error());
      return 1;
    }
    memcpy(tb, ta, sizeof ta);
    arche_model_cell_reset(c1);
    arche_model_cell_reset(c2);
    ArcheChemFullRatesF r_f;
    ArcheHostCellF hf = {yb, tb, 1.0e4f, 300.0f, 1.22f, 5.0f / 3.0f};
    if (arche_model_cell_set_y_float(m, c1, ya, ta) != ARCHE_OK) {
      fprintf(stderr, "api_capi: FAIL: set_y_float: %s\n", arche_last_error());
      return 1;
    }
    arche_model_cell_set_scalars(c1, 1.0e4, 300.0, 1.22, 5.0 / 3.0);
    if (arche_model_step(m, c1, 1.0e8, &hp, &hs, &r_ref) != ARCHE_OK ||
        arche_model_cell_get_y_float(m, c1, ya, ta) != ARCHE_OK ||
        arche_model_step_host_f(m, c2, &hf, 1.0e8, &hp, &hs, &r_f) !=
            ARCHE_OK ||
        r_f.solver_failed || r_ref.solver_failed) {
      fprintf(stderr, "api_capi: FAIL: float host steps: %s\n",
              arche_last_error());
      return 1;
    }
    double s_nH, s_T, s_mu, s_gamma;
    arche_model_cell_get_scalars(c1, &s_nH, &s_T, &s_mu, &s_gamma);
    if (memcmp(ya, yb, sizeof(float) * (size_t)n) != 0 ||
        memcmp(ta, tb, sizeof ta) != 0 ||
        r_f.Lambda_net != (float)r_ref.Lambda_net ||
        r_f.Lambda_H2 != (float)r_ref.Lambda_H2 ||
        r_f.T_gr_K != (float)r_ref.T_gr_K || hf.mu != (float)s_mu ||
        hf.gamma != (float)s_gamma || r_f.newton_total != r_ref.newton_total ||
        r_f.input_charge_imbalance != r_ref.input_charge_imbalance) {
      fprintf(stderr,
              "api_capi: FAIL: float host cell != set_y_float, step, "
              "get_y_float\n");
      return 1;
    }
    hf.totals = NULL;
    if (arche_model_step_host_f(m, c2, &hf, 1.0e8, &hp, &hs, &r_f) !=
        ARCHE_ERR_NULL) {
      fprintf(stderr, "api_capi: FAIL: float host cell without totals\n");
      return 1;
    }
    printf(
        "[host] Nakauchi2019_Minimal  double = arche_model_step bit for bit; "
        "float = set/get_y_float, rates rounded (L_net %.6e)\n",
        (double)r_f.Lambda_net);
    arche_model_cell_free(c1);
    arche_model_cell_free(c2);
    arche_model_destroy(m);
  }

  printf("api_capi: OK\n");
  return 0;
}
