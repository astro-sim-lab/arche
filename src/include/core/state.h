// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
#include <array>
#include <cmath>
#include <limits>

#include "core/species_index.h"

namespace arche {

enum class SolveFailure {
  none,
  max_iterations,
  stagnation,
  nonfinite,
  singular_jacobian,
  line_search,
  temperature_bracket,
  temperature_iterations,
  projection_rejected,
  invariants_unavailable,
  output_rejected,
  thermal_rejected,
  interval_budget,
  no_progress
};
// Number of SolveFailure values (the size of SolveStatus::rejections_by_reason).
inline constexpr int kSolveFailureCount =
    static_cast<int>(SolveFailure::no_progress) + 1;

struct SolveStatus {
  SolveFailure reason = SolveFailure::none;
  int newton_iterations = 0;  // maximum over inner solves
  int temperature_iterations =
      0;  // steps solved by the fixed-temperature fallback
  int attempted_substeps = 0;
  int accepted_substeps = 0;  // final schedule only; zero on interval failure
  int rejected_substeps = 0;
  int newton_total = 0;
  // Steps solved again with the radiative term at the end state because the start/end
  // mean carried T across T_rad (solve/integrator.h), and how many of those re-solves
  // failed (each refuses its attempt).
  int trad_resolves = 0;
  int trad_resolve_failures = 0;
  SolveFailure last_failure = SolveFailure::none;
  double completed_time = 0.0;
  double internal_step = 0.0;
  double residual_absolute =
      0.0;  // common max |y-y0-h*f(y)|, before projection
  double projection_max_relative = 0.0;
  double residual_norm = 0.0;
  double update_norm = 0.0;
  double temperature_norm = 0.0;
  // Estimated non-thermal shift of y_e at the Saha state (saha_nonthermal_shift);
  // -1 when not evaluated (the check is off, nH is not above ChemParams::saha_threshold_nH,
  // or no non-thermal ionization).
  double saha_nonthermal_shift = -1.0;
  // Net charge of the input, |sum_i q_i y_i| / sum_i |q_i| y_i, and whether the input
  // was neutralised before the first internal step (solve/chemistry.h,
  // chem_integrate_adaptive).
  double input_charge_imbalance = 0.0;
  bool input_neutralized = false;
  // Rejected attempts of the call by cause (index = SolveFailure value).
  std::array<int, kSolveFailureCount> rejections_by_reason{};
  // The attempts rejected for last_failure in a row since the last accepted step, and
  // the width [s] of the first of them; 0 when the call ended with an accepted step.
  // On a call that ended with no_progress, last_failure is the cause of the narrowest
  // refused attempt, and this run shows from which width that cause refused every attempt.
  int last_failure_run = 0;
  double last_failure_run_h = 0.0;
  // ChemParams::integrator = BackwardEulerBDF2: whether the call was handed over to
  // BDF (0 or 1), the BDF steps taken (of them first order), and whether the call went
  // back to backward Euler from BDF (0 or 1).
  int bdf_handovers = 0;
  int bdf_steps = 0;
  int bdf_order1_steps = 0;
  int bdf_returns = 0;
  // ChemSolver::backward_euler_one_step_checked: 1 when the result of the call's one step was discarded (by
  // the a-posteriori check, or because the one step failed) and the call was redone with
  // backward_euler_adaptive, else 0 (summed by the host over its calls this is the fallback count).
  // check_fallbacks_failed is 1 when the cause was a failure of the one step (the subset of
  // check_fallbacks not caused by the check). The other fields of a call that fell back
  // are those of the redo alone (bit for bit as backward_euler_adaptive): the discarded
  // one step's attempts and Newton iterations are not counted, so they understate the
  // work of such a call; its wall time includes them.
  int check_fallbacks = 0;
  int check_fallbacks_failed = 0;
  // ChemSolver::rosenbrock_rodas3: attempts of the call taken with backward_euler_adaptive's pair because the
  // rosenbrock steps stagnated at a jump of the rate function (solve/chemistry.h,
  // kRosStallUlps, kRosStallCycles).  C++ only (not in the C API status).
  int ros_be_attempts = 0;
  // BDF chord residual evaluations, including rejected line-search trials and
  // excluding matrix assembly. The Newton counters include all BDF LU solves.
  int bdf_newton_evaluations = 0;
  // Attempts in the Saha regime (ChemParams::use_saha) taken with the network because the
  // Saha composition was not found. C++ only (not in the C API status).
  int saha_unsolved_attempts = 0;
};

// ---------------------------------------------------------------------------
// ChemState  — single-cell state updated by the chemistry kernel.
//
// Holds only what the kernel needs to read/write per time step.
// Thermodynamic variables that can be derived (rho, p, e) are kept
// in CollapseState (app layer) to avoid redundancy.
// ---------------------------------------------------------------------------
template <int N_sp>
struct ChemState {
  std::array<double, N_sp>
      y{};           // species abundances (dimensionless, relative to nH)
  double nH = 0.0;   // H number density [cm^-3]
  double T_K = 0.0;  // gas temperature [K]
  double mu = 1.0;   // mean molecular weight [m_p]
  double gamma = 5.0 / 3.0;  // adiabatic index
};

// Convenience aliases
using ChemStateZM = ChemState<zero_metal::N_sp>;
using ChemStateMG = ChemState<metal_grain::N_sp>;

// ---------------------------------------------------------------------------
// ChemShielding  — shielding environment pre-computed by the calling code.
//
// For a 1-D collapse app: derived from local Jeans / shielding lengths.
// For a 3-D fluid code:   from RT, TreeCol, or Sobolev approximation.
//
// Every column (Nc_*, cnt_column) is one-sided: from the cell to the edge of the
// region the radiation crosses (the collapse applications: from the centre of a
// core of diameter lambda_J to its edge: L = min(lambda_J / 2, 3 v_D t_eff) for the
// lines, lambda_J / 2 for the continuum, which a velocity gradient does not let escape).
// Every consumer takes it as given: the H2 and HD escape fractions, the LW self-
// and cross-shielding factors and the metal-line optical depths.
//
// zeta already carries the full attenuation factor; the chemistry kernel
// uses this value directly without further reduction.
//
// Metal-only column densities (Nc_CO, Nc_OH, ...) are zero-initialised
// and ignored by the zero_metal network.
// ---------------------------------------------------------------------------
enum class LwSpectrum { Flat, PowerLaw, Blackbody };

struct ChemShielding {
  double zeta = 0.0;   // effective CR ionization rate [s^-1]
  double Nc_H = 0.0;   // H I (atomic H) column density [cm^-2]; LW cross-shielding
  double Nc_H2 = 0.0;  // H2 column density [cm^-2]
  double Nc_HD = 0.0;  // HD column density [cm^-2]
  // One-sided column mass of the continuum, rho*L [g cm^-2], of the cooling, the grain
  // temperature and the photo reverses; 0 (default) = optically thin, where every photo
  // reverse is 0. chem_full_step derives the continuum depth from it at every state it
  // evaluates, tau = (k_gas + k_gr) * cnt_column, esc = tau > 1 ? 1/tau^2 : 1 (models
  // without grains: ChemParams::cont_escape, ContEscape below), solving
  // the grain temperature and tau together (cooling/grain.h grtemp_consistent). A depth
  // built by the caller from a previous step's opacities lags the state by one step and
  // can drive a period-2 oscillation of the grain temperature, so the depth is not an
  // input.
  double cnt_column = 0.0;
  double J_LW21 = 0.0;  // Lyman-Werner intensity [10^-21 erg/s/cm^2/Hz/sr]
                        // Photodissociates H2/HD and photodetaches H-.
                        // 0.0 = no LW field (default).
  // H- photodetachment rate relative to that of a spectrum flat in J_nu from 0.74 to
  // 13.6 eV with the same J_LW21 (the default, 1).  k_H- = 1.1e-10 J_LW21 Hm_photodetach
  // [s^-1]; kinetics/lw_spectrum.h gives it for a power law and a black body.
  double Hm_photodetach = 1.0;
  // metal_grain only (leave at 0 for zero_metal network):
  double Nc_CO = 0.0;
  double Nc_OH = 0.0;
  double Nc_H2O = 0.0;
  double Nc_CII = 0.0;
  double Nc_CI = 0.0;
  double Nc_OI = 0.0;
  double zeta_X =
      0.0;  // HI primary photoionization rate [s^-1]  (0 = no X-ray)
  double E_X_eV = 300.0;  // representative X-ray photon energy [eV]
  // Spectrum for bound-bound pumping of atomic H, normalized at 12.4 eV.
  LwSpectrum lw_spectrum = LwSpectrum::Flat;
  double lw_Tbb_K = 1.e4;  // blackbody only
};

// ---------------------------------------------------------------------------
// ChemFullRates  — complete cooling/heating breakdown returned by
//                  chem_full_step().
//
// All rates in [erg g^-1 s^-1], averaged over the COMPLETE requested interval.
// Only accepted internal steps contribute; the host applies -dt*Lambda_net.
// Opacity and grain temperature are final accepted values, never averages.
// Density, input gas temperature and shielding stay fixed within the interval.
// No fluid energy or compression work is updated by this API.
// Metal-only fields are 0 for the zero_metal network.
// ---------------------------------------------------------------------------
struct ChemFullRates {
  SolveStatus status;
  // Aggregate rates
  double Lambda_net = 0.0;   // net cooling  = line + cnt + ch − CR
  double Lambda_line = 0.0;  // total line cooling
  double Lambda_cnt = 0.0;   // total continuum cooling  (grain + gas)
  double Lambda_chem = 0.0;  // chemistry cooling
  double Gamma_CR = 0.0;     // CR ionization heating
  double Gamma_X = 0.0;      // X-ray heating rate [erg g^-1 s^-1]
  // Per-line rates
  double Lambda_H2 = 0.0;
  double Lambda_HD = 0.0;
  double Lambda_Lya = 0.0;
  // metal_grain only (0 for zero_metal):
  double Lambda_CO = 0.0;
  double Lambda_OH = 0.0;
  double Lambda_H2O = 0.0;
  double Lambda_CII = 0.0;
  double Lambda_CI = 0.0;
  double Lambda_OI = 0.0;
  // Split of Lambda_cnt:
  double Lambda_gr = 0.0;   // grain continuum cooling (metal_grain only)
  double Lambda_gas = 0.0;  // gas continuum cooling, every model (ContEmission)
  // Opacities, continuum depth and grain temperature of the interval's end state.
  // Gas opacity [cm^2/g]: the table's kappa_gas, or under abundances_tau
  // sqrt(kappa_P kappa_R) at the end state (chem_full_step).
  double k_gas = 0.0;
  double k_gr = 0.0;     // grain opacity per gram of gas [cm^2/g]  (metal only)
  // Continuum optical depth used (ChemShielding::cnt_column): k_gas x column, except
  // under abundances_tau, where it is 0 on the thin side (bound below 1e-5) and
  // weighted between 1e-5 and 1e-4 (cooling/gas_opacity.h cont_thin_weight).
  double tau_cnt = 0.0;
  double esc_cnt = 1.0;  // continuum escape fraction
  // Grain temperature [K] (metal only; the caller's ChemParams::T_gr_K for zero_metal).
  // The caller feeds this back into ChemParams::T_gr_K as the next call's warm-start
  // seed of the grain-temperature solves.
  double T_gr_K = 0.0;
  bool solver_failed = false;
  // true when every accepted step of the interval was projected onto the element and
  // charge invariants (solve/conservation.h) within the tolerance weights; false when
  // the interval failed (the cell is then returned as it came in).
  bool conservation_projected = false;
};

// ---------------------------------------------------------------------------
// FsCollisionCoef — the collision coefficients of the O I and C I
// fine-structure cooling (cooling/cooling_molecular.h: oi_cool_fs,
// ci_cool_fs).  Read only by models with metal line cooling (`has_escape`);
// the names, the tables and their sources are in
// cooling/fs_collision_coef.h.  Every coefficient is a de-excitation
// coefficient; the excitation follows from detailed balance.  The defaults
// leave every product bit-identical to the expressions used before the
// fields existed.
//   oi_h     — O + H:  Abrahamsson2007 (fit; default), Lique2018 (table),
//              Lique2018Lamda (table, the corrected set distributed in
//              LAMDA), Vieira2017 (table).
//   ci_h     — C + H:  Abrahamsson2007 (fit; default), Yan2023 (table).
//   h2       — O + H2 and C + H2: Rule (0.5 or 0.05 times the selected H
//              coefficient; default) or Quantum (O: Jaquet et al. 1992,
//              C: Schroder et al. 1991; ortho:para = 3:1).
//   electron — O + e and C + e: Proton (constants; default) or Quantum
//              (O: Bell, Berrington & Thomas 1998, C: Johnson, Burke &
//              Kingston 1987).
//   he       — O + He and C + He: Off (default) or On (O: Monteiro & Flower
//              1987 with Lique et al. 2018 below 100 K, C: Staemmler & Flower
//              1991).
// ---------------------------------------------------------------------------
enum class OiHCoef : int {
  Abrahamsson2007 = 0,
  Lique2018 = 1,
  Vieira2017 = 2,
  Lique2018Lamda = 3
};
enum class CiHCoef : int { Abrahamsson2007 = 0, Yan2023 = 1 };
enum class FsH2Coef : int { Rule = 0, Quantum = 1 };
enum class FsElectronCoef : int { Proton = 0, Quantum = 1 };
enum class FsHe : int { Off = 0, On = 1 };

struct FsCollisionCoef {
  OiHCoef oi_h = OiHCoef::Abrahamsson2007;
  CiHCoef ci_h = CiHCoef::Abrahamsson2007;
  FsH2Coef h2 = FsH2Coef::Rule;
  FsElectronCoef electron = FsElectronCoef::Proton;
  FsHe he = FsHe::Off;
};

// ---------------------------------------------------------------------------
// MassPerH — the mass per H nucleus m_H [g] (rho = n_H m_H) of the kernel.  It
// converts between the per-volume rates and the per-mass quantities (the
// specific internal energy, every Lambda and Gamma in erg g^-1 s^-1, the mean
// molecular weight) and gives the mass density of the opacity and grain tables.
//   Constant    — m_H = (1 + 4 abundance_ref::yHe) m_p = 1.3332 m_p, whatever
//                 the cell's y.  The default.
//   Composition — m_H = m_p sum_i A_i y_i over the cell's input y, A_i the
//                 nucleons of species i (composition::mass_number,
//                 core/species_composition.h; 0 for the electron and the grain
//                 charge states).  Computed once at the start of chem_full_step
//                 and held over the call: every reaction conserves the
//                 elements, so the sum does not change within it.
// With either choice Z_metal fixes the metals and the dust per H nucleus (the
// solar X/H times Z_metal); the per-gram dust tables are converted with
// dust_per_gram_factor (cooling/grain.h).
// ---------------------------------------------------------------------------
enum class MassPerH : int { Constant = 0, Composition = 1 };

// ---------------------------------------------------------------------------
// Integrator — the time discretisation of the network steps.
//   BackwardEuler     — backward Euler (first order, L-stable) with step doubling
//                       (solve/integrator.h); the default.
//   BackwardEulerBDF2 — backward Euler first; a call that backward Euler does not
//                       finish within a few attempts continues with variable-step
//                       BDF of order 1-2 from backward Euler's last accepted step
//                       (solve/bdf.h).
// ---------------------------------------------------------------------------
enum class Integrator : int { BackwardEuler = 0, BackwardEulerBDF2 = 1 };

// ---------------------------------------------------------------------------
// GrainBalance — the energy balance that sets the grain temperature T_gr
// (grtemp_consistent, cooling/grain.h).  Read only by models with `has_grain`
// (cnt_cool_metal_consistent, cooling/cooling_grain.h); the names, descriptions
// and the parser are there too.  With kappa the grain Planck opacity, beta the
// continuum escape fraction, tau the continuum optical depth, L the
// collisional gas-to-grain transfer and T_rad the CMB temperature:
//   TgasField  — kappa T_gr^4 beta = n_H L(T_gr)
//                + kappa [T_gas^4 (1 - exp(-tau)) + T_rad^4 exp(-tau)].
//                The grains also absorb a radiation field at the gas
//                temperature (Nakauchi, Omukai & Susa 2021, MNRAS 502, 3394,
//                eq. 10).  The default before EmitterField (kept to
//                reproduce earlier runs).
//   Omukai2005 — kappa T_gr^4 beta = n_H L(T_gr) + kappa T_rad^4 exp(-tau):
//                no field at the gas temperature, as in Omukai 2000 (ApJ 534,
//                809) eqs. 19-21 and Omukai et al. 2005 (ApJ 626, 627) eq. 5.
//                Disabled as a choice: chem_full_step throws for it
//                (grain_balance_valid, cooling/cooling_grain.h).
//   EmitterField — the field is made by what emits in the model, the gas
//                (opacity kappa_gas at T_gas) and the grains (kappa_gr at
//                T_gr): source S4 = (kappa_gas T_gas^4 + kappa_gr T_gr^4) /
//                (kappa_gas + kappa_gr), diluted by 1 - beta (the escape
//                fraction the grain and gas cooling use), the CMB weighted by
//                beta, the grain emission not reduced:
//                kappa T_gr^4 = n_H L(T_gr) + kappa [(1 - beta) S4
//                + beta T_rad^4].  The default.
// The grain cooling of the gas is 4 sigma kappa Z (T_gr^4 - T_rad^4) beta for
// all three (cooling/cooling_grain.h describes the bookkeeping).
// ---------------------------------------------------------------------------
enum class GrainBalance : int {
  TgasField = 0,
  Omukai2005 = 1,
  EmitterField = 2
};

// ---------------------------------------------------------------------------
// PhotoReverseField — the radiation field in the detailed-balance reverse of
// the reactions that emit a photon (A + B -> AB + photon; the reverse is the
// photodestruction AB + photon -> A + B).  Read only by Nakauchi2021 and
// Nakauchi2021_Minimal (metal_base_rates, models/rate_kernel.h); the names and
// the parser are in kinetics/photo_reverse_field.h.  With e1 = 1 - exp(-tau),
// k_f the forward coefficient and K the equilibrium constant:
//   Tgas — k_rev = e1 k_f(T_gas) K(T_gas): a field e1 B(T_gas).  The default
//          before Mix (kept to reproduce earlier runs).
//   Mix  — k_rev = e1 [w_gas k_f(T_gas) K(T_gas) + w_gr k_f(T_gr) K(T_gr)],
//          w_gr = kappa_gr / (kappa_gas + kappa_gr) = 1 - w_gas: a field
//          e1 [kappa_gas B(T_gas) + kappa_gr B(T_gr)] / (kappa_gas +
//          kappa_gr), made by what emits.  When T_gr < T_gas the grain
//          term k_f(T_gr) K(T_gr) is capped by k_f(T_gas) K(T_gas).
//          The default.
// Mix uses the source function of GrainBalance::EmitterField, but not the same
// field: the photon reverses keep the dilution 1 - exp(-tau), the grain
// balance uses 1 - beta.
// ---------------------------------------------------------------------------
enum class PhotoReverseField : int { Tgas = 0, Mix = 1 };

// ---------------------------------------------------------------------------
// H2HeatNcr — the critical density n_cr in the fraction f = 1 / (1 + n_cr/nH)
// of the H2 formation energy that heats the gas (the rest is radiated).  Read
// by every model (solve/chemreact.h, compute_chemistry_cooling); the formulas,
// tables and sources are in cooling/h2_formation_heating.h.
//   Omukai2000      — Omukai 2000 (ApJ 534, 809) eq. 23, i.e. Hollenbach &
//                     McKee 1979 (ApJS 41, 555) eq. 6.45.  The default
//                     before Cascade (kept to reproduce earlier runs).
//   Lique2015       — H-collision term from the v = 2 de-excitation rate
//                     coefficients of Lique 2015 (MNRAS 453, 810),
//                     supplementary data, rotational-LTE average; held at
//                     its 100 K value below 100 K.
//   Lique2015Extrap — sensitivity option: as Lique2015, extrapolated below
//                     100 K as a power law with the 100-200 K slope.
//   Lique2015L20    — sensitivity option: as Lique2015 with the Delta v = 2
//                     rate alone.
//   Cascade         — f of each formation channel from the steady state of a
//                     15-level vibrational cascade (v = 0-14) solved at run
//                     time (cooling/h2_formation_cascade.h), with the
//                     sub-options of H2HeatCascade below.  The default.
// ---------------------------------------------------------------------------
enum class H2HeatNcr : int {
  Omukai2000 = 0,
  Lique2015 = 1,
  Lique2015Extrap = 2,
  Lique2015L20 = 3,
  Cascade = 4
};

// ---------------------------------------------------------------------------
// H2HeatCascade — sub-options of H2HeatNcr::Cascade (read only when
// ChemParams::h2heat_ncr is Cascade; cooling/h2_formation_cascade.h has the
// definitions, sources and run-time names).  The defaults are the reference
// set of the choice.
//   split   — which part of the formation energy is multiplied by f:
//             Nascent (internal energy of the nascent molecule), Present
//             (the split of the single-step choices), NascentXrot (as Nascent
//             with the nascent rotational energy thermalized with x_rot).
//   grain   — nascent v distribution of grain-surface formation (Takahashi &
//             Uehara 2001 silicate, icy or carbonaceous), or Mix (the heats
//             of the three weighted by grain_weights).
//   highv   — H-H2 de-excitation coefficients of v >= 4: CopyV3 (the v = 3
//             value of the same Delta v) or ScaleV (the same times v/3).
//   rot     — Lte (rotational-LTE average of the H-H2 coefficients of
//             v <= 3) or Jmax (the coefficients of the highest initial j).
//   xrot    — collisional share x_rot of the rotational offset left by the
//             vibrational photons: Cooling (the low-density/LTE interpolation
//             of the H2 line cooling), Zero or One (sensitivities).
//   grain_weights — weights of silicate, icy, carbonaceous for grain = Mix
//             (each >= 0, sum 1 within 1e-12).
//   lowt    — H-H2 coefficients below 100 K (no data there): Fix (the 100 K
//             value) or Extrap (each coefficient extrapolated in log k - log T
//             with its own 100-200 K slope; sensitivity).
// ---------------------------------------------------------------------------
enum class H2HeatCascadeSplit : int { Nascent = 0, Present = 1, NascentXrot = 2 };
enum class H2HeatCascadeGrain : int {
  Silicate = 0,
  Icy = 1,
  Carbonaceous = 2,
  Mix = 3
};
enum class H2HeatCascadeHighV : int { CopyV3 = 0, ScaleV = 1 };
enum class H2HeatCascadeRot : int { Lte = 0, Jmax = 1 };
enum class H2HeatCascadeXrot : int { Cooling = 0, Zero = 1, One = 2 };
enum class H2HeatCascadeLowT : int { Fix = 0, Extrap = 1 };

struct H2HeatCascade {
  H2HeatCascadeSplit split = H2HeatCascadeSplit::Nascent;
  H2HeatCascadeGrain grain = H2HeatCascadeGrain::Silicate;
  H2HeatCascadeHighV highv = H2HeatCascadeHighV::CopyV3;
  H2HeatCascadeRot rot = H2HeatCascadeRot::Lte;
  H2HeatCascadeXrot xrot = H2HeatCascadeXrot::Cooling;
  // silicate, icy, carbonaceous; read only for grain = Mix.  The default is a
  // placeholder (silicate : carbonaceous = 0.5 : 0.5), not a derived value.
  std::array<double, 3> grain_weights = {0.5, 0.0, 0.5};
  H2HeatCascadeLowT lowt = H2HeatCascadeLowT::Fix;
};

// m_H / m_p of MassPerH::Constant.
inline constexpr double kMassPerHConstant = 1.0 + 4.0 * abundance_ref::yHe;

// ---------------------------------------------------------------------------
// ContEmission — the gas continuum emission and depth
// (cooling/cooling.h, cooling/gas_opacity.h, solve/integrator.h continuum_at /
// lines_at, models/rate_kernel.h).
//   lte_table   — 4 sigma_B (T^4 - T_rad^4) kappa_gas beta_cont, kappa_gas the tabulated
//                 mean opacity of gas at LTE composition (detail::eval_opacity), which
//                 also gives the depth tau_cont = kappa_gas x column. The only form
//                 before these options and the default until abundances_tau.
//   abundances  — the optically thin emissivities of H free-bound, H- free-bound,
//                 H- free-free, H free-free, H2-H2 and H2-He collision-induced emission
//                 at the cell's abundances (cnt_thin_abund: Matsukoba et al. 2019,
//                 Appendix A.1; H- free-free and the collision-induced terms from the
//                 Planck means of their absorption), times (1 - T_rad^4/T^4) beta_cont. The depth
//                 tau_cont, hence beta_cont, stays that of kappa_gas.
//   abundances_tau — the emission of `abundances`, and the depth from the Planck and
//                 Rosseland means at the cell's abundances (gas_planck_means,
//                 gas_mean_opacity; Matsukoba et al. 2019, Appendix A.2): tau_cont =
//                 sqrt(kappa_P kappa_R) x column, set to 0 where the bound
//                 sqrt(kappa_P kappa_A) x column is below 1e-5 and weighted smoothly
//                 up to 1e-4 (cooling/gas_opacity.h cont_thin_weight). This depth is
//                 used wherever tau_cont enters for
//                 the gas: beta_cont, the continuum attenuation of the H2/HD lines
//                 (line_cool), and the photon factor of the photo reverses in the
//                 rate kernel (kappa_P on the same column, prim_photon_tau).
//   model_default — the default: abundances_tau for the models without grains,
//                 lte_table for the grain models.
// For grains, abundances_tau adds the dust absorption to the gas spectrum
// before averaging the extinction for diffusion.
// The gas and grain sources enter a shared internal photon field.
// ---------------------------------------------------------------------------
enum class ContEmission : int {
  lte_table = 0,
  abundances = 1,
  model_default = 2,
  abundances_tau = 3
};

// The choice that a model with (has_grain) or without grains applies for e.
inline constexpr ContEmission resolved_cont_emission(ContEmission e, bool has_grain) {
  return e == ContEmission::model_default
             ? (has_grain ? ContEmission::lte_table : ContEmission::abundances_tau)
             : e;
}
// The gas continuum emission is taken at the cell's abundances (abundances,
// abundances_tau).
inline constexpr bool cont_emission_at_abundances(ContEmission e, bool has_grain) {
  const ContEmission r = resolved_cont_emission(e, has_grain);
  return r == ContEmission::abundances || r == ContEmission::abundances_tau;
}
// The gas continuum depth is taken from the means at the cell's abundances.
inline constexpr bool cont_tau_at_abundances(ContEmission e, bool has_grain) {
  return resolved_cont_emission(e, has_grain) == ContEmission::abundances_tau;
}

// ---------------------------------------------------------------------------
// ContEscape — the continuum escape fraction beta_cont(tau_cont)
// (solve/integrator.h cont_escape_fraction for the models without grains,
// cooling_grain.h grain_continuum for the grain models with abundances_tau).
//   step   — beta = 1 for tau <= 1, tau^-2 above (Omukai 2000, eqs. 14, 21). The only
//            form before this option, and the default of every model before model_default.
//            Continuous at tau = 1, but its slope jumps there (0 -> -2).
//   smooth — beta = 1 / [(1 + tau)(1 + tau/10)] (Hirano & Yoshida 2013, ApJ 763, 52,
//            eq. 6; the "efficiency" factor of the continuum cooling, chosen there to
//            go as 1/(1 + tau) for small tau and as 1/tau^2 for large tau). Smooth in
//            tau; below 1 already for tau < 1 (0.45 at tau = 1) and 10/tau^2 for
//            tau >> 10, i.e. 10 x step there.
//   model_default — the default: smooth for the models without grains and for the
//            grain models with ContEmission::abundances_tau, step for the grain models
//            with lte_table.
// The depth tau_cont is the same for both laws. The grain models with lte_table use
// step only (chem_full_step rejects an explicit smooth): their grain temperature is
// solved together with beta (cooling/grain.h grtemp_consistent), whose bracketing
// assumes the step form.
// ---------------------------------------------------------------------------
enum class ContEscape : int { step = 0, smooth = 1, model_default = 2 };

// ---------------------------------------------------------------------------
// LwCrossShield — the shielding of the Lyman-Werner photodissociation of H2 and HD
// by the other species (solve/integrator.h lw_rates). Read only where J_LW21 > 0.
//   wg11 — the default: H I shields H2 and HD, and H2 shields HD, by the fits of
//          Wolcott-Green & Haiman (2011, WG11, MNRAS 412, 2603, eqs. 11-13, Table 1),
//          f_i = exp(-alpha_i x_i) / (1 + x_i)^delta_i, x_i = N_i / zeta_i, with
//          ChemShielding::Nc_H (H I) and Nc_H2. Zero columns give f_i = 1 exactly.
//   none — each molecule shielded by its own column only (the form before
//          this option).
// ---------------------------------------------------------------------------
enum class LwCrossShield : int { none = 0, wg11 = 1 };

// ---------------------------------------------------------------------------
// PhotoReverseLevels — the entrance levels of the photon reverse of
// H+ + e -> H + photon (case B, row 2; kinetics/hydrogen_excitation.h
// weight_photo_reverses).  Its reverse is photoionization from H(n >= 2).
//   populations — the default: with b_n = x_n / x_n^LTE of the H(n = 1-5)
//          populations of hydrogen_excitation::solve,
//            k_rev x [b_2 (4 s f_2s + (4/3)(1 - s) f_2p) + f_3 b_3 + f_4 b_4
//                     + (f_5 + f_>5) b_5],
//          f_n = alpha_n / alpha_B (direct recombination into n), s the 2s
//          share of n = 2, f_>5 = 1 - sum (levels above n = 5 at b_5).  With
//          PhotoReverseField::Mix the grain term is weighted against LTE at
//          T_gr.
//   lte  — k_rev = e1 k_f K, every level at LTE (the form before this option,
//          bit for bit).
// ---------------------------------------------------------------------------
enum class PhotoReverseLevels : int { lte = 0, populations = 1 };

// ---------------------------------------------------------------------------
// HdCooling — the HD line cooling coefficient L_HD [erg s^-1 per HD molecule]
// (cooling/cooling.h hd_cooling_coeff), read by every model.
//   ncr         — the default: L = L_LTE (1 + x^0.55)^(-1/0.55), x = L_LTE / (n_H
//                 L_low) = n_cr / n_H, between the low-density and LTE limits; the
//                 exponent is fitted to Lipovka et al. (2005) eq. 4 (1 would be the
//                 form of Coppola, Lodi & Tennyson 2011, eqs. 1-2).
//                 L_LTE: Coppola et al. (2011) eq. 7 and Table 1 (10-1e4 K);
//                 L_low [erg cm^3 s^-1]: Lipovka et al. (2005) eq. 5 above 181.87 K,
//                 Galli & Palla (1998) eq. A.8 below.  At most L_LTE, and increasing
//                 in n_H, at every (n_H, T).
//   lipovka2005 — Lipovka et al. (2005) eq. 4 at every T, log n_H held at 8 above
//                 1e8 cm^-3, the 1 cm^-3 value times n_H below 1 cm^-3 (the form
//                 before this option, bit for bit).
// ---------------------------------------------------------------------------
enum class HdCooling : int { lipovka2005 = 0, ncr = 1 };

// ---------------------------------------------------------------------------
// DplusH2Rate — the rate coefficient of D+ + H2 -> H+ + HD, network row 57
// (models/primordial/rate_laws.h r56_Dp_H2_to_Hp_HD and dplus_h2_constant), read by every network that has
// the row (primordial full and Nakauchi2019_Minimal, metal_grain full and
// Nakauchi2021_Minimal).  The values lie between 1.0e-9 and 2.2e-9 cm^3 s^-1 in the
// measurements and between 1.34e-9 and 2.01e-9 in the calculations at 20-100 K
// (docs/physics/03_primordial_network.md, section 3.2.9).
//   ga08      — the default: Glover & Abel (2008) No. 39, (0.417 + 0.846 lg T -
//               0.137 lg^2 T) 1e-9 cm^3 s^-1, the Galli & Palla (2002) fit to the
//               calculation of Gerlich (1982); the expression used before this option.
//   constant  — 1.6e-9 cm^3 s^-1 at every T (AREPO CHEMISTRY_SC with CHEM_HIRANO;
//               inside the scatter of the quantum, QCT and RPMD calculations at
//               20-100 K: Lara et al. 2015, Gonzalez-Lezana et al. 2013, Bhowmick et
//               al. 2018 Table 2).
//   langevin  — 2.1e-9 cm^3 s^-1 at every T, the Langevin rate (Smith, Adams & Alge
//               1982 Table 1; Galli & Palla 1998 D8; original AREPO CHEMISTRY_SC,
//               KROME).
//   faure2024 — 1.5e-9 cm^3 s^-1 at every T (Faure et al. 2024 Table 1 D5).
// The reverse, HD + H+ -> D+ + H2, follows from detailed balance with the forward row
// in every network (the separate fit of table row 59 carries no rate).  The value 0 is
// ga08, so that a zeroed C struct gives the default.
// ---------------------------------------------------------------------------
enum class DplusH2Rate : int { ga08 = 0, constant = 1, langevin = 2, faure2024 = 3 };

// ---------------------------------------------------------------------------
// ChemParams  — external parameters that are read-only for the kernel.
//
// Contains both zero_metal and metal_grain parameters.
// For zero_metal runs: T_gr_K = 0, Z_metal = 0 (unused).
// ---------------------------------------------------------------------------
// Time integrator of chem_full_step (solve/chemistry.h, chem_integrate_adaptive).
//   backward_euler_adaptive  error-controlled backward Euler: the local error from one step of h
//                against two of h/2 (default; the only integrator before this option).
//   per_species_substep  per-species first-order backward differences in a fixed order
//                (Gauss-Seidel, each species paired with the later species that feeds
//                it most) at fixed T, then an explicit energy update, over sub-steps
//                eps * min(|t_rad|, |t_chem|, y/|dy/dt| of e, H, and H2 above
//                rho/m_p = 1e7 cm^-3) (solve/per_species_substep.h; the scheme of
//                Anninos et al. 1997); backward_euler_adaptive above substep_max_n_nuclei. No
//                local-error estimate. Not for grain models or J_LW21 > 0.
//   rosenbrock_rodas3  the 4-stage L-stable Rosenbrock method RODAS3 (order 3, embedded order 2;
//                solve/rosenbrock.h) on the rate form of (y, e), T from the EOS, with
//                step-size control from the embedded error (max of the abundance RMS
//                with rtol, atol and the temperature error with rtol_T). Saha attempts keep the Saha step. The
//                Lyman-Werner channels (J_LW21 > 0) are first-order sinks in its rate form,
//                outside the chemistry heat (as in backward Euler). Not for grain models.
//   backward_euler_one_step_checked  one backward-Euler step over the whole call interval
//                (bounded by internal_max_step; a failed solve or a refused projection
//                shortens the step by integ::kShrinkFail = 0.25, to a quarter), without a
//                local-error estimate, then an a-posteriori check of the call: if y(H2), y(e)
//                or y(HD) (each as max(y, 1e-14 per H nucleus)) changed by more than
//                check_dlog_y dex (y(HD): check_dlog_y_HD dex), or T by more than check_dlog_T
//                dex where the larger of the start and end T is >= check_T_min, and by more
//                than check_dlog_T_cold dex below it, over the call, the
//                result is discarded and the whole call is redone from its input with
//                backward_euler_adaptive (SolveStatus::check_fallbacks = 1); so is a call that
//                the one step cannot finish (also check_fallbacks_failed = 1). The check
//                screens calls by the endpoint change (an empirical safety check of the
//                error of one call, not an error estimate); it does not remove the splitting error of
//                the host step that accumulates over many calls. Unless it falls back it is
//                the one step's result; the fallback is backward_euler_adaptive bit for bit. Only for
//                the primordial models without grains (not for the metal/grain models:
//                their species list is not defined here); not with
//                Integrator::BackwardEulerBDF2.
// The values are those of ARCHE_SOLVER_* in the C API (api/arche_capi.h); 1 is not used.
enum class ChemSolver {
  backward_euler_adaptive = 0,
  per_species_substep = 2,
  rosenbrock_rodas3 = 3,
  backward_euler_one_step_checked = 4
};

struct ChemParams {
  ChemSolver solver = ChemSolver::backward_euler_adaptive;
  double substep_eps = 0.05;  // per_species_substep: sub-step factor eps [-]
  // per_species_substep: above n_H * mass_factor_per_h_nucleus (= rho/m_p) of this
  // value [cm^-3] a call uses backward_euler_adaptive instead; the sub-step scheme is
  // used only below it.
  double substep_max_n_nuclei = 1.0e14;
  // backward_euler_one_step_checked: the call falls back to backward_euler_adaptive when y(H2), y(e) or y(HD)
  // changed by more than check_dlog_y [dex, log10] or T by more than check_dlog_T [dex]
  // over it. Both must be finite and > 0 (chem_full_step throws std::invalid_argument
  // otherwise). The species floor is 1e-14 per H nucleus (kCheckFloorY, solve/chemistry.h).
  // The T bound is check_dlog_T where max(T at the call's start, T at its end) >=
  // check_T_min [K] (finite, >= 0; 0 = everywhere) and the looser check_dlog_T_cold below
  // it. y(HD) has its own bound check_dlog_y_HD (y(H2), y(e): check_dlog_y). All bounds
  // finite and > 0. The y criteria apply at any T. check_T_min = 0 applies check_dlog_T
  // at every T; check_dlog_T_cold = 1e30 removes the T bound below check_T_min (an end T
  // that is not finite and positive still falls back).
  // check_dlog_y does not act on y(HD).
  double check_dlog_y = 0.05;
  double check_dlog_T = 0.005;
  double check_T_min = 1000.0;
  double check_dlog_T_cold = 0.02;
  double check_dlog_y_HD = 0.025;
  double internal_max_step =
      std::numeric_limits<double>::infinity();  // internal step bound [s]
  // Error-controlled integrator (solve/integrator.h). Per-component weights
  // atol + rtol*|y_i| for the abundances (per H nucleus) and rtol_T*T for the
  // temperature bound both the Newton correction and the local error of a step.
  // atol is the same for every species: no species is singled out as unimportant.
  // A smaller atol makes the first-order steps resolve trace tails far below any
  // abundance that feeds back on the thermal evolution, at a higher cost; a larger one
  // stops following a species that grows from below atol (e.g. the grain ices of a
  // low-metallicity collapse), which shifts the onset of its freeze-out.
  double rtol = 1.0e-4;
  double atol = 1.0e-14;
  double rtol_T = 1.0e-4;
  int internal_max_steps =
      100000;         // attempted steps per call (accepted + rejected)
  double zeta = 0.0;  // cosmic-ray ionization rate [s^-1]  (pre-attenuated)
  double zeta_X =
      0.0;  // X-ray secondary ionization rate [s^-1] (not CR-shielded)
  // Above saha_threshold_nH, a step is taken in the Saha regime only when there is no
  // non-thermal ionization (zeta = zeta_X = 0). With a positive tolerance it also is when
  // the non-thermal ionization, as a perturbation of the Saha state, shifts y_e by at
  // most this fraction (solve/chemreact.h, saha_nonthermal_shift; reported in
  // SolveStatus::saha_nonthermal_shift). 0 = never. Default 1e-3.
  double saha_nonthermal_tol = 1.0e-3;
  // High-density Saha regime (solve/integrator.h saha_step): for nH > saha_threshold_nH and
  // T >= 2000 K (integ::kSahaMinT) when use_saha is true (and, with zeta or zeta_X > 0, only
  // as saha_nonthermal_tol allows).
  // use_saha = false solves the kinetic network by Newton at every density. The Saha
  // solvers carry approximations made for nH > 1e18 (e.g. the primordial one keeps He+
  // out of the charge balance), so a threshold below the default of 1e18 is outside what
  // they were built for.
  bool use_saha = true;
  double saha_threshold_nH = 1.0e18;  // [cm^-3]
  // NaN by default so missing caller assignment is caught explicitly.
  double T_rad = std::numeric_limits<double>::quiet_NaN();  // CMB radiation
                                                            // temperature [K]
  double T_gr_K = 0.0;   // grain temperature [K]  (metal_grain only; input
                         // warm-start seed — the solved value is returned in
                         // ChemFullRates::T_gr_K, never written back here)
  double Z_metal = 0.0;  // metallicity [Z_sun]    (metal_grain only)
  double T_cr_desorp = 70.0;  // effective CR desorption spike temperature [K]

  // critical densities for LTE/low-density interpolation (filled by kernel)
  double H = 0.0;   // H abundance (copy of y[H]; drives the LTE
                    // critical-density mix)
  double H2 = 0.0;  // H2 abundance (2*y[H2])
  double He = 0.0;  // He abundance (copy of y[He])

  // grain-surface models (has_uv_shield; filled by the kernel): abundances per H nucleus
  // of the surface species that set the surface coverage -- J_H2 = y(H2_p), J_H2O =
  // y(H2O_p) (physisorbed H2, H2O), J_tot = y(H_c) + y(D_c) (chemisorbed H, D)
  // (solve/integrator.h). Not radiation fields; the names are historical.
  double J_H2 = 0.0;
  double J_H2O = 0.0;
  double J_tot = 0.0;

  // Mass per H nucleus (see MassPerH above).  Constant, the default, leaves every
  // product bit-identical to the expressions used before the field existed.
  // chem_full_step rejects, with std::invalid_argument, a value outside the
  // enumeration (reachable only through a cast), and a Composition whose
  // sum_i A_i y_i is not finite and positive.  Appended at the struct tail.
  MassPerH mass_per_h = MassPerH::Constant;
  // m_H / m_p of the call (filled by kernel from mass_per_h and the input y; a
  // caller's value is overwritten).
  double mass_factor_per_h_nucleus = kMassPerHConstant;
  // Time discretisation of the network steps (see Integrator above).
  // BackwardEuler, the default, leaves every result as before the field existed.
  // chem_full_step rejects, with std::invalid_argument, a value outside the
  // enumeration.  Appended at the struct tail.
  Integrator integrator = Integrator::BackwardEuler;
  // Energy balance of the grain temperature (see GrainBalance above).  Read
  // only by models with `has_grain`.  EmitterField is the default; TgasField
  // (the default before) leaves every result as before the field existed.  chem_full_step rejects, with
  // std::invalid_argument, a value outside the enumeration (models with
  // `has_grain`).  Appended at the struct tail.  C ABI:
  // ArcheChemParams::grain_balance (ARCHE_GRAIN_BALANCE_*).
  GrainBalance grain_balance = GrainBalance::EmitterField;
  // Radiation field of the photon-emitting reverse reactions (see
  // PhotoReverseField above).  Read only by Nakauchi2021 and
  // Nakauchi2021_Minimal.  Mix is the default; Tgas (the default before)
  // leaves every coefficient as before the field existed.  chem_full_step rejects, with
  // std::invalid_argument, a value outside the enumeration (models with
  // `has_grain`).  Appended at the struct tail.  C ABI:
  // ArcheChemParams::photo_reverse_field (ARCHE_PHOTO_REVERSE_FIELD_*).
  PhotoReverseField photo_reverse_field = PhotoReverseField::Mix;
  // Critical density of the H2 formation heating (see H2HeatNcr above).
  // Read by every model.  Cascade is the default; Omukai2000 (the default
  // before) leaves every product bit-identical to the expression used before
  // the field existed.
  // chem_full_step rejects, with std::invalid_argument, a value outside the
  // enumeration (reachable only through a cast).  Appended at the struct
  // tail.  C ABI: ArcheChemParams::h2heat_ncr (ARCHE_H2HEAT_NCR_*).
  H2HeatNcr h2heat_ncr = H2HeatNcr::Cascade;
  // Sub-options of h2heat_ncr = Cascade (see H2HeatCascade above).  Read only
  // when h2heat_ncr is Cascade (the default), so every other choice is
  // unaffected.  chem_full_step rejects, with std::invalid_argument, a
  // value outside an enumeration or invalid weights when h2heat_ncr is
  // Cascade.  Appended at the struct tail.  Not in the C ABI: a C host with
  // h2heat_ncr = Cascade gets these defaults.
  H2HeatCascade h2heat_cascade{};
  // Reactions 348, 377, 410 (H2 + O+, OH+, H2O+) from UMIST RATE22 instead of
  // the default values (models/metal_grain/reaction_metal.h
  // apply_water_chain_rate22).  Read only by Nakauchi2021 and
  // Nakauchi2021_Minimal.  false, the default, leaves every coefficient
  // bit-identical.  Appended at the struct tail.  Not in the C ABI
  // (ArcheChemParams): a C host gets false.
  bool water_chain_rate22 = false;
  // Internal inputs to the local H excitation solve.
  double electron_fraction = 0.;
  // Internal inputs of the rate kernel's continuum depth under
  // ContEmission::abundances_tau (copies of y[Hm], y[Hp], set with electron_fraction;
  // with H, H2 = 2 y[H2], He above they give gas_mean_opacity's densities).
  double Hm = 0.;
  double Hp = 0.;
  std::array<double, 10> h_line_photons{};
  // Collision coefficients of the O I and C I fine-structure cooling (see
  // FsCollisionCoef above).  Read only by models with metal line cooling.
  // The defaults leave every product bit-identical.  chem_full_step rejects,
  // with std::invalid_argument, a value outside an enumeration (reachable
  // only through a cast) for those models.  Appended at the struct tail.
  // Not in the C ABI (ArcheChemParams): a C host gets the defaults.
  FsCollisionCoef fs_coef{};
  // Gas continuum emission and depth (ContEmission above). The default model_default is
  // abundances_tau for the models without grains (a default change; lte_table gives
  // back the earlier results bit for bit) and lte_table for the grain models
  // (unchanged). Appended at the struct tail.
  ContEmission cont_emission = ContEmission::model_default;
  // Continuum escape fraction (ContEscape above). The default model_default is smooth
  // for the models without grains (a default change; step gives back the earlier
  // results bit for bit). Grain models use the smooth law with abundances_tau
  // and the step law with lte_table.
  // Appended at the struct tail.
  ContEscape cont_escape = ContEscape::model_default;
  // Lyman-Werner cross-shielding (LwCrossShield above). wg11, the default, multiplies
  // the H2 and HD photodissociation rates by the H I and (for HD) H2 shielding factors
  // of WG11; none gives the rates of the form before the field existed bit for bit.
  // J_LW21 = 0 gives zero rates either way. Appended at the struct tail.
  LwCrossShield lw_cross_shield = LwCrossShield::wg11;
  // Entrance levels of the case-B photon reverse (PhotoReverseLevels above).
  // populations, the default, weights it by the H(n) populations of the local
  // excitation solve; lte gives the coefficients before the field existed bit for
  // bit. Read by every model. Appended at the struct tail.
  PhotoReverseLevels photo_reverse_levels = PhotoReverseLevels::populations;
  // HD line cooling coefficient (HdCooling above). ncr, the default,
  // interpolates between the low-density and LTE limits; lipovka2005 gives
  // the products of the form before the field existed bit for bit. chem_full_step
  // rejects, with std::invalid_argument, a value outside the enumeration (reachable
  // only through a cast). Appended at the struct tail.
  HdCooling hd_cooling = HdCooling::ncr;
  // Rate coefficient of D+ + H2 -> H+ + HD (DplusH2Rate above). ga08, the default, is
  // the Glover & Abel (2008) No. 39 fit, the expression used before the field existed;
  // constant, langevin and faure2024 are 1.6, 2.1 and 1.5e-9 cm^3 s^-1.
  // chem_full_step rejects, with std::invalid_argument, a value outside the
  // enumeration (reachable only through a cast). Appended at the struct tail.
  DplusH2Rate dplus_h2_rate = DplusH2Rate::ga08;
};

// ---------------------------------------------------------------------------
// Physical constants  (CGS)
//
// CODATA 2022 values converted to CGS, written to 10 significant digits.
// Constants that are exactly defined in the SI (k_B, h, e, and the values
// derived from them) terminate earlier and carry no uncertainty; G is only
// known to 6 significant digits.
// ---------------------------------------------------------------------------
namespace phys {
constexpr double k_B = 1.380649e-16;      // Boltzmann [erg/K] (exact)
constexpr double h_P = 6.62607015e-27;    // Planck [erg·s] (exact)
constexpr double hbar = 1.054571817e-27;  // reduced Planck h/2π [erg·s]
constexpr double m_p = 1.672621926e-24;   // proton mass [g]
constexpr double m_e = 9.109383714e-28;   // electron mass [g]
constexpr double m_u = 1.660539069e-24;   // atomic mass constant [g]
constexpr double qe = 4.803204713e-10;    // elementary charge [statC]
constexpr double pi = 3.141592653589793;  // π (nearest double)
constexpr double G = 6.67430e-8;          // gravitational [cm^3 g^-1 s^-2]
constexpr double sigma_B =
    5.670374419e-5;  // Stefan-Boltzmann [erg cm^-2 s^-1 K^-4]
constexpr double c_light = 2.99792458e10;  // speed of light [cm/s] (exact)
constexpr double eV_to_erg = 1.602176634e-12;  // [erg/eV] (exact)
constexpr double k_B_eV = 8.617333262e-5;      // Boltzmann [eV/K]
}  // namespace phys

namespace model {
constexpr double cr_photo_albedo = 0.6;
}  // namespace model

}  // namespace arche
