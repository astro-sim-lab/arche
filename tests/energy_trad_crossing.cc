// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// energy_trad_crossing.cc — CTest gate for the radiative term of the energy equation
// across T_rad (solve/integrator.h): every radiative term vanishes at T = T_rad and has
// the sign of T - T_rad, so over one chemistry call (fixed density, no compression)
// radiation moves the gas temperature towards T_rad and never across it.  The
// start/end mean of the radiative term carried it across where the term is stiff; such
// a step is solved with the term at its end state.
//
// States: metal_grain, Z = 1 Z_sun, z = 20 (T_rad = 57.225 K), zeta0 = 1e-17 s^-1, two
// one-zone collapse states (metal_collapse output), shielding inputs as metal_collapse
// builds them:
//   tau1   n_H = 7.307e5 cm^-3, tau_cnt = 1.02.  Above T_rad the grain term has
//          T_gr = T_gas, just below it T_gr at its bound T_rad: the slope of L_rad just
//          below T_rad is 2e-5 of the one above, and the mean carries a step from above
//          far below.
//          That run's next step (dt = 1.6465e9 s) went from T_rad + 0.0067 K to
//          T_rad - 0.654 K.
//   tau30  n_H = 6.308e8 cm^-3, tau_cnt = 30.  The escape factor ~1/tau^2 flattens the
//          radiative form above T_rad, the collisional exchange below it is not
//          flattened: the mean carries a step from below above T_rad.
//          dt = 1e-3 t_ff = 5.6012e7 s.
// One call of chem_full_step<Nakauchi2021> (what chem_full_step_metal runs) per case;
// the end temperature T_end is the EOS inverse of e0 - dt Lambda_net (what the collapse
// driver applies before compression).
//
//   [p] Precondition (else the state does not test the rule): one step of width dt
//       with the mean alone (integ::coupled_step, which does not re-solve) crosses
//       T_rad by more than 0.1 K -- tau1 from T_rad + 0.0067 K ends below T_rad - 0.1 K,
//       tau30 from T_rad - 0.3 K above T_rad + 0.1 K; and the fixture is charge-neutral
//       (status.input_charge_imbalance <= 1e-10).  The same step through integ::be_step
//       re-solves (StepResult::rad_resolved) and ends between T0 and T_rad (within tol):
//       the rule itself, in both directions, without the error control of the call.
//   [a] Start above T_rad: T0 = T_rad + {0.0067, 0.03, 0.3, 3} K, dt x {0.1, 1, 10}:
//       T_rad - tol <= T_end <= T0.
//   [b] Start below T_rad: T0 = T_rad - {0.01, 0.3} K, same dt:  T0 <= T_end <=
//       T_rad + tol.
// tol: tau1 1e-3 rtol_T T_rad = 5.7e-6 K (rtol_T = 1e-4), far below the crossings of
// the mean and above the end state's Newton error.  tau30 1e-3 K: there CR and
// chemistry heating put the equilibrium at T_rad + 6.5e-5 K (both [b] starts end there
// over 10 dt), which T may legitimately reach; the mean's crossings are >= 2e-2 K.
// Without the re-solve, the be_step checks of [p] fail on both states and [a] on tau1.
// [b] on tau30 does not: there the call's step doubling refuses the mean's crossings
// (its full and half steps disagree), so [b] guards the call, not the rule.
//
//   [s] The same rule in integ::saha_step, on its own (the collapse runs have not
//       reached it): primordial (Nakauchi2019), n_H = 1e20 cm^-3, Saha composition at
//       T0 = 2500 K of H = 1, He, D, Li at their reference abundances, optically thin,
//       T_rad = T0 -+ 3 K.  Precondition: over h = 1e4 s the bracketed step with the
//       mean alone ends across T_rad by more than 0.1 K.  Then saha_step re-solves
//       (StepResult::rad_resolved), its T and y are bit-identical to the bracketed step
//       with the radiative term at the end state, and T lies between T0 and T_rad (tol
//       as tau1).  Over h = 1 s (no crossing) saha_step is bit-identical to the mean's
//       bracketed step and does not re-solve.
//
// Exit 0 when every check passes, 1 otherwise.  Reads data/metal_grain.h5
// (METAL_CHEM_TABLE) and data/primordial.h5 (PRIM_CHEM_TABLE).
// Usage: energy_trad_crossing [--out DIR]  (default: no file;
// DIR/energy_trad_crossing.tsv gets one row per call)

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>

#include "models/metal_grain/traits.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "thermo/eos.h"

#ifndef METAL_CHEM_TABLE
#error "METAL_CHEM_TABLE must name data/metal_grain.h5"
#endif
#ifndef PRIM_CHEM_TABLE
#error "PRIM_CHEM_TABLE must name data/primordial.h5"
#endif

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

using Model = arche::Nakauchi2021;
using Sp = Model::Sp;
constexpr int kN = Model::N_sp;
using Abundances = std::array<double, kN>;

// One abundance per H nucleus; species not listed are 0.
struct Entry {
  Sp sp;
  double y;
};

// tau1: metal_collapse row of step 15945 (the build before the re-solve).
constexpr Entry kTau1Y[] = {
    {Sp::H, 3.4239022118364505e-07},
    {Sp::H2, 0.49998042683200827},
    {Sp::e, 3.3302251441236313e-09},
    {Sp::Hp, 1.2123505528373865e-12},
    {Sp::H2p, 6.2204595899652335e-15},
    {Sp::H3p, 3.572983727663869e-11},
    {Sp::Hm, 6.8839675823985841e-14},
    {Sp::He, 0.083299999994726107},
    {Sp::Hep, 5.2738957274863013e-12},
    {Sp::Hepp, 2.7793931641377973e-25},
    {Sp::HeHp, 4.9318246145130773e-21},
    {Sp::D, 4.6946494696662091e-14},
    {Sp::HD, 2.5799999952775599e-05},
    {Sp::Dp, 1.0274184374925529e-20},
    {Sp::HDp, 2.7788927854646945e-16},
    {Sp::Dm, 5.7085063698939088e-21},
    {Sp::C, 1.6894476533409439e-11},
    {Sp::C2, 3.617024108976659e-20},
    {Sp::CH, 2.1380731149938251e-13},
    {Sp::CH2, 1.3677307731806476e-13},
    {Sp::CH3, 1.8083654240320621e-13},
    {Sp::CH4, 7.9897388466416047e-09},
    {Sp::Cp, 8.9213934947760247e-12},
    {Sp::C2p, 2.2851686064495598e-20},
    {Sp::CHp, 6.4672348922341545e-20},
    {Sp::CH2p, 6.5949917878826766e-18},
    {Sp::CH3p, 2.0502685476402992e-13},
    {Sp::CH4p, 2.8853657032962765e-19},
    {Sp::CH5p, 2.3979891252500309e-14},
    {Sp::O, 2.6942670221632971e-05},
    {Sp::O2, 7.6697476632603666e-05},
    {Sp::OH, 2.4110331181936286e-09},
    {Sp::CO, 7.1735301368870387e-05},
    {Sp::H2O, 1.2763866334638335e-08},
    {Sp::HCO, 6.878736309297428e-10},
    {Sp::O2H, 7.0812679310496552e-11},
    {Sp::CO2, 3.5700755265685428e-06},
    {Sp::H2CO, 3.6953659430063512e-13},
    {Sp::H2O2, 4.5381553276695404e-16},
    {Sp::Op, 8.9431254268319861e-16},
    {Sp::O2p, 9.0726763610836517e-11},
    {Sp::OHp, 3.4430828515516979e-15},
    {Sp::COp, 7.7007120304012832e-16},
    {Sp::H2Op, 6.7453623865339858e-15},
    {Sp::HCOp, 8.901674788494328e-10},
    {Sp::O2Hp, 1.9324164574013871e-15},
    {Sp::H3Op, 4.9502725818018775e-10},
    {Sp::H2COp, 9.9046306726960897e-14},
    {Sp::HOCOp, 2.7308930219812488e-12},
    {Sp::H2COHp, 9.7467407518720404e-15},
    {Sp::Li, 4.6499962843609341e-10},
    {Sp::LiH, 3.6514399513241531e-16},
    {Sp::Lip, 4.0925648648410082e-20},
    {Sp::Lim, 6.3774013186401095e-18},
    {Sp::LiHp, 1.5844927051631323e-21},
    {Sp::Mg, 7.9388796874587425e-07},
    {Sp::Mgp, 2.1120312546652732e-09},
    {Sp::Gr, 1.161800513766758e-11},
    {Sp::Grp, 8.6617993867981072e-15},
    {Sp::Gr2p, 1.3666632711995616e-19},
    {Sp::Grm, 1.8594562739933284e-10},
    {Sp::Gr2m, 6.2974130143422749e-11},
    {Sp::H_p, 4.6844398935920964e-27},
    {Sp::H_c, 2.2222088103432885e-06},
    {Sp::H2_p, 1.1170751879729213e-19},
    {Sp::O_p, 2.050553093011489e-17},
    {Sp::O2_p, 4.3905909181415578e-19},
    {Sp::OH_p, 5.0349640449618073e-14},
    {Sp::CO_p, 5.0689254458774904e-18},
    {Sp::CO2_p, 5.0255382967953897e-09},
    {Sp::H2O_p, 5.3592953676678672e-06},
    {Sp::HO2_p, 2.0797702601073027e-15},
    {Sp::H2O2_p, 2.9444716510293872e-13},
    {Sp::HCO_p, 9.0310718239527361e-21},
    {Sp::H2CO_p, 1.138085005239284e-17},
    {Sp::C_p, 2.9259321386805158e-28},
    {Sp::CH_p, 1.2085853666339091e-29},
    {Sp::CH2_p, 2.7621324111152881e-29},
    {Sp::CH3_p, 1.2413006448245386e-28},
    {Sp::CH4_p, 1.901249337378851e-23},
    {Sp::C_s, 0.00019367999999999786},
    {Sp::O_s, 0.00022540000000000182},
    {Sp::Mg_s, 3.9003999999999452e-05},
    {Sp::Na_s, 1.7400000000000001e-06},
    {Sp::K_s, 1.0700000000000001e-07},
    {Sp::Gr_v, 1},
};
// tau30: metal_collapse row of step 22700 (output stride 10).
constexpr Entry kTau30Y[] = {
    {Sp::H, 3.0695820071200935e-10},
    {Sp::H2, 0.49998031147673266},
    {Sp::e, 3.8116621792910384e-13},
    {Sp::Hp, 1.2661772779118914e-15},
    {Sp::H2p, 6.459453823765991e-18},
    {Sp::H3p, 4.258302507820754e-14},
    {Sp::Hm, 1.1107212836216273e-16},
    {Sp::He, 0.08329999999999443},
    {Sp::Hep, 5.568878124780884e-15},
    {Sp::Hepp, 1.4535985585682005e-26},
    {Sp::HeHp, 4.4175516885364424e-26},
    {Sp::D, 5.2276387740342116e-17},
    {Sp::HD, 2.5799999999946288e-05},
    {Sp::Dp, 1.1588596230984929e-23},
    {Sp::HDp, 1.4356842975760694e-18},
    {Sp::Dm, 3.745872215197864e-26},
    {Sp::C, 1.364671418109416e-14},
    {Sp::C2, 6.2083740946625e-27},
    {Sp::CH, 2.958073238842267e-17},
    {Sp::CH2, 1.9539678336335227e-16},
    {Sp::CH3, 3.6385882603032953e-16},
    {Sp::CH4, 9.662476293475645e-09},
    {Sp::Cp, 8.9452988768142e-15},
    {Sp::C2p, 3.3092276622414275e-27},
    {Sp::CHp, 2.1653175563047392e-23},
    {Sp::CH2p, 6.520256631458882e-21},
    {Sp::CH3p, 3.045856629990843e-16},
    {Sp::CH4p, 3.652279900302786e-22},
    {Sp::CH5p, 3.8551869050909016e-17},
    {Sp::O, 1.7577642904357746e-05},
    {Sp::O2, 7.978780346387113e-05},
    {Sp::OH, 5.9262069798980195e-12},
    {Sp::CO, 6.88318604639997e-05},
    {Sp::H2O, 1.2153862442288127e-13},
    {Sp::HCO, 2.6803169316236854e-12},
    {Sp::O2H, 4.373286977423097e-13},
    {Sp::CO2, 3.011652589115728e-06},
    {Sp::H2CO, 5.770355709912481e-16},
    {Sp::H2O2, 2.1897319100567432e-20},
    {Sp::Op, 9.603481579468283e-19},
    {Sp::O2p, 3.2948678974332377e-13},
    {Sp::OHp, 3.1203815208286028e-18},
    {Sp::COp, 7.776424611710872e-19},
    {Sp::H2Op, 5.940478891424002e-18},
    {Sp::HCOp, 2.322214310039501e-12},
    {Sp::O2Hp, 2.4411391707656168e-18},
    {Sp::H3Op, 6.6150559924041576e-12},
    {Sp::H2COp, 2.5919915998978257e-17},
    {Sp::HOCOp, 3.590579704113472e-15},
    {Sp::H2COHp, 5.520486595537038e-16},
    {Sp::Li, 4.649993924458754e-10},
    {Sp::LiH, 6.075535231938885e-16},
    {Sp::Lip, 1.7296830810667103e-22},
    {Sp::Lim, 4.1707195046010046e-22},
    {Sp::LiHp, 1.1393649541441167e-23},
    {Sp::Mg, 7.959774653612931e-07},
    {Sp::Mgp, 2.253463577716684e-11},
    {Sp::Gr, 2.0557512721017404e-10},
    {Sp::Grp, 1.1818523238270503e-11},
    {Sp::Gr2p, 1.4572099119770838e-14},
    {Sp::Grm, 4.2945724915033764e-11},
    {Sp::Gr2m, 1.9247715387822176e-13},
    {Sp::H_p, 3.630910570782115e-27},
    {Sp::H_c, 2.2222058239726125e-06},
    {Sp::H2_p, 9.594246145202929e-17},
    {Sp::O_p, 1.1300130201430164e-14},
    {Sp::O2_p, 3.876185922497436e-16},
    {Sp::OH_p, 1.596536919574179e-16},
    {Sp::CO_p, 4.117300159345607e-15},
    {Sp::CO2_p, 3.4668194356704044e-06},
    {Sp::H2O_p, 5.657925823145737e-06},
    {Sp::HO2_p, 1.9856997931576984e-17},
    {Sp::H2O2_p, 3.0373369768703496e-13},
    {Sp::HCO_p, 2.9623255322105313e-20},
    {Sp::H2CO_p, 2.74740464366652e-20},
    {Sp::C_p, 2.0189021776302064e-28},
    {Sp::CH_p, 1.426529121044844e-30},
    {Sp::CH2_p, 3.3619250901857614e-29},
    {Sp::CH3_p, 2.125121975335399e-28},
    {Sp::CH4_p, 1.9538024014530975e-20},
    {Sp::C_s, 0.00019368000000000168},
    {Sp::O_s, 0.0002254000000000071},
    {Sp::Mg_s, 3.900400000000292e-05},
    {Sp::Na_s, 1.74e-06},
    {Sp::K_s, 1.07e-07},
    {Sp::Gr_v, 1.0},
};

struct Fixture {
  const char* name;
  Abundances y;
  double nH;        // [cm^-3]
  double rho;       // [g cm^-3]
  double lambda_J;  // Jeans length [cm]
  double t_ff;      // free-fall time = t_eff [s]
  double dt;        // [s]
  double pre_dT0;   // start of the precondition step, T0 - T_rad [K]
  double tol;       // allowed distance beyond T_rad [K]
};

template <std::size_t M>
Abundances abundances(const Entry (&e)[M]) {
  Abundances y{};
  for (const Entry& x : e) y[x.sp] = x.y;
  return y;
}

constexpr double kTrad = 2.725 * 21.0;  // z = 20 [K]
constexpr double kZ = 1.0;              // [Z_sun]
constexpr double kZeta0 = 1.0e-17;      // [s^-1]

// metal_collapse's shielding inputs at a state (src/apps/collapse_metal_grain).
arche::ChemShielding shielding(const Fixture& f, double T_K) {
  auto lsh = [&](double amu) {  // shielding length [cm]
    const double vD = std::sqrt(2.0 * arche::phys::k_B * T_K / (arche::phys::m_p * amu));
    return std::min(f.lambda_J, 6.0 * vD * f.t_ff);
  };
  const Abundances& y = f.y;
  arche::ChemShielding s{};
  s.zeta = kZeta0 * (std::exp(-f.rho * f.lambda_J / 96.0) + 7.6e-2) + 1.4e-22 * kZ;
  s.Nc_H = y[Sp::H] * f.nH * lsh(1.0);
  s.Nc_H2 = y[Sp::H2] * f.nH * lsh(2.0);
  s.Nc_HD = y[Sp::HD] * f.nH * lsh(3.0);
  s.Nc_CII = y[Sp::Cp] * f.nH * lsh(12.0);
  s.Nc_CI = y[Sp::C] * f.nH * lsh(12.0);
  s.Nc_OI = y[Sp::O] * f.nH * lsh(16.0);
  s.Nc_CO = y[Sp::CO] * f.nH * lsh(28.0);
  s.Nc_H2O = y[Sp::H2O] * f.nH * lsh(18.0);
  s.Nc_OH = y[Sp::OH] * f.nH * lsh(17.0);
  s.cnt_column = f.rho * f.lambda_J;
  return s;
}

// m_H / m_p of the default mass per H nucleus (ChemParams::mass_per_h = Constant).
constexpr double kMH = arche::kMassPerHConstant;

arche::ChemParams params() {
  arche::ChemParams p{};
  p.T_rad = kTrad;
  p.Z_metal = kZ;
  p.T_gr_K = kTrad;
  p.zeta = kZeta0;
  // The fixtures are states of metal_collapse runs with the defaults before
  // the switch to cascade, emitter_field and mix, and tau1 needs the
  // tgas_field bound T_gr = T_rad below T_rad (header): keep those choices,
  // not the ChemParams{} defaults.
  p.h2heat_ncr = arche::H2HeatNcr::Omukai2000;
  p.grain_balance = arche::GrainBalance::TgasField;
  p.photo_reverse_field = arche::PhotoReverseField::Tgas;
  return p;
}

struct Result {
  bool failed = true;
  double T_end = 0.0, tau = 0.0, L_net = 0.0, L_gr = 0.0, charge = 0.0;
  int resolves = 0, resolve_failures = 0;
};

// One call from (f.y, T0) over dt; T_end from e(y0, T0) - dt Lambda_net at the end
// composition.
Result step(const arche::MetalGrainTable& tbl, const Fixture& f, double T0, double dt) {
  arche::ChemCell<Model> cell;
  cell.state.y = f.y;
  cell.state.nH = f.nH;
  cell.state.T_K = T0;
  const auto c0 = arche::thermo::make_eos_composition<Model>(f.y, kMH);
  cell.state.mu = arche::thermo::mean_molecular_weight(c0);
  cell.state.gamma = arche::thermo::adiabatic_index(c0, T0);
  const arche::ChemFullRates r =
      arche::chem_full_step<Model>(cell, dt, params(), shielding(f, T0), tbl);
  Result out;
  out.failed = r.solver_failed;
  out.charge = r.status.input_charge_imbalance;
  out.resolves = r.status.trad_resolves;
  out.resolve_failures = r.status.trad_resolve_failures;
  if (out.failed) return out;
  const double e1 = arche::thermo::specific_internal_energy(c0, T0) - dt * r.Lambda_net;
  out.T_end = arche::thermo::temperature_from_specific_internal_energy(
      arche::thermo::make_eos_composition<Model>(cell.state.y, kMH), e1);
  out.tau = r.tau_cnt;
  out.L_net = r.Lambda_net;
  out.L_gr = r.Lambda_gr;
  return out;
}

// One step of width h from (f.y, T0), set up as chem_integrate_adaptive sets up its
// first attempt: with the start/end mean alone (integ::coupled_step, which does not
// re-solve) and through integ::be_step.
struct SingleStep {
  arche::integ::StepResult<Model> mean, be;
};
SingleStep single_step(const arche::MetalGrainTable& tbl, const Fixture& f, double T0,
                       double h) {
  arche::ChemParams p = params();
  const arche::ChemShielding s = shielding(f, T0);
  p.zeta = s.zeta;
  arche::integ::Radiative r0;
  arche::integ::continuum_at<Model>(f.nH, T0, p, s, r0);
  p.T_gr_K = r0.T_gr;
  const arche::integ::Tolerance tol{p.rtol, p.atol, p.rtol_T};
  const arche::integ::EscOf<Model> es{};
  return {arche::integ::coupled_step<Model>(f.nH, f.y, T0, h, p, s, es, tbl, tol),
          arche::integ::be_step<Model>(f.nH, f.y, T0, h, p, s, es, tbl, tol)};
}

// [s]: saha_step against bracketed_T_step with each form of the radiative term.
void saha_checks() {
  using Prim = arche::Nakauchi2019;
  using PSp = Prim::Sp;
  using PY = std::array<double, Prim::N_sp>;
  const arche::ZeroMetalTable tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
  constexpr double kNHs = 1.0e20, kT0 = 2500.0;  // [cm^-3], [K]
  for (double side : {+1.0, -1.0}) {  // T0 above (+1) or below (-1) T_rad
    arche::ChemParams p{};
    p.T_rad = kT0 - side * 3.0;
    p.h2heat_ncr = arche::H2HeatNcr::Omukai2000;  // as params() (no effect above 1e13 cm^-3)
    PY totals{}, y0{};
    totals[PSp::H] = 1.0;
    totals[PSp::He] = arche::zero_metal::yHe;
    totals[PSp::D] = arche::zero_metal::yD;
    totals[PSp::Li] = arche::zero_metal::yLi;
    const std::string tag =
        std::string("[s] T0 = T_rad ") + (side > 0 ? "+" : "-") + "3 K";
    if (!arche::integ::saha_at<Prim>(kNHs, kT0, p, tbl, totals, y0)) {
      check(false, tag + ": Saha state at T0");
      continue;
    }
    const arche::ChemShielding sh{};
    const arche::integ::Tolerance tol{p.rtol, p.atol, p.rtol_T};
    const arche::integ::EscOf<Prim> es{};
    auto at = [&](const arche::integ::Context<Prim>& c, double T, PY& y) {
      return arche::integ::saha_at<Prim>(c.nH, T, p, tbl, y0, y);
    };
    auto bracketed = [&](double h, bool rad_implicit) {
      return arche::integ::bracketed_T_step<Prim>(kNHs, y0, kT0, h, p, sh, es, tbl, tol,
                                                  at, nullptr, nullptr, false, 0.0,
                                                  rad_implicit);
    };
    auto same = [](const arche::integ::StepResult<Prim>& a,
                   const arche::integ::StepResult<Prim>& b) {
      return a.ok && b.ok && a.T == b.T && a.y == b.y;
    };
    const double tolT = 1.0e-3 * p.rtol_T * p.T_rad;  // [K]
    {
      const double h = 1.0e4;  // [s]
      const auto mean = bracketed(h, false);
      char buf[160];
      std::snprintf(buf, sizeof buf, "%s, h = %.0e s: mean alone ends at T_rad %+.4f K",
                    tag.c_str(), h, mean.T - p.T_rad);
      std::printf("%s\n", buf);
      check(mean.ok && side * (mean.T - p.T_rad) < -0.1,
            std::string(buf) + " (crosses T_rad by > 0.1 K)");
      const auto s = arche::integ::saha_step<Prim>(kNHs, y0, kT0, h, p, sh, es, tbl, tol);
      check(s.ok && s.rad_resolved, tag + ": saha_step re-solves");
      check(same(s, bracketed(h, true)), tag + ": saha_step = end-state bracketed step");
      check(side * (s.T - p.T_rad) >= -tolT && side * (s.T - kT0) <= 0.0,
            tag + ": saha_step ends between T_rad and T0");
    }
    {
      const double h = 1.0;  // [s]
      const auto s = arche::integ::saha_step<Prim>(kNHs, y0, kT0, h, p, sh, es, tbl, tol);
      check(s.ok && !s.rad_resolved && same(s, bracketed(h, false)),
            tag + ", h = 1 s: saha_step = mean bracketed step, no re-solve");
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  std::string out;
  for (int k = 1; k < argc; ++k) {
    if (std::strcmp(argv[k], "--out") == 0 && k + 1 < argc) {
      out = argv[++k];
    } else {
      std::fprintf(stderr, "usage: energy_trad_crossing [--out DIR]\n");
      return 2;
    }
  }
  std::FILE* tsv = nullptr;
  if (!out.empty()) {
    std::error_code ec;
    std::filesystem::create_directories(out, ec);
    tsv = std::fopen((out + "/energy_trad_crossing.tsv").c_str(), "w");
    if (tsv)
      std::fprintf(tsv,
                   "state\tpart\tT0_minus_Trad_K\tdt_s\tT_end_minus_Trad_K\ttau_cnt\t"
                   "Lambda_net\tLambda_gr\ttrad_resolves\ttrad_resolve_failures\n");
  }
  const arche::MetalGrainTable tbl = arche::make_metal_grain_table(METAL_CHEM_TABLE);
  const Fixture fixtures[] = {
      {"tau1", abundances(kTau1Y), 730727.361537464, 1.6294778450333435e-18,
       2.4434309133585626e17, 1645634875645.2065, 1.6465e9, +0.0067,
       1.0e-3 * 1.0e-4 * kTrad},
      {"tau30", abundances(kTau30Y), 630755903.2496243, 1.406547536151844e-15,
       8323060085303211.0, 56011925895.43523, 1.0e-3 * 56011925895.43523, -0.3,
       1.0e-3},
  };
  for (const Fixture& f : fixtures) {
    const double tol = f.tol;
    {
      const double T0 = kTrad + f.pre_dT0;
      const SingleStep one = single_step(tbl, f, T0, f.dt);
      const double T1 = one.mean.ok ? one.mean.T : std::nan("");
      char buf[200];
      std::snprintf(buf, sizeof buf,
                    "[p] %s: mean alone from T_rad %+g K over %.4e s ends at "
                    "T_rad %+.4f K",
                    f.name, f.pre_dT0, f.dt, T1 - kTrad);
      std::printf("%s\n", buf);
      check(f.pre_dT0 > 0.0 ? T1 < kTrad - 0.1 : T1 > kTrad + 0.1,
            std::string(buf) + " (crosses T_rad by > 0.1 K)");
      const double side = f.pre_dT0 > 0.0 ? 1.0 : -1.0;
      const double Tb = one.be.T;
      check(one.be.ok && one.be.rad_resolved,
            std::string("[p] ") + f.name + ": be_step re-solves");
      check(one.be.ok && side * (Tb - kTrad) >= -tol && side * (Tb - T0) <= 0.0,
            std::string("[p] ") + f.name + ": be_step ends between T_rad and T0 (T_rad " +
                std::to_string(Tb - kTrad) + " K)");
      const Result r = step(tbl, f, T0, f.dt);
      check(r.charge <= 1.0e-10, std::string("[p] ") + f.name + " charge-neutral");
    }
    struct Case {
      const char* part;
      double dT0;
    };
    const Case cases[] = {{"a", 0.0067}, {"a", 0.03}, {"a", 0.3}, {"a", 3.0},
                          {"b", -0.01},  {"b", -0.3}};
    for (const Case& c : cases) {
      for (double m : {0.1, 1.0, 10.0}) {
        const double T0 = kTrad + c.dT0, dt = m * f.dt;
        const Result r = step(tbl, f, T0, dt);
        char buf[220];
        std::snprintf(buf, sizeof buf,
                      "[%s] %s: T0 = T_rad %+g K, dt = %.4e s: T_end - T_rad = %+.6e K "
                      "(tau_cnt %.4f)",
                      c.part, f.name, c.dT0, dt, r.T_end - kTrad, r.tau);
        check(!r.failed, std::string(buf) + " solved");
        if (r.failed) continue;
        if (c.dT0 > 0.0) {
          check(r.T_end >= kTrad - tol, std::string(buf) + " not below T_rad");
          check(r.T_end <= T0, std::string(buf) + " not above T0");
        } else {
          check(r.T_end <= kTrad + tol, std::string(buf) + " not above T_rad");
          check(r.T_end >= T0, std::string(buf) + " not below T0");
        }
        if (tsv)
          std::fprintf(tsv, "%s\t%s\t%+.4g\t%.6e\t%+.9e\t%.6f\t%.6e\t%.6e\t%d\t%d\n",
                       f.name, c.part, c.dT0, dt, r.T_end - kTrad, r.tau, r.L_net, r.L_gr,
                       r.resolves, r.resolve_failures);
      }
    }
  }
  if (tsv) std::fclose(tsv);
  saha_checks();
  std::printf("energy_trad_crossing: %d checks, %d failed\n", g_total, g_fail);
  return g_fail == 0 ? 0 : 1;
}
