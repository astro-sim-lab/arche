// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// ice_evaporation_state.inc -- one metal_grain (Nakauchi2021) collapse state just
// below the evaporation of the water ice, shared by fixed_t_step_root.cc and
// coupled_step_stall.cc.  Include it inside the test's anonymous namespace, after
// models/metal_grain/traits.h and solve/chemistry.h.
//
// State: Z = 1 Z_sun, z = 0 (T_rad = 2.725 K), zeta0 = 0, one row of a one-zone
// collapse (metal_collapse, f_ret = 10): n_H = 6.013e13 cm^-3, T_out = 162.847 K,
// water ice H2O(gr) = 4.618e-6 per H nucleus.  Defines Model, Sp, kN, Abundances,
// the state constants (kNH ... kZeta0), abundances() and shielding().

#ifndef ARCHE_TESTS_ICE_EVAPORATION_STATE_INC
#define ARCHE_TESTS_ICE_EVAPORATION_STATE_INC

using Model = arche::Nakauchi2021;
using Sp = Model::Sp;
constexpr int kN = Model::N_sp;
using Abundances = std::array<double, kN>;

struct Entry {
  Sp sp;
  double y;
};

// metal_collapse G2 cell (Z = 1, zeta0 = 0, f_ret = 10, z = 0), output row 3662
// (step 36630); species not listed are 0.
constexpr Entry kY[] = {
    {Sp::H, 1.3856641916950973e-18},
    {Sp::H2, 0.49997830574838337},
    {Sp::e, 7.548645615732704e-32},
    {Sp::Hp, 1.4187132566001456e-36},
    {Sp::H2p, 1.1958628862838347e-40},
    {Sp::H3p, 1.2755294923530941e-34},
    {Sp::Hm, 9.331743631513237e-49},
    {Sp::He, 0.0833},
    {Sp::Hep, 3.614672229323812e-35},
    {Sp::Hepp, 8.124491061555291e-29},
    {Sp::HeHp, 5.028922123277636e-47},
    {Sp::D, 5.2120428441323516e-27},
    {Sp::HD, 2.58e-05},
    {Sp::Dp, 3.62601760560098e-45},
    {Sp::HDp, 2.6814459157338e-34},
    {Sp::Dm, 1.5400473723484504e-56},
    {Sp::C, 5.698208347086329e-31},
    {Sp::C2, 1.1999894247212994e-30},
    {Sp::CH, 2.1909318455765971e-35},
    {Sp::CH2, 4.606682176157478e-30},
    {Sp::CH3, 3.731154243910048e-31},
    {Sp::CH4, 1.0896898252652713e-10},
    {Sp::Cp, 1.3570301687311748e-34},
    {Sp::C2p, 1.6376590083934976e-37},
    {Sp::CHp, 7.10893427845051e-38},
    {Sp::CH2p, 3.2466433836040976e-41},
    {Sp::CH3p, 2.6326522418704766e-34},
    {Sp::CH4p, 5.871746411901498e-37},
    {Sp::CH5p, 1.361049814266091e-35},
    {Sp::O, 7.684797477217703e-19},
    {Sp::O2, 5.312640191795863e-05},
    {Sp::OH, 1.382132700274518e-22},
    {Sp::CO, 3.134454023572117e-14},
    {Sp::H2O, 3.0868054806761057e-06},
    {Sp::HCO, 4.0528704507381885e-28},
    {Sp::O2H, 1.3565000820596703e-25},
    {Sp::CO2, 7.531989040064228e-05},
    {Sp::H2CO, 2.234396825402877e-21},
    {Sp::H2O2, 1.639803718794749e-10},
    {Sp::Op, 1.9465501502120753e-38},
    {Sp::O2p, 8.540914545559113e-35},
    {Sp::OHp, 3.323496541151051e-38},
    {Sp::COp, 3.676173183052434e-39},
    {Sp::H2Op, 5.411653240747192e-38},
    {Sp::HCOp, 7.004862945481467e-31},
    {Sp::O2Hp, 1.9845866355811968e-38},
    {Sp::H3Op, 4.58371692802648e-28},
    {Sp::H2COp, 2.945441608610617e-39},
    {Sp::HOCOp, 6.495087839965902e-32},
    {Sp::H2COHp, 8.07317111086925e-34},
    {Sp::Li, 4.649999955894355e-10},
    {Sp::LiH, 4.410564510955878e-18},
    {Sp::Lip, 1.0761835844182933e-43},
    {Sp::Lim, 5.7027567629884295e-40},
    {Sp::LiHp, 2.311350902419624e-41},
    {Sp::Lipp, 1.411763417292426e-309},
    {Sp::Mg, 7.960000000003617e-07},
    {Sp::Mgp, 1.5553623529174242e-27},
    {Sp::Gr, 2.1143426593717135e-10},
    {Sp::Grp, 1.190605128304634e-16},
    {Sp::Gr2p, 1.2636175622663151e-20},
    {Sp::Grm, 1.1908578447096266e-16},
    {Sp::Gr2m, 3.564615002563786e-25},
    {Sp::H_p, 4.26194593820125e-32},
    {Sp::H_c, 2.1758203056899294e-06},
    {Sp::H2_p, 3.031664301841285e-14},
    {Sp::O_p, 4.70011187366851e-30},
    {Sp::O2_p, 4.654600776711579e-17},
    {Sp::OH_p, 2.8076758548166718e-25},
    {Sp::CO_p, 6.935271921314672e-26},
    {Sp::CO2_p, 5.988244922232136e-13},
    {Sp::H2O_p, 4.618027376399544e-06},
    {Sp::HO2_p, 4.3890186369020304e-30},
    {Sp::H2O2_p, 1.1266580236345048e-09},
    {Sp::HCO_p, 5.5596533408998046e-39},
    {Sp::H2CO_p, 7.574943057918082e-28},
    {Sp::C_p, 8.936117667709627e-44},
    {Sp::CH_p, 5.072348374139056e-48},
    {Sp::CH2_p, 1.6284716693532072e-42},
    {Sp::CH3_p, 1.98266424982647e-43},
    {Sp::CH4_p, 8.774350154488277e-23},
    {Sp::C_s, 0.00019368000000020614},
    {Sp::O_s, 0.00022539999999984412},
    {Sp::Mg_s, 3.9003999999999635e-05},
    {Sp::Na_s, 1.74e-06},
    {Sp::K_s, 1.07e-07},
    {Sp::Gr_v, 0.8114447018227979},
};

constexpr double kNH = 60130109867294.87;      // [cm^-3]
constexpr double kRho = 1.3408651024374486e-10;  // [g cm^-3]
constexpr double kLambdaJ = 45436306014399.52;   // Jeans length [cm]
constexpr double kTff = 181411648.0642562;       // free-fall time [s]
constexpr double kTout = 162.84744711810433;     // [K]
constexpr double kTrad = 2.725;                  // z = 0 [K]
constexpr double kZ = 1.0;                       // [Z_sun]
constexpr double kZeta0 = 0.0;                   // [s^-1]

Abundances abundances() {
  Abundances y{};
  for (const Entry& e : kY) y[e.sp] = e.y;
  return y;
}

// metal_collapse's shielding inputs at the state (src/apps/collapse_metal_grain).
arche::ChemShielding shielding(const Abundances& y, double T_K) {
  auto lsh = [&](double amu) {  // shielding length [cm]
    const double vD =
        std::sqrt(2.0 * arche::phys::k_B * T_K / (arche::phys::m_p * amu));
    return std::min(kLambdaJ, 6.0 * vD * kTff);
  };
  arche::ChemShielding s{};
  s.zeta = kZeta0 * (std::exp(-kRho * kLambdaJ / 96.0) + 7.6e-2) + 1.4e-22 * kZ;
  s.Nc_H = y[Sp::H] * kNH * lsh(1.0);
  s.Nc_H2 = y[Sp::H2] * kNH * lsh(2.0);
  s.Nc_HD = y[Sp::HD] * kNH * lsh(3.0);
  s.Nc_CII = y[Sp::Cp] * kNH * lsh(12.0);
  s.Nc_CI = y[Sp::C] * kNH * lsh(12.0);
  s.Nc_OI = y[Sp::O] * kNH * lsh(16.0);
  s.Nc_CO = y[Sp::CO] * kNH * lsh(28.0);
  s.Nc_H2O = y[Sp::H2O] * kNH * lsh(18.0);
  s.Nc_OH = y[Sp::OH] * kNH * lsh(17.0);
  s.cnt_column = kRho * kLambdaJ;
  return s;
}

#endif  // ARCHE_TESTS_ICE_EVAPORATION_STATE_INC
