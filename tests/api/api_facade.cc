// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// api_facade.cc — test of the C++ facade of libarche (api/arche_api.h).
//
// Includes only api/arche_api.h and links only arche::arche.  Checks, for the
// per-model, runtime-dispatch and registry entry points:
//   - one step of each model completes (solver_failed == 0), and the dispatched
//     step gives bit-identical rates to the per-model step;
//   - for every registered model: mu (bit for bit), gamma (to 4 epsilon) and e
//     (to 8 epsilon) against the EOS written out in this file, de/dT of e
//     against the heat capacity of gamma, T -> e -> T round trips, energy
//     clamps and NaN propagation, read-only thermo queries,
//     model_cell_reset (a pooled cell then steps bit-identically to a fresh
//     one), neutralisation of charged input and rejection of strongly charged
//     input, and a stiff start.
//
// Usage:  api_facade [primordial.h5] [metal_grain.h5]
//   (defaults to the tables of the source tree, PRIM_CHEM_TABLE / METAL_CHEM_TABLE)
// Exit status 0 on success, 1 on a failure.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "api/arche_api.h"

namespace zm = arche::zero_metal;
namespace mg = arche::metal_grain;

namespace {

constexpr double kBoltzmannCgs = 1.380649e-16;
constexpr double kProtonMassCgs = 1.672621926e-24;
// T -> e -> T round trips over [1, 1e12] K stay within 8.8e-15 relative
// (model_T_from_e, api/arche_api.h; the secant iteration stops at a step of 1e-14
// in log T); the check allows twice the step.
constexpr double kRoundTripTolerance = 2.0e-14;
// Relative tolerance of gamma against the EOS written out here: 4 epsilon.
constexpr double kGammaTolerance = 4.0 * std::numeric_limits<double>::epsilon();
// Relative tolerance of e against the EOS written out here: 8 epsilon (two sums,
// each of which a compiler may contract with FMA).
constexpr double kEnergyTolerance = 8.0 * std::numeric_limits<double>::epsilon();
// de/dT (central difference, relative step 1e-4) against the heat capacity
// k_B / ((gamma - 1) mu m_p): c_H2 is itself a central difference of the
// rotational energy (relative step 1e-3), within 1e-7 of d e_H2 / dT.
constexpr double kHeatCapacityTolerance = 1.0e-6;

bool same_bits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

int species_index(const arche::ModelRuntime& model, const char* name) {
  const char* const* names = arche::model_species(model);
  for (int i = 0; i < arche::model_n_species(model); ++i) {
    if (std::strcmp(names[i], name) == 0) return i;
  }
  return -1;
}

void set_species(const arche::ModelRuntime& model, arche::ModelCell& cell,
                 const char* name, double value, bool required = true) {
  const int i = species_index(model, name);
  if (i < 0) {
    if (required)
      throw std::runtime_error(std::string("missing species: ") + name);
    return;
  }
  arche::model_cell_y(cell)[i] = value;
}

void load_test_state(const arche::ModelRuntime& model, arche::ModelCell& cell,
                     int variant) {
  double* y = arche::model_cell_y(cell);
  const int nsp = arche::model_n_species(model);
  for (int i = 0; i < nsp; ++i) y[i] = 0.0;

  const double y_h2 = (variant == 0) ? 0.12 : 0.025;
  const double y_hp = (variant == 0) ? 2.0e-4 : 3.0e-6;
  set_species(model, cell, "H", 1.0 - 2.0 * y_h2 - y_hp);
  set_species(model, cell, "H2", y_h2);
  // Charge-neutral, as model_step requires of its input: the electrons balance
  // H+ and, in the metal models, C+.
  const double y_cp = (species_index(model, "C+") >= 0)
                          ? ((variant == 0) ? 1.0e-6 : 3.0e-7)
                          : 0.0;
  set_species(model, cell, "e", y_hp + y_cp);
  set_species(model, cell, "H+", y_hp);
  set_species(model, cell, "He", arche::abundance_ref::yHe);
  set_species(model, cell, "C+", y_cp, false);
  set_species(model, cell, "O", (variant == 0) ? 2.0e-6 : 7.0e-7, false);
  set_species(model, cell, "CO", (variant == 0) ? 5.0e-7 : 2.0e-8, false);

  arche::model_cell_nH(cell) = (variant == 0) ? 1.0e10 : 3.0e6;
  arche::model_cell_T_K(cell) = (variant == 0) ? 750.0 : 320.0;
  arche::model_cell_mu(cell) = (variant == 0) ? 9.25 : 8.75;
  arche::model_cell_gamma(cell) = (variant == 0) ? 1.125 : 1.375;
}

struct VisibleState {
  std::vector<double> y;
  double nH;
  double T_K;
  double mu;
  double gamma;
};

VisibleState snapshot(const arche::ModelRuntime& model,
                      arche::ModelCell& cell) {
  const int nsp = arche::model_n_species(model);
  const double* y = arche::model_cell_y(cell);
  return {std::vector<double>(y, y + nsp), arche::model_cell_nH(cell),
          arche::model_cell_T_K(cell), arche::model_cell_mu(cell),
          arche::model_cell_gamma(cell)};
}

bool same_visible(const arche::ModelRuntime& model, arche::ModelCell& cell,
                  const VisibleState& expected) {
  const int nsp = arche::model_n_species(model);
  return static_cast<int>(expected.y.size()) == nsp &&
         std::memcmp(arche::model_cell_y(cell), expected.y.data(),
                     static_cast<std::size_t>(nsp) * sizeof(double)) == 0 &&
         same_bits(arche::model_cell_nH(cell), expected.nH) &&
         same_bits(arche::model_cell_T_K(cell), expected.T_K) &&
         same_bits(arche::model_cell_mu(cell), expected.mu) &&
         same_bits(arche::model_cell_gamma(cell), expected.gamma);
}

bool same_rates(const arche::ChemFullRates& a, const arche::ChemFullRates& b) {
  return same_bits(a.Lambda_net, b.Lambda_net) &&
         same_bits(a.Lambda_line, b.Lambda_line) &&
         same_bits(a.Lambda_cnt, b.Lambda_cnt) &&
         same_bits(a.Lambda_chem, b.Lambda_chem) &&
         same_bits(a.Gamma_CR, b.Gamma_CR) && same_bits(a.Gamma_X, b.Gamma_X) &&
         same_bits(a.Lambda_H2, b.Lambda_H2) &&
         same_bits(a.Lambda_HD, b.Lambda_HD) &&
         same_bits(a.Lambda_Lya, b.Lambda_Lya) &&
         same_bits(a.Lambda_CO, b.Lambda_CO) &&
         same_bits(a.Lambda_OH, b.Lambda_OH) &&
         same_bits(a.Lambda_H2O, b.Lambda_H2O) &&
         same_bits(a.Lambda_CII, b.Lambda_CII) &&
         same_bits(a.Lambda_CI, b.Lambda_CI) &&
         same_bits(a.Lambda_OI, b.Lambda_OI) &&
         same_bits(a.Lambda_gr, b.Lambda_gr) &&
         same_bits(a.Lambda_gas, b.Lambda_gas) && same_bits(a.k_gas, b.k_gas) &&
         same_bits(a.k_gr, b.k_gr) && same_bits(a.T_gr_K, b.T_gr_K) &&
         a.solver_failed == b.solver_failed &&
         a.conservation_projected == b.conservation_projected;
}

// Independent transcription of the kernel's c_H2 (thermo/h2_thermodynamics.h):
// para/ortho rotational sums with K_max = 20 through 1000 K and enough states
// above it that the last Boltzmann exponent is >= 60, Boltzmann factors built by
// recurrence and re-anchored by exp every 16th level, the rigid-rotor expansion
// above 1e6 K, and the vibrational term through expm1.
double reference_c_H2(double T_K) {
  double c_rot;
  if (T_K > 1.0e6) {
    const double theta_over_T = 85.4 / T_K;
    c_rot = 1.0 + theta_over_T * theta_over_T / 45.0;
  } else {
    int K_max = 20;
    if (T_K > 1.0e3) {
      const double root = 0.5 * (std::sqrt(1.0 + 240.0 * T_K / 85.4) - 1.0);
      K_max = std::max(20, static_cast<int>(std::ceil(root)));
    }
    constexpr double eps = 1.0e-3;
    const double T_b = (1.0 - eps) * T_K;
    const double T_f = (1.0 + eps) * T_K;
    const double rb = std::exp(-85.4 / T_b);
    const double rf = std::exp(-85.4 / T_f);
    const double rb2 = rb * rb, rf2 = rf * rf;
    double gb = 1.0, gf = 1.0;
    double sb = 1.0, sf = 1.0;
    double Zp_b = 0.0, Zp_f = 0.0, Xp_b = 0.0, Xp_f = 0.0;
    double Zo_b = 0.0, Zo_f = 0.0, Xo_b = 0.0, Xo_f = 0.0;
    for (int K = 0; K <= K_max; ++K) {
      const double E = 85.4 * static_cast<double>(K * (K + 1));
      if (K > 0 && K % 16 == 0) {
        const double E2K = 85.4 * static_cast<double>(2 * K);
        gb = std::exp(-E / T_b);
        gf = std::exp(-E / T_f);
        sb = std::exp(-E2K / T_b);
        sf = std::exp(-E2K / T_f);
      } else if (K > 0) {
        sb *= rb2;
        sf *= rf2;
        gb *= sb;
        gf *= sf;
      }
      const double wb = static_cast<double>(2 * K + 1) * gb;
      const double wf = static_cast<double>(2 * K + 1) * gf;
      if (K % 2 == 0) {
        Zp_b += wb;
        Zp_f += wf;
        Xp_b += E * wb;
        Xp_f += E * wf;
      } else {
        Zo_b += wb;
        Zo_f += wf;
        Xo_b += E * wb;
        Xo_f += E * wf;
      }
    }
    const double Erot_f = 0.25 * (Xp_f / Zp_f) + 0.75 * (Xo_f / Zo_f);
    const double Erot_b = 0.25 * (Xp_b / Zp_b) + 0.75 * (Xo_b / Zo_b);
    c_rot = (Erot_f - Erot_b) / (2.0 * eps * T_K);
  }
  const double x = 6.1e3 / T_K;
  double c_vib = 0.0;
  if (x <= 1.0e2) {
    const double em1 = std::expm1(x);
    c_vib = (x * x * (em1 + 1.0)) / (em1 * em1);
  }
  return 1.5 + c_rot + c_vib;
}

// Independent transcription of the kernel's e_H2 (thermo/h2_thermodynamics.h):
// 1.5 T, plus the rotational energy of para (from K = 0) and ortho (from K = 1)
// over the same states and Boltzmann factors as reference_c_H2, plus the
// vibrational energy 6100 K / expm1(6100 K / T); above 1e6 K the rigid-rotor
// expansion T - 85.4/3 - 85.4^2/(45 T) - 1.5 * 85.4.
double reference_e_H2(double T_K) {
  double e_rot;
  if (T_K > 1.0e6) {
    e_rot = T_K - 85.4 / 3.0 - 85.4 * 85.4 / (45.0 * T_K) - 1.5 * 85.4;
  } else {
    int K_max = 20;
    if (T_K > 1.0e3) {
      const double root = 0.5 * (std::sqrt(1.0 + 240.0 * T_K / 85.4) - 1.0);
      K_max = std::max(20, static_cast<int>(std::ceil(root)));
    }
    const double r = std::exp(-85.4 / T_K);
    const double r2 = r * r;
    double g = 1.0, s = 1.0;
    double Zp = 0.0, Xp = 0.0, Zo = 0.0, Xo = 0.0;
    for (int K = 0; K <= K_max; ++K) {
      if (K > 0 && K % 16 == 0) {
        g = std::exp(-85.4 * static_cast<double>(K * (K + 1)) / T_K);
        s = std::exp(-85.4 * static_cast<double>(2 * K) / T_K);
      } else if (K > 0) {
        s *= r2;
        g *= s;
      }
      const double w = static_cast<double>(2 * K + 1) * g;
      if (K % 2 == 0) {
        Zp += w;
        Xp += 85.4 * static_cast<double>(K * (K + 1)) * w;
      } else {
        Zo += w;
        Xo += 85.4 * static_cast<double>(K * (K + 1) - 2) * w;
      }
    }
    e_rot = 0.25 * (Xp / Zp) + 0.75 * (Xo / Zo);
  }
  const double x = 6.1e3 / T_K;
  const double e_vib = (x <= 1.0e2) ? 6.1e3 / std::expm1(x) : 0.0;
  return 1.5 * T_K + e_rot + e_vib;
}

double particle_sum(const arche::ModelRuntime& model,
                    const arche::ModelCell& cell, bool include_H2) {
  const double* y = arche::model_cell_y(cell);
  const auto value = [&](const char* name) {
    const int i = species_index(model, name);
    return (i >= 0) ? y[i] : 0.0;
  };
  double sum = value("H");
  if (include_H2) sum += value("H2");
  sum += value("e");
  sum += value("H+");
  sum += value("He");
  if (species_index(model, "He+") >= 0) sum += value("He+");
  if (species_index(model, "He++") >= 0) sum += value("He++");
  return sum;
}

void load_thermo_composition(const arche::ModelRuntime& model,
                             arche::ModelCell& cell, int variant) {
  double* y = arche::model_cell_y(cell);
  for (int i = 0; i < arche::model_n_species(model); ++i) y[i] = 0.0;
  if (variant == 0) {
    set_species(model, cell, "H", 0.9999);
    set_species(model, cell, "H2", 0.0);
    set_species(model, cell, "e", 1.0e-4);
    set_species(model, cell, "H+", 1.0e-4);
    set_species(model, cell, "He", arche::abundance_ref::yHe);
  } else if (variant == 1) {
    set_species(model, cell, "H", 0.02);
    set_species(model, cell, "H2", 0.48995);
    set_species(model, cell, "e", 1.0e-4);
    set_species(model, cell, "H+", 1.0e-4);
    set_species(model, cell, "He", arche::abundance_ref::yHe);
  } else {
    const bool has_He_plus = species_index(model, "He+") >= 0;
    const bool has_He_double_plus = species_index(model, "He++") >= 0;
    const double y_He = has_He_plus ? 0.01 : arche::abundance_ref::yHe;
    const double y_He_plus =
        has_He_double_plus
            ? 0.03
            : (has_He_plus ? arche::abundance_ref::yHe - y_He : 0.0);
    const double y_He_double_plus =
        has_He_double_plus
            ? arche::abundance_ref::yHe - y_He - y_He_plus
            : 0.0;
    const double y_H_plus = 0.9999;
    set_species(model, cell, "H", 1.0e-4);
    set_species(model, cell, "H2", 0.0);
    set_species(model, cell, "e",
                y_H_plus + y_He_plus + 2.0 * y_He_double_plus);
    set_species(model, cell, "H+", y_H_plus);
    set_species(model, cell, "He", y_He);
    set_species(model, cell, "He+", y_He_plus, false);
    set_species(model, cell, "He++", y_He_double_plus, false);
  }
  set_species(model, cell, "C", variant == 0 ? 1.0e-12 : 1.0e-4, false);
  set_species(model, cell, "O", variant == 0 ? 1.0e-12 : 2.0e-4, false);
}

struct ThermoResult {
  double max_relative_error;
  int max_variant;
  double max_T_K;
};

ThermoResult verify_thermo(const arche::ModelRuntime& model,
                           arche::ModelCell& cell) {
  constexpr double temperatures[] = {2.725,     10.0,   100.0,
                                      500.0,     1.0e3,  1000.0001,
                                      1200.0,    1.0e4,  1.0e8};
  double max_relative_error = 0.0;
  int max_variant = -1;
  double max_temperature = 0.0;
  for (int variant = 0; variant < 3; ++variant) {
    load_thermo_composition(model, cell, variant);
    arche::model_cell_nH(cell) = 4.0e7;
    arche::model_cell_T_K(cell) = 1234.5;
    arche::model_cell_mu(cell) = 7.25;
    arche::model_cell_gamma(cell) = 1.125;
    const VisibleState before = snapshot(model, cell);

    constexpr double yHe = arche::abundance_ref::yHe;
    const double expected_mu =
        (1.0 + 4.0 * yHe) / particle_sum(model, cell, true);
    const double actual_mu = arche::model_mu_from_y(cell);
    if (!same_bits(actual_mu, expected_mu))
      throw std::runtime_error("mu query does not bit-match the kernel EOS");

    for (double T_K : temperatures) {
      const double expected_gamma =
          1.0 + (1.0 + 4.0 * yHe) /
                    (actual_mu *
                     (1.5 * particle_sum(model, cell, false) +
                      reference_c_H2(T_K) *
                          arche::model_cell_y(cell)[species_index(model, "H2")]));
      const double actual_gamma = arche::model_gamma_from_y(cell, T_K);
      // gamma is compared to kGammaTolerance, not bit for bit: with FMA a
      // compiler may fuse either product of 1.5 * sum + c_H2 * y_H2, and the
      // choice can differ between libarche and this file (1 ulp).
      if (!(std::abs(actual_gamma - expected_gamma) <=
            kGammaTolerance * std::abs(expected_gamma)))
        throw std::runtime_error("gamma query differs from the kernel EOS");

      const double y_H2 =
          arche::model_cell_y(cell)[species_index(model, "H2")];
      const double expected_e =
          kBoltzmannCgs *
          (1.5 * particle_sum(model, cell, false) * T_K +
           reference_e_H2(T_K) * y_H2) /
          ((1.0 + 4.0 * yHe) * kProtonMassCgs);
      const double e_cgs = arche::model_e_from_T(cell, T_K);
      if (!(std::abs(e_cgs - expected_e) <= kEnergyTolerance * expected_e))
        throw std::runtime_error("energy query differs from the kernel EOS");
      const double h = 1.0e-4 * T_K;
      const double dedT = (arche::model_e_from_T(cell, T_K + h) -
                           arche::model_e_from_T(cell, T_K - h)) /
                          (2.0 * h);
      const double c_V =
          kBoltzmannCgs / ((actual_gamma - 1.0) * actual_mu * kProtonMassCgs);
      if (!(std::abs(dedT / c_V - 1.0) <= kHeatCapacityTolerance))
        throw std::runtime_error(
            "de/dT differs from the heat capacity of gamma");
      const double recovered = arche::model_T_from_e(cell, e_cgs);
      const double relative_error = std::abs(recovered - T_K) / T_K;
      const double tolerance = kRoundTripTolerance;
      if (relative_error > max_relative_error) {
        max_relative_error = relative_error;
        max_variant = variant;
        max_temperature = T_K;
      }
      if (relative_error > tolerance) {
        std::fprintf(stderr,
                     "thermo round-trip failure: model=%s variant=%d "
                     "T=%.17g recovered=%.17g rel=%.17g\n",
                     arche::model_name(model), variant, T_K, recovered,
                     relative_error);
        throw std::runtime_error("T -> e -> T relative error exceeds tolerance");
      }
    }
    if (!same_visible(model, cell, before))
      throw std::runtime_error("thermo query modified visible cell state");
  }
  constexpr double invalid_temperatures[] = {
      0.0, -100.0, std::numeric_limits<double>::quiet_NaN(),
      std::numeric_limits<double>::infinity(),
      -std::numeric_limits<double>::infinity()};
  for (double T_K : invalid_temperatures) {
    if (!std::isnan(arche::model_gamma_from_y(cell, T_K)))
      throw std::runtime_error("gamma query accepted a nonphysical temperature");
    if (!std::isnan(arche::model_e_from_T(cell, T_K)))
      throw std::runtime_error("energy query accepted a nonphysical temperature");
  }
  load_thermo_composition(model, cell, 1);
  if (arche::model_T_from_e(cell, -1.0e300) != 1.0)
    throw std::runtime_error("lower energy clamp failed");
  constexpr double T_above_lower_clamp = 1.0001;
  const double e_above_lower_clamp =
      arche::model_e_from_T(cell, T_above_lower_clamp);
  const double recovered_above_lower_clamp =
      arche::model_T_from_e(cell, e_above_lower_clamp);
  if (!(recovered_above_lower_clamp > 1.0) ||
      std::abs(recovered_above_lower_clamp - T_above_lower_clamp) /
              T_above_lower_clamp >
          kRoundTripTolerance)
    throw std::runtime_error("temperature inversion is discontinuous above 1 K");
  if (!std::isnan(arche::model_T_from_e(
          cell, std::numeric_limits<double>::quiet_NaN())))
    throw std::runtime_error("NaN energy did not propagate through inversion");
  if (std::abs(arche::model_T_from_e(cell, 1.0e300) - 1.0e12) > 1.0e-3)
    throw std::runtime_error("upper energy clamp failed");
  return {max_relative_error, max_variant, max_temperature};
}

void verify_reset(const arche::ModelRuntime& model, arche::ModelCell& pooled,
                  arche::ModelCell& fresh) {
  const bool is_metal = std::string(arche::model_name(model)).find("2021") !=
                        std::string::npos;
  arche::ChemParams params{};
  params.T_rad = 2.725;
  params.T_gr_K = 500.0;
  params.Z_metal = is_metal ? 1.0e-3 : 0.0;
  arche::ChemShielding shield{};
  shield.zeta = 1.0e-17;
  if (is_metal) {
    shield.Nc_CO = 1.0e19;
    shield.Nc_CII = 1.0e19;
    shield.Nc_CI = 1.0e19;
    shield.Nc_OI = 1.0e19;
  }
  const double dt = is_metal ? 1.0e3 : 1.0e7;

  load_test_state(model, pooled, 0);
  const arche::ChemFullRates polluted =
      arche::model_step(model, pooled, dt, params, shield);
  if (polluted.solver_failed)
    throw std::runtime_error(
        std::string("pollution step failed: failure_reason=") +
        std::to_string(static_cast<int>(polluted.status.reason)) +
        " last_failure=" +
        std::to_string(static_cast<int>(polluted.status.last_failure)) +
        " completed_time=" + std::to_string(polluted.status.completed_time) +
        " attempted=" + std::to_string(polluted.status.attempted_substeps));
  const VisibleState before_reset = snapshot(model, pooled);
  arche::model_cell_reset(pooled);
  if (!same_visible(model, pooled, before_reset))
    throw std::runtime_error("cell reset modified visible state");

  load_test_state(model, pooled, 1);
  load_test_state(model, fresh, 1);
  const arche::ChemFullRates pooled_rates =
      arche::model_step(model, pooled, dt, params, shield);
  const arche::ChemFullRates fresh_rates =
      arche::model_step(model, fresh, dt, params, shield);
  if (!same_rates(pooled_rates, fresh_rates) ||
      !same_visible(model, pooled, snapshot(model, fresh)))
    throw std::runtime_error("reset pooled cell does not bit-match fresh cell");
}

// A charged input is neutralised once before the first internal step and reported;
// one that cannot be neutralised within the projection's shift limit is rejected.
void verify_input_neutrality(const arche::ModelRuntime& model,
                             arche::ModelCell& cell) {
  const bool is_metal = std::string(arche::model_name(model)).find("2021") !=
                        std::string::npos;
  arche::ChemParams params{};
  params.T_rad = 2.725;
  params.T_gr_K = 500.0;
  params.Z_metal = is_metal ? 1.0e-3 : 0.0;
  arche::ChemShielding shield{};
  shield.zeta = 1.0e-17;
  const int ie = species_index(model, "e");
  const int ihp = species_index(model, "H+");

  // Net charge 1e-6 per H: 5e-3 of the charge carried, inside the shift limit.
  load_test_state(model, cell, 0);
  arche::model_cell_y(cell)[ie] -= 1.0e-6;
  const arche::ChemFullRates r =
      arche::model_step(model, cell, 1.0e3, params, shield);
  if (r.solver_failed || !r.status.input_neutralized ||
      !(r.status.input_charge_imbalance > 1.0e-3))
    throw std::runtime_error("charged input was not neutralised and advanced");
  int counted = 0;
  for (int n : r.status.rejections_by_reason) counted += n;
  if (counted != r.status.rejected_substeps ||
      r.status.last_failure_run != 0)
    throw std::runtime_error("rejection counts disagree with rejected_substeps");

  // No electrons at all: the ions would have to move by ~100 % of themselves.
  load_test_state(model, cell, 0);
  arche::model_cell_y(cell)[ie] = 0.0;
  const double y_hp = arche::model_cell_y(cell)[ihp];
  bool rejected = false;
  try {
    arche::model_step(model, cell, 1.0e3, params, shield);
  } catch (const std::invalid_argument&) {
    rejected = true;
  }
  if (!rejected || arche::model_cell_y(cell)[ihp] != y_hp)
    throw std::runtime_error("strongly charged input was not rejected unchanged");
}

// A stiff start: a dense primordial cell above the Saha threshold, with the network
// solve forced by cosmic rays, whose first acceptable internal step (~1e-11 s) lies far
// below the interval's resolution 8 eps dt.  The error control must be allowed to reach
// it: the call advances the whole interval.
void verify_stiff_start(const arche::ModelRuntime& model,
                        arche::ModelCell& cell) {
  if (std::string(arche::model_name(model)).find("2021") != std::string::npos)
    return;
  const char* names[] = {"H",   "H2", "e",  "H+", "H2+", "H3+", "H-", "He",
                         "He+", "D",  "HD", "D+", "Li",  "LiH", "Li+"};
  const double y[] = {
      0.32488763502963885,    0.33754733711991691,    4.6433620226236472e-10,
      2.858179919950257e-15,  4.1744493213032291e-18, 2.425985961346226e-15,
      1.0548984307763762e-14, 0.083299999999999999,   1.0556256878212566e-37,
      8.1092693034072837e-06, 1.7690730506277138e-05, 7.0352733170383544e-20,
      6.5866938479061454e-13, 3.4706458793333803e-16, 4.6434146283598916e-10};
  arche::model_cell_reset(cell);
  double* yc = arche::model_cell_y(cell);
  for (int i = 0; i < arche::model_n_species(model); ++i) yc[i] = 0.0;
  for (int i = 0; i < 15; ++i) set_species(model, cell, names[i], y[i]);
  arche::model_cell_nH(cell) = 1.0e19;
  arche::model_cell_T_K(cell) = 4000.0;
  arche::model_cell_mu(cell) = arche::model_mu_from_y(cell);
  arche::model_cell_gamma(cell) = 5.0 / 3.0;
  arche::ChemParams params{};
  params.T_rad = 2.725;
  params.T_gr_K = 2.725;
  params.saha_nonthermal_tol = 0.0;
  arche::ChemShielding shield{};
  shield.zeta = 1.0e-15;
  const double dt = 1.0e6;
  const arche::ChemFullRates r =
      arche::model_step(model, cell, dt, params, shield);
  if (r.solver_failed || r.status.completed_time != dt)
    throw std::runtime_error("stiff start did not advance the interval");
}

void verify_registry_api(const std::string& prim_table,
                         const std::string& metal_table) {
  for (int i = 0; i < arche::model_count(); ++i) {
    const char* name = arche::model_registry_name(i);
    const bool is_metal = std::string(name).find("2021") != std::string::npos;
    arche::ModelRuntimePtr model =
        arche::model_create_owned(name, is_metal ? metal_table : prim_table);
    arche::ModelCellPtr pooled = arche::model_cell_create_owned(*model);
    arche::ModelCellPtr fresh = arche::model_cell_create_owned(*model);
    const ThermoResult thermo = verify_thermo(*model, *pooled);
    verify_reset(*model, *pooled, *fresh);
    verify_input_neutrality(*model, *fresh);
    verify_stiff_start(*model, *fresh);
    std::printf(
        "[registry] %-22s reset=fresh  thermo_max_rel=%.3e "
        "(composition=%d, T=%.6g K)\n",
        name, thermo.max_relative_error, thermo.max_variant, thermo.max_T_K);
  }
}

}  // namespace

int main(int argc, char** argv) {
  const std::string prim_table =
      (argc > 1) ? argv[1] : std::string(PRIM_CHEM_TABLE);
  const std::string metal_table =
      (argc > 2) ? argv[2] : std::string(METAL_CHEM_TABLE);

  try {
    // ── Primordial: load table, build a cell, advance one step ──────────────
    arche::PrimTablePtr ptbl = arche::load_prim_table_owned(prim_table);
    arche::PrimCellPtr pcell = arche::prim_cell_create_owned();

    arche::ChemStateZM& ps = arche::prim_cell_state(*pcell);
    ps.nH = 1.0e4;
    ps.T_K = 200.0;
    ps.mu = 1.22;
    ps.gamma = 5.0 / 3.0;
    ps.y[zm::H] = 1.0 - 1.0e-4;
    ps.y[zm::e] = 1.0e-4;
    ps.y[zm::Hp] = 1.0e-4;
    ps.y[zm::He] = arche::abundance_ref::yHe;

    arche::ChemParams pp{};
    pp.T_rad = 2.725;
    arche::ChemShielding psh{};
    psh.zeta = 1.0e-17;

    const arche::ChemFullRates pr =
        arche::chem_full_step_prim(*pcell, 1.0e8, pp, psh, *ptbl);
    std::printf("[prim ] L_net=%.6e  Gam_CR=%.6e  solver_failed=%d\n",
                pr.Lambda_net, pr.Gamma_CR, static_cast<int>(pr.solver_failed));
    if (pr.solver_failed) throw std::runtime_error("prim step failed");

    // ── Metal+grain: load table, build a cell, advance one step ─────────────
    arche::MetalTablePtr mtbl = arche::load_metal_table_owned(metal_table);
    arche::MetalCellPtr mcell = arche::metal_cell_create_owned();

    arche::ChemStateMG& ms = arche::metal_cell_state(*mcell);
    ms.nH = 1.0e8;
    ms.T_K = 500.0;
    ms.mu = 1.27;
    ms.gamma = 5.0 / 3.0;
    ms.y[mg::H] = 1.0 - 1.0e-6;
    ms.y[mg::e] = 1.0e-6;
    ms.y[mg::Hp] = 1.0e-6;
    ms.y[mg::He] = arche::abundance_ref::yHe;

    arche::ChemParams mp{};
    mp.T_rad = 2.725;
    mp.T_gr_K = 500.0;
    mp.Z_metal = 1.0e-3;
    arche::ChemShielding msh{};
    msh.zeta = 1.0e-17;

    const arche::ChemFullRates mr =
        arche::chem_full_step_metal(*mcell, 1.0e3, mp, msh, *mtbl);
    std::printf(
        "[metal] L_net=%.6e  Gam_CR=%.6e  T_gr=%.3f  solver_failed=%d\n",
        mr.Lambda_net, mr.Gamma_CR, mr.T_gr_K,
        static_cast<int>(mr.solver_failed));
    if (mr.solver_failed) throw std::runtime_error("metal step failed");

    // ── Metal minimal: compact 44-species network through its own facade ────
    // The compact species-index enum is internal; the core species H/e-/H+/He
    // share the full network's local indices (0/2/3/7), so the public mg::
    // constants address them in either layout.
    arche::MetalMinimalTablePtr mmtbl =
        arche::load_metal_minimal_table_owned(metal_table);
    arche::MetalMinimalCellPtr mmcell =
        arche::metal_minimal_cell_create_owned();
    arche::ChemStateMetalMinimal& mms =
        arche::metal_minimal_cell_state(*mmcell);
    mms.nH = 1.0e8;
    mms.T_K = 500.0;
    mms.mu = 1.27;
    mms.gamma = 5.0 / 3.0;
    mms.y[mg::H] = 1.0 - 1.0e-6;
    mms.y[mg::e] = 1.0e-6;
    mms.y[mg::Hp] = 1.0e-6;
    mms.y[mg::He] = arche::abundance_ref::yHe;

    arche::ChemParams mmp{};
    mmp.T_rad = 2.725;
    mmp.T_gr_K = 500.0;
    mmp.Z_metal = 1.0e-3;
    arche::ChemShielding mmsh{};
    mmsh.zeta = 1.0e-17;

    const arche::ChemFullRates mmr =
        arche::chem_full_step_metal_minimal(*mmcell, 1.0e3, mmp, mmsh, *mmtbl);
    std::printf(
        "[metal-min] L_net=%.6e  Gam_CR=%.6e  T_gr=%.3f  solver_failed=%d\n",
        mmr.Lambda_net, mmr.Gamma_CR, mmr.T_gr_K,
        static_cast<int>(mmr.solver_failed));
    if (mmr.solver_failed) throw std::runtime_error("metal minimal step failed");

    // ── Runtime model dispatch: pick each model at runtime, one path ────────
    // Re-run the same prim and metal steps through the unified Model/Cell/Table
    // API; the dispatched rates must be bit-identical to the per-model call.
    using arche::Model;
    {
      arche::TablePtr t = arche::load_table_owned(Model::Prim, prim_table);
      arche::CellPtr c = arche::cell_create_owned(Model::Prim);
      double* y = arche::cell_y(*c);
      for (int i = 0; i < arche::cell_n_sp(*c); ++i) y[i] = 0.0;
      y[zm::H] = 1.0 - 1.0e-4;
      y[zm::e] = 1.0e-4;
      y[zm::Hp] = 1.0e-4;
      y[zm::He] = arche::abundance_ref::yHe;
      arche::cell_nH(*c) = 1.0e4;
      arche::cell_T_K(*c) = 200.0;
      arche::cell_mu(*c) = 1.22;
      arche::cell_gamma(*c) = 5.0 / 3.0;
      arche::ChemFullRates dr = arche::chem_full_step(*c, 1.0e8, pp, psh, *t);
      const bool same = same_rates(dr, pr);
      std::printf("[disp prim ] L_net=%.6e  matches per-model call: %s\n",
                  dr.Lambda_net, same ? "yes" : "NO");
      if (!same)
        throw std::runtime_error("dispatched prim step differs from per-model call");
    }
    {
      arche::TablePtr t = arche::load_table_owned(Model::Metal, metal_table);
      arche::CellPtr c = arche::cell_create_owned(Model::Metal);
      double* y = arche::cell_y(*c);
      for (int i = 0; i < arche::cell_n_sp(*c); ++i) y[i] = 0.0;
      y[mg::H] = 1.0 - 1.0e-6;
      y[mg::e] = 1.0e-6;
      y[mg::Hp] = 1.0e-6;
      y[mg::He] = arche::abundance_ref::yHe;
      arche::cell_nH(*c) = 1.0e8;
      arche::cell_T_K(*c) = 500.0;
      arche::cell_mu(*c) = 1.27;
      arche::cell_gamma(*c) = 5.0 / 3.0;
      arche::ChemFullRates dr = arche::chem_full_step(*c, 1.0e3, mp, msh, *t);
      const bool same = same_rates(dr, mr);
      std::printf("[disp metal] L_net=%.6e  matches per-model call: %s\n",
                  dr.Lambda_net, same ? "yes" : "NO");
      if (!same)
        throw std::runtime_error("dispatched metal step differs from per-model call");
    }

    verify_registry_api(prim_table, metal_table);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "api_facade: FAIL: %s\n", e.what());
    return 1;
  }

  std::printf(
      "api_facade: OK\n");
  return 0;
}
