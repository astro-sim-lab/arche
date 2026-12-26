// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// api_float_io.cc — test of the single-precision abundance I/O of the registry
// cells (api/arche_api.h: model_cell_element_totals, model_cell_set_y_float,
// model_cell_get_y_float, and the same calls of the C ABI, api/arche_capi.h).
//
// Includes only the two public headers and links only arche::arche.  For every
// registered model, on the state after one double step:
//   - the element totals of a written-out state (H = 1, He, C, O, grains);
//   - get_y_float returns the cell's y rounded to float, the grain species
//     scaled by float(Gr_v) / Gr_v first, and in float the element totals of
//     its double y and the number of grains of the scaled y; set_y_float of the
//     rounded state puts the cell on those totals (1e-14 relative) and on zero
//     net charge (1e-15 of the charge carried), moving no species by more than
//     1e-6 of itself;
//   - totals that do not describe the gas (H total 5 % off), a positive total of
//     which y holds none, a negative y, a NaN total and null pointers are
//     rejected and leave the cell unchanged;
//   - the C ABI returns the same totals and y, ARCHE_OK, ARCHE_ERR_NULL and
//     ARCHE_ERR_INVALID_ARGUMENT for the same cases.
// Then, with y stored in float between the steps of a cell (set_y_float /
// get_y_float; the drift of a plain cast is printed):
//   - Nakauchi2019_Minimal, 4000 steps: the H total stays within 1e-7 of 1;
//   - Nakauchi2021 at a constant grain volume below 1 (T_rad = 300 K), 300
//     steps: Gr_v constant from the second step on and the number of grains
//     within 2^-23 of the start;
//   - Nakauchi2021 while the ice evaporates (T_rad 100 -> 250 K, 500 steps):
//     the number of grains ends within 1e-8 per step of that of the double
//     cell, at least 10 % below the start;
//   - the element totals get_y_float returns stay the floats of the first ones,
//     bit for bit, over the 4000 primordial and the 300 + 500 metal steps;
//   - Nakauchi2019 at n_H = 1e2 cm^-3, T = 1000 K, 1000 steps of dt = 1e5, 1e6,
//     1e7, 1e9 s: the change of y(e) and y(H2) kept by HostCell<float> against
//     HostCell<double> is printed (within 1 % at 1e9 s);
//   - two threads, each with its own cell of one runtime, give equal results.
// And the host cells (HostCell<Real>, model_step of a host cell), for every
// registered model over 20 steps:
//   - HostCell<double> gives the y, mu, gamma and rates of the registry calls
//     bit for bit, with one registry cell kept per fluid cell and with one cell
//     reset and reused by two fluid cells;
//   - HostCell<float> gives the y and totals of model_cell_set_y_float /
//     get_y_float called by hand, mu, gamma and the rates rounded from the
//     double ones, dt passed as a float;
//   - model_element_totals (float: the totals of y, rounded; double), the
//     rejections, and the C functions (_f, _d);
//   - a registry cell of another model: model_cell_matches is false, and every
//     call that reads or writes the cell's y rejects it before it touches the
//     cell or the host's values.
//
// Usage:  api_float_io [primordial.h5] [metal_grain.h5]
//   (defaults to the tables of the source tree, PRIM_CHEM_TABLE / METAL_CHEM_TABLE)
// Exit status 0 on success, 1 on a failure.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "api/arche_api.h"
#include "api/arche_capi.h"

namespace {

// Order of the totals (api/arche_api.h, kNumElementTotals).
enum Total { kH = 0, kHe = 1, kD = 2, kLi = 3, kC = 4, kO = 5, kGrains = 9 };

int species_index(const arche::ModelRuntime& model, const char* name) {
  const char* const* names = arche::model_species(model);
  for (int i = 0; i < arche::model_n_species(model); ++i)
    if (std::strcmp(names[i], name) == 0) return i;
  return -1;
}

void set_species(const arche::ModelRuntime& model, arche::ModelCell& cell,
                 const char* name, double value) {
  const int i = species_index(model, name);
  if (i >= 0) arche::model_cell_y(cell)[i] = value;
}

// Charge of a catalog species from its name: "e" is -1; a trailing run of '+' or
// '-' counts one each, or the digit before a single sign of a grain ("Gr2-").
int charge_of(const char* name) {
  if (std::strcmp(name, "e") == 0) return -1;
  const int len = static_cast<int>(std::strlen(name));
  int k = len;
  while (k > 0 && (name[k - 1] == '+' || name[k - 1] == '-')) --k;
  const int run = len - k;
  if (run == 0) return 0;
  const int sign = name[len - 1] == '+' ? 1 : -1;
  if (run == 1 && k > 0 && name[k - 1] >= '2' && name[k - 1] <= '9' &&
      std::strncmp(name, "Gr", 2) == 0)
    return sign * (name[k - 1] - '0');
  return sign * run;
}

// |sum q_i y_i| / sum |q_i| y_i of the cell.
double charge_imbalance(const arche::ModelRuntime& model,
                        const arche::ModelCell& cell) {
  const char* const* names = arche::model_species(model);
  const double* y = arche::model_cell_y(cell);
  long double net = 0.0L, carried = 0.0L;
  for (int i = 0; i < arche::model_n_species(model); ++i) {
    const int q = charge_of(names[i]);
    net += static_cast<long double>(q) * y[i];
    carried += static_cast<long double>(std::abs(q)) * y[i];
  }
  return carried > 0.0L ? static_cast<double>(std::fabs(net) / carried) : 0.0;
}

void require(bool ok, const std::string& what) {
  if (!ok) throw std::runtime_error(what);
}

void load_state(const arche::ModelRuntime& model, arche::ModelCell& cell) {
  double* y = arche::model_cell_y(cell);
  for (int i = 0; i < arche::model_n_species(model); ++i) y[i] = 0.0;
  const double y_h2 = 0.12, y_hp = 2.0e-4;
  const bool metal = species_index(model, "C+") >= 0;
  const double y_cp = metal ? 1.0e-6 : 0.0;
  set_species(model, cell, "H", 1.0 - 2.0 * y_h2 - y_hp);
  set_species(model, cell, "H2", y_h2);
  set_species(model, cell, "e", y_hp + y_cp);
  set_species(model, cell, "H+", y_hp);
  set_species(model, cell, "He", arche::abundance_ref::yHe);
  set_species(model, cell, "C+", y_cp);
  set_species(model, cell, "O", 2.0e-6);
  set_species(model, cell, "CO", 5.0e-7);
  set_species(model, cell, "Gr", 1.0e-12);
  arche::model_cell_nH(cell) = 1.0e10;
  arche::model_cell_T_K(cell) = 750.0;
  arche::model_cell_mu(cell) = 9.25;
  arche::model_cell_gamma(cell) = 1.125;
}

double rel(double a, double b) {
  return b != 0.0 ? std::fabs(a / b - 1.0) : std::fabs(a);
}

// Whether species i of the model is a grain charge state.
bool is_grain(const arche::ModelRuntime& model, int i) {
  const char* s = arche::model_species(model)[i];
  for (const char* g : {"Gr", "Gr+", "Gr2+", "Gr-", "Gr2-"})
    if (std::strcmp(s, g) == 0) return true;
  return false;
}

// The number of grains per H nucleus of y.
template <class Real>
double grains_of(const arche::ModelRuntime& model, const Real* y) {
  double g = 0.0;
  for (int i = 0; i < arche::model_n_species(model); ++i)
    if (is_grain(model, i)) g += static_cast<double>(y[i]);
  return g;
}

// The factor float(Gr_v) / Gr_v of y (1 without a positive Gr_v).
double grain_scale(const arche::ModelRuntime& model, const double* y) {
  const int i = species_index(model, "Gr_v");
  return i >= 0 && y[i] > 0.0
             ? static_cast<double>(static_cast<float>(y[i])) / y[i]
             : 1.0;
}

void verify_model(const arche::ModelRuntime& model) {
  const char* name = arche::model_name(model);
  const int n = arche::model_n_species(model);
  const bool metal = species_index(model, "C+") >= 0;
  arche::ModelCellPtr cell = arche::model_cell_create_owned(model);
  load_state(model, *cell);

  // Totals of the written-out state.
  double t0[arche::kNumElementTotals];
  arche::model_cell_element_totals(model, *cell, t0);
  require(rel(t0[kH], 1.0) <= 1.0e-15, "H total of the written-out state");
  require(t0[kHe] == arche::abundance_ref::yHe, "He total");
  require(metal ? rel(t0[kC], 1.5e-6) <= 1.0e-15 : t0[kC] == 0.0, "C total");
  require(metal ? rel(t0[kO], 2.5e-6) <= 1.0e-15 : t0[kO] == 0.0, "O total");
  require(metal ? t0[kGrains] == 1.0e-12 : t0[kGrains] == 0.0, "grain total");

  // One double step, for a state with every species of the model populated.
  arche::ChemParams params{};
  params.T_rad = 2.725;
  if (metal) {
    params.T_gr_K = 750.0;
    params.Z_metal = 1.0e-2;
  }
  arche::ChemShielding shield{};
  shield.zeta = 1.0e-17;
  const arche::ChemFullRates r =
      arche::model_step(model, *cell, 1.0e8, params, shield);
  require(!r.solver_failed, "double step");
  double t[arche::kNumElementTotals];
  arche::model_cell_element_totals(model, *cell, t);

  // Round to float, the grains scaled by float(Gr_v) / Gr_v, and set it back
  // with the totals get_y_float returns.
  std::vector<float> yf(static_cast<std::size_t>(n));
  float tg[arche::kNumElementTotals];
  arche::model_cell_get_y_float(model, *cell, yf.data(), tg);
  const double* yc = arche::model_cell_y(*cell);
  const double scale = grain_scale(model, yc);
  require(!metal || scale != 1.0, "a grain volume that rounding changes");
  for (int i = 0; i < n; ++i)
    require(yf[i] == static_cast<float>(is_grain(model, i) ? yc[i] * scale
                                                          : yc[i]),
            "get_y_float rounds to nearest, the grains scaled");
  for (int k = 0; k < kGrains; ++k)
    require(tg[k] == static_cast<float>(t[k]),
            "get_y_float returns the element totals of the double y, rounded");
  require(
      rel(tg[kGrains], t[kGrains] * scale) <= std::ldexp(1.0, -24) + 1.0e-15,
      "get_y_float returns the number of grains of the scaled y, rounded");
  arche::model_cell_set_y_float(model, *cell, yf.data(), tg);
  double ts[arche::kNumElementTotals];
  arche::model_cell_element_totals(model, *cell, ts);
  double max_total = 0.0, max_move = 0.0;
  for (int k = 0; k < arche::kNumElementTotals; ++k)
    if (tg[k] > 0.0f)
      max_total = std::max(max_total, rel(ts[k], static_cast<double>(tg[k])));
  for (int i = 0; i < n; ++i)
    if (yf[i] > 0.0f)
      max_move = std::max(max_move, rel(yc[i], static_cast<double>(yf[i])));
  const double imbalance = charge_imbalance(model, *cell);
  require(max_total <= 1.0e-14, "totals after set_y_float");
  require(imbalance <= 1.0e-15, "net charge after set_y_float");
  require(max_move <= 1.0e-6, "species moved by set_y_float");

  // Rejections leave the cell unchanged.
  const std::vector<double> before(yc, yc + n);
  const auto unchanged = [&] {
    return std::equal(before.begin(), before.end(), arche::model_cell_y(*cell));
  };
  const auto rejects = [&](const float* y, const float* tot) {
    try {
      arche::model_cell_set_y_float(model, *cell, y, tot);
    } catch (const std::invalid_argument&) {
      return unchanged();
    }
    return false;
  };
  float t_bad[arche::kNumElementTotals];
  std::copy(tg, tg + arche::kNumElementTotals, t_bad);
  t_bad[kH] *= 1.05f;
  require(rejects(yf.data(), t_bad), "totals 5 % off are rejected");
  std::copy(tg, tg + arche::kNumElementTotals, t_bad);
  t_bad[kHe] = std::nanf("");
  require(rejects(yf.data(), t_bad), "a NaN total is rejected");
  // A positive total of an element y holds none of (D in the written-out state,
  // or an element the model does not carry).
  int absent = -1;
  for (int k = 0; k < kGrains && absent < 0; ++k)
    if (tg[k] == 0.0f) absent = k;
  require(absent >= 0, "an element y holds none of");
  std::copy(tg, tg + arche::kNumElementTotals, t_bad);
  t_bad[absent] = 1.0e-6f;
  require(rejects(yf.data(), t_bad),
          "a positive total of which y holds none is rejected");
  std::vector<float> y_neg(yf);
  y_neg[static_cast<std::size_t>(species_index(model, "H2"))] = -1.0e-3f;
  require(rejects(y_neg.data(), tg), "a negative y is rejected");
  require(rejects(nullptr, tg) && rejects(yf.data(), nullptr),
          "null pointers are rejected");

  // The C ABI: the same totals, y and codes as the C++ calls.
  const auto* cm = reinterpret_cast<const ArcheModelRuntime*>(&model);
  auto* cc = reinterpret_cast<ArcheModelCell*>(cell.get());
  double tc[ARCHE_N_ELEMENT_TOTALS];
  require(arche_model_cell_element_totals(cm, cc, tc) == ARCHE_OK &&
              std::equal(tc, tc + ARCHE_N_ELEMENT_TOTALS, ts),
          "C ABI totals");
  require(arche_model_cell_set_y_float(cm, cc, yf.data(), tg) == ARCHE_OK,
          "C ABI set_y_float");
  std::vector<float> yf2(static_cast<std::size_t>(n)),
      yf3(static_cast<std::size_t>(n));
  float tc2[ARCHE_N_ELEMENT_TOTALS], t3[arche::kNumElementTotals];
  arche::model_cell_get_y_float(model, *cell, yf3.data(), t3);
  require(arche_model_cell_get_y_float(cm, cc, yf2.data(), tc2) == ARCHE_OK &&
              yf2 == yf3 &&
              std::equal(tc2, tc2 + ARCHE_N_ELEMENT_TOTALS, t3),
          "C ABI get_y_float");
  require(arche_model_cell_set_y_float(cm, cc, nullptr, tg) == ARCHE_ERR_NULL &&
              arche_model_cell_element_totals(cm, cc, nullptr) ==
                  ARCHE_ERR_NULL &&
              arche_model_cell_get_y_float(nullptr, cc, yf2.data(), tc2) ==
                  ARCHE_ERR_NULL &&
              arche_model_cell_get_y_float(cm, cc, yf2.data(), nullptr) ==
                  ARCHE_ERR_NULL,
          "C ABI null pointers");
  std::copy(tg, tg + arche::kNumElementTotals, t_bad);
  t_bad[kH] *= 1.05f;
  require(arche_model_cell_set_y_float(cm, cc, yf.data(), t_bad) ==
              ARCHE_ERR_INVALID_ARGUMENT,
          "C ABI inconsistent totals");
  std::copy(tg, tg + arche::kNumElementTotals, t_bad);
  t_bad[absent] = 1.0e-6f;
  require(arche_model_cell_set_y_float(cm, cc, yf.data(), t_bad) ==
              ARCHE_ERR_INVALID_ARGUMENT,
          "C ABI total of which y holds none");

  std::printf(
      "[float_io] %-22s totals %.1e  charge %.1e  max move %.1e (relative)  "
      "float(Gr_v)/Gr_v - 1 = %+.1e\n",
      name, max_total, imbalance, max_move, scale - 1.0);
}

// ── Host cells (HostCell<Real>, model_step of a host cell) ──

// The rates of ChemFullRates / ChemFullRatesF.
// clang-format off
#define ARCHE_RATES(X)                                                    \
  X(Lambda_net) X(Lambda_line) X(Lambda_cnt) X(Lambda_chem) X(Gamma_CR)   \
  X(Gamma_X) X(Lambda_H2) X(Lambda_HD) X(Lambda_Lya) X(Lambda_CO)         \
  X(Lambda_OH) X(Lambda_H2O) X(Lambda_CII) X(Lambda_CI) X(Lambda_OI)      \
  X(Lambda_gr) X(Lambda_gas) X(k_gas) X(k_gr) X(tau_cnt) X(esc_cnt)       \
  X(T_gr_K)
// clang-format on

template <class T>
bool same_bits(const T& a, const T& b) {
  return std::memcmp(&a, &b, sizeof(T)) == 0;
}

// Whether two rates of a step are equal bit for bit (the rates, the flags and
// the counts of the solver).
template <class R>
bool same_rates(const R& a, const R& b) {
#define ARCHE_SAME(f) \
  if (!same_bits(a.f, b.f)) return false;
  ARCHE_RATES(ARCHE_SAME)
#undef ARCHE_SAME
  return a.solver_failed == b.solver_failed &&
         a.conservation_projected == b.conservation_projected &&
         a.status.attempted_substeps == b.status.attempted_substeps &&
         a.status.accepted_substeps == b.status.accepted_substeps &&
         a.status.newton_total == b.status.newton_total &&
         same_bits(a.status.completed_time, b.status.completed_time);
}

// Whether the float rates f are the double rates d rounded to nearest, the
// flags and counts equal.
bool rounded_rates(const arche::ChemFullRatesF& f,
                   const arche::ChemFullRates& d) {
#define ARCHE_ROUNDED(x) \
  if (!same_bits(f.x, static_cast<float>(d.x))) return false;
  ARCHE_RATES(ARCHE_ROUNDED)
#undef ARCHE_ROUNDED
  return f.solver_failed == d.solver_failed &&
         f.conservation_projected == d.conservation_projected &&
         f.status.attempted_substeps == d.status.attempted_substeps &&
         f.status.newton_total == d.status.newton_total;
}

// Whether a C rates struct holds the C++ rates.
template <class CRates, class Rates>
bool c_rates(const CRates& c, const Rates& r) {
#define ARCHE_C(x) \
  if (!same_bits(c.x, r.x)) return false;
  ARCHE_RATES(ARCHE_C)
#undef ARCHE_C
  return c.solver_failed == (r.solver_failed ? 1 : 0) &&
         c.newton_total == r.status.newton_total;
}

// The parameters of the host-cell steps of the model.
arche::ChemParams host_params(const arche::ModelRuntime& model) {
  arche::ChemParams p{};
  p.T_rad = 2.725;
  if (species_index(model, "C+") >= 0) {
    p.T_gr_K = 750.0;
    p.Z_metal = 1.0e-2;
  }
  return p;
}

// One fluid cell of the host in double: y, nH, T_K, mu, gamma.
struct Fluid {
  std::vector<double> y;
  double nH = 0.0, T_K = 0.0, mu = 0.0, gamma = 0.0;
};

// The written-out state as a fluid cell, T_K scaled by f (two fluid cells that
// differ).
Fluid fluid_of(const arche::ModelRuntime& model, double f) {
  arche::ModelCellPtr c = arche::model_cell_create_owned(model);
  load_state(model, *c);
  const double* y = arche::model_cell_y(*c);
  Fluid g;
  g.y.assign(y, y + arche::model_n_species(model));
  g.nH = arche::model_cell_nH(*c);
  g.T_K = arche::model_cell_T_K(*c) * f;
  g.mu = arche::model_cell_mu(*c);
  g.gamma = arche::model_cell_gamma(*c);
  return g;
}

constexpr int kHostSteps = 20;

// HostCell<double> against the registry calls used as before, for one model:
//   persistent: one registry cell per fluid cell, never reset (nH and T_K set
//     every step, y kept in the cell);
//   pooled: two fluid cells stepped in turn with one registry cell, reset
//     before each, y copied in and out.
// The host cells use the registry cell the same way.  Every step must give the
// same y, mu, gamma and rates bit for bit.
void verify_host_double(const arche::ModelRuntime& model) {
  const int n = arche::model_n_species(model);
  const arche::ChemParams p = host_params(model);
  arche::ChemShielding sh{};
  sh.zeta = 1.0e-17;
  // Persistent.
  {
    Fluid g = fluid_of(model, 1.0);
    arche::ModelCellPtr a = arche::model_cell_create_owned(model);
    arche::ModelCellPtr b = arche::model_cell_create_owned(model);
    std::copy(g.y.begin(), g.y.end(), arche::model_cell_y(*a));
    arche::model_cell_mu(*a) = g.mu;
    arche::model_cell_gamma(*a) = g.gamma;
    for (int k = 0; k < kHostSteps; ++k) {
      const double nH = g.nH * std::pow(1.02, k),
                   T = g.T_K * std::pow(1.002, k);
      arche::model_cell_nH(*a) = nH;
      arche::model_cell_T_K(*a) = T;
      const arche::ChemFullRates ra =
          arche::model_step(model, *a, 1.0e8, p, sh);
      arche::HostCell<double> hc{g.y.data(), nullptr, nH, T, g.mu, g.gamma};
      const arche::ChemFullRates rb =
          arche::model_step(model, *b, hc, 1.0e8, p, sh);
      require(!ra.solver_failed, "persistent registry step");
      g.mu = hc.mu;
      g.gamma = hc.gamma;
      require(same_rates(ra, rb),
              "HostCell<double>, persistent: rates bit for bit");
      require(std::memcmp(arche::model_cell_y(*a), g.y.data(),
                          sizeof(double) * static_cast<std::size_t>(n)) == 0 &&
                  same_bits(arche::model_cell_mu(*a), g.mu) &&
                  same_bits(arche::model_cell_gamma(*a), g.gamma),
              "HostCell<double>, persistent: y, mu, gamma bit for bit");
    }
  }
  // Pooled: two fluid cells in turn on one registry cell.
  {
    Fluid ga[2] = {fluid_of(model, 1.0), fluid_of(model, 1.3)};
    Fluid gb[2] = {ga[0], ga[1]};
    arche::ModelCellPtr a = arche::model_cell_create_owned(model);
    arche::ModelCellPtr b = arche::model_cell_create_owned(model);
    for (int k = 0; k < 2 * kHostSteps; ++k) {
      Fluid& fa = ga[k % 2];
      Fluid& fb = gb[k % 2];
      const double nH = fa.nH * std::pow(1.02, k / 2);
      arche::model_cell_reset(*a);
      std::copy(fa.y.begin(), fa.y.end(), arche::model_cell_y(*a));
      arche::model_cell_nH(*a) = nH;
      arche::model_cell_T_K(*a) = fa.T_K;
      const arche::ChemFullRates ra =
          arche::model_step(model, *a, 1.0e8, p, sh);
      require(!ra.solver_failed, "pooled registry step");
      const double* ya = arche::model_cell_y(*a);
      fa.y.assign(ya, ya + n);
      arche::model_cell_reset(*b);
      arche::HostCell<double> hc{fb.y.data(), nullptr, nH,
                                 fb.T_K,      fb.mu,   fb.gamma};
      const arche::ChemFullRates rb =
          arche::model_step(model, *b, hc, 1.0e8, p, sh);
      require(same_rates(ra, rb),
              "HostCell<double>, pooled: rates bit for bit");
      require(fa.y == fb.y && same_bits(arche::model_cell_mu(*a), hc.mu) &&
                  same_bits(arche::model_cell_gamma(*a), hc.gamma),
              "HostCell<double>, pooled: y, mu, gamma bit for bit");
    }
  }
}

// A registry cell of the model `other` passed with `model`: model_cell_matches
// is false (true for a cell of `model`), and every call that reads or writes
// the cell's y with the species of `model` rejects it before it touches the
// cell or the host's values (C: the same codes).
void verify_wrong_cell(const arche::ModelRuntime& model,
                       const arche::ModelRuntime& other) {
  arche::ModelCellPtr own = arche::model_cell_create_owned(model);
  arche::ModelCellPtr wrong = arche::model_cell_create_owned(other);
  require(arche::model_cell_matches(model, *own) &&
              !arche::model_cell_matches(model, *wrong),
          "model_cell_matches");
  load_state(other, *wrong);
  const int no = arche::model_n_species(other);
  const std::vector<double> cell_before(arche::model_cell_y(*wrong),
                                        arche::model_cell_y(*wrong) + no);
  const Fluid g = fluid_of(model, 1.0);
  std::vector<double> yd = g.y;
  std::vector<float> yf(g.y.begin(), g.y.end());
  float tf[arche::kNumElementTotals];
  arche::model_element_totals(model, yf.data(), tf);
  double td[arche::kNumElementTotals];
  const std::vector<float> yf_before = yf;
  const arche::ChemParams p = host_params(model);
  arche::ChemShielding sh{};
  const auto rejects = [&](auto&& call) {
    try {
      call();
    } catch (const std::invalid_argument&) {
      return std::equal(cell_before.begin(), cell_before.end(),
                        arche::model_cell_y(*wrong)) &&
             yd == g.y && yf == yf_before;
    }
    return false;
  };
  require(rejects([&] { arche::model_cell_element_totals(model, *wrong, td); }),
          "model_cell_element_totals rejects a cell of another model");
  require(rejects([&] {
            arche::model_cell_set_y_float(model, *wrong, yf.data(), tf);
          }),
          "model_cell_set_y_float rejects a cell of another model");
  require(rejects([&] {
            arche::model_cell_get_y_float(model, *wrong, yf.data(), tf);
          }),
          "model_cell_get_y_float rejects a cell of another model");
  require(rejects([&] {
            arche::HostCell<double> h{yd.data(), nullptr, g.nH,
                                      g.T_K,     g.mu,    g.gamma};
            arche::model_step(model, *wrong, h, 1.0e8, p, sh);
          }),
          "HostCell<double> step rejects a cell of another model");
  require(rejects([&] {
            arche::HostCell<float> h{yf.data(),
                                     tf,
                                     static_cast<float>(g.nH),
                                     static_cast<float>(g.T_K),
                                     static_cast<float>(g.mu),
                                     static_cast<float>(g.gamma)};
            arche::model_step(model, *wrong, h, 1.0e8, p, sh);
          }),
          "HostCell<float> step rejects a cell of another model");
  const auto* cm = reinterpret_cast<const ArcheModelRuntime*>(&model);
  auto* cw = reinterpret_cast<ArcheModelCell*>(wrong.get());
  auto* co = reinterpret_cast<ArcheModelCell*>(own.get());
  ArcheChemParams cp;
  arche_chem_params_init(&cp);
  ArcheChemShielding cs;
  arche_chem_shielding_init(&cs);
  ArcheHostCellD hd{yd.data(), nullptr, g.nH, g.T_K, g.mu, g.gamma};
  require(arche_model_cell_matches(cm, co) == 1 &&
              arche_model_cell_matches(cm, cw) == 0 &&
              arche_model_cell_matches(cm, nullptr) == 0 &&
              arche_model_cell_set_y_float(cm, cw, yf.data(), tf) ==
                  ARCHE_ERR_INVALID_ARGUMENT &&
              arche_model_step_host_d(cm, cw, &hd, 1.0e8, &cp, &cs, nullptr) ==
                  ARCHE_ERR_INVALID_ARGUMENT &&
              std::equal(cell_before.begin(), cell_before.end(),
                         arche::model_cell_y(*wrong)),
          "C ABI: a cell of another model");
}

// HostCell<float> against model_cell_set_y_float / model_cell_get_y_float
// called by hand, for one model; model_element_totals; a float dt; rejections;
// the C ABI.
void verify_host_float(const arche::ModelRuntime& model) {
  const arche::ChemParams p = host_params(model);
  arche::ChemShielding sh{};
  sh.zeta = 1.0e-17;
  const Fluid g = fluid_of(model, 1.0);
  const std::vector<float> yf0(g.y.begin(), g.y.end());

  // model_element_totals: in float the totals of the float y, rounded; in
  // double those of the cell's y.
  float tf[arche::kNumElementTotals];
  double td[arche::kNumElementTotals], tc[arche::kNumElementTotals];
  arche::model_element_totals(model, yf0.data(), tf);
  {
    arche::ModelCellPtr c = arche::model_cell_create_owned(model);
    std::copy(yf0.begin(), yf0.end(), arche::model_cell_y(*c));
    arche::model_cell_element_totals(model, *c, tc);
  }
  for (int k = 0; k < arche::kNumElementTotals; ++k)
    require(tf[k] == static_cast<float>(tc[k]),
            "model_element_totals (float): the totals of y, rounded");
  arche::model_element_totals(model, g.y.data(), td);
  {
    arche::ModelCellPtr c = arche::model_cell_create_owned(model);
    std::copy(g.y.begin(), g.y.end(), arche::model_cell_y(*c));
    arche::model_cell_element_totals(model, *c, tc);
  }
  require(std::equal(td, td + arche::kNumElementTotals, tc),
          "model_element_totals (double)");

  // kHostSteps steps: the host cell and the calls by hand, each with its own
  // registry cell kept between steps.
  std::vector<float> ya = yf0, yb = yf0;
  float ta[arche::kNumElementTotals], tb[arche::kNumElementTotals];
  std::copy(tf, tf + arche::kNumElementTotals, ta);
  std::copy(tf, tf + arche::kNumElementTotals, tb);
  float mu = static_cast<float>(g.mu), gamma = static_cast<float>(g.gamma);
  arche::ModelCellPtr a = arche::model_cell_create_owned(model);
  arche::ModelCellPtr b = arche::model_cell_create_owned(model);
  for (int k = 0; k < kHostSteps; ++k) {
    const float nH = static_cast<float>(g.nH * std::pow(1.02, k));
    const float T = static_cast<float>(g.T_K);
    arche::model_cell_set_y_float(model, *a, ya.data(), ta);
    arche::model_cell_nH(*a) = nH;
    arche::model_cell_T_K(*a) = T;
    arche::model_cell_mu(*a) = mu;
    arche::model_cell_gamma(*a) = gamma;
    const arche::ChemFullRates ra = arche::model_step(model, *a, 1.0e8, p, sh);
    require(!ra.solver_failed, "float step by hand");
    arche::model_cell_get_y_float(model, *a, ya.data(), ta);
    // The time step as a float, the host's type in Athena++ single precision.
    const float dt = 1.0e8f;
    arche::HostCell<float> hc{yb.data(), tb, nH, T, mu, gamma};
    const arche::ChemFullRatesF rb =
        arche::model_step(model, *b, hc, dt, p, sh);
    require(rounded_rates(rb, ra),
            "HostCell<float>: the rates of the double step, rounded");
    require(ya == yb && std::equal(ta, ta + arche::kNumElementTotals, tb),
            "HostCell<float>: y and totals of model_cell_get_y_float");
    require(hc.mu == static_cast<float>(arche::model_cell_mu(*a)) &&
                hc.gamma == static_cast<float>(arche::model_cell_gamma(*a)),
            "HostCell<float>: mu and gamma rounded");
    mu = hc.mu;
    gamma = hc.gamma;
  }

  // Rejections leave the host values unchanged.
  {
    const std::vector<float> before = yb;
    const auto rejected = [&](arche::HostCell<float> hc) {
      try {
        arche::model_step(model, *b, hc, 1.0e8, p, sh);
      } catch (const std::invalid_argument&) {
        return yb == before;
      }
      return false;
    };
    require(rejected({yb.data(), nullptr, 1.0e10f, 750.0f, mu, gamma}),
            "HostCell<float> without totals is rejected");
    require(rejected({nullptr, tb, 1.0e10f, 750.0f, mu, gamma}),
            "HostCell<float> without y is rejected");
    float t_bad[arche::kNumElementTotals];
    std::copy(tb, tb + arche::kNumElementTotals, t_bad);
    t_bad[kH] *= 1.05f;
    require(rejected({yb.data(), t_bad, 1.0e10f, 750.0f, mu, gamma}),
            "HostCell<float> with totals 5 % off is rejected");
    arche::HostCell<double> hd{nullptr, nullptr, 1.0e10, 750.0, 1.0, 1.0};
    bool threw = false;
    try {
      arche::model_step(model, *b, hd, 1.0e8, p, sh);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    require(threw, "HostCell<double> without y is rejected");
    std::vector<float> y_neg = yf0;
    y_neg[static_cast<std::size_t>(species_index(model, "H2"))] = -1.0e-3f;
    threw = false;
    try {
      arche::model_element_totals(model, y_neg.data(), t_bad);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    require(threw, "model_element_totals rejects a negative y");
  }

  // The C ABI: the same results and codes.
  {
    const auto* cm = reinterpret_cast<const ArcheModelRuntime*>(&model);
    float tcf[ARCHE_N_ELEMENT_TOTALS];
    double tcd[ARCHE_N_ELEMENT_TOTALS];
    require(arche_model_element_totals_f(cm, yf0.data(), tcf) == ARCHE_OK &&
                std::equal(tcf, tcf + ARCHE_N_ELEMENT_TOTALS, tf) &&
                arche_model_element_totals_d(cm, g.y.data(), tcd) == ARCHE_OK &&
                std::equal(tcd, tcd + ARCHE_N_ELEMENT_TOTALS, td),
            "C ABI element totals");
    require(arche_model_element_totals_f(cm, nullptr, tcf) == ARCHE_ERR_NULL,
            "C ABI element totals: NULL");
    ArcheChemParams cp;
    arche_chem_params_init(&cp);
    cp.T_rad = p.T_rad;
    cp.T_gr_K = p.T_gr_K;
    cp.Z_metal = p.Z_metal;
    ArcheChemShielding cs;
    arche_chem_shielding_init(&cs);
    cs.zeta = sh.zeta;
    arche::ChemParams pc = p;
    {
      // The C defaults equal the C++ ones (api_capi); step both from them.
      arche::ModelCellPtr c1 = arche::model_cell_create_owned(model);
      arche::ModelCellPtr c2 = arche::model_cell_create_owned(model);
      std::vector<float> y1 = yf0, y2 = yf0;
      float t1[arche::kNumElementTotals], t2[ARCHE_N_ELEMENT_TOTALS];
      std::copy(tf, tf + arche::kNumElementTotals, t1);
      std::copy(tf, tf + arche::kNumElementTotals, t2);
      arche::HostCell<float> h1{y1.data(), t1, 1.0e10f, 750.0f, 2.3f, 1.4f};
      const arche::ChemFullRatesF r1 =
          arche::model_step(model, *c1, h1, 1.0e8, pc, sh);
      ArcheHostCellF h2{y2.data(), t2, 1.0e10f, 750.0f, 2.3f, 1.4f};
      ArcheChemFullRatesF r2;
      require(arche_model_step_host_f(
                  cm, reinterpret_cast<ArcheModelCell*>(c2.get()), &h2, 1.0e8,
                  &cp, &cs, &r2) == ARCHE_OK &&
                  c_rates(r2, r1) && y1 == y2 &&
                  std::equal(t1, t1 + arche::kNumElementTotals, t2) &&
                  h1.mu == h2.mu && h1.gamma == h2.gamma,
              "C ABI step_host_f");
      h2.totals = nullptr;
      require(arche_model_step_host_f(
                  cm, reinterpret_cast<ArcheModelCell*>(c2.get()), &h2, 1.0e8,
                  &cp, &cs, &r2) == ARCHE_ERR_NULL,
              "C ABI step_host_f: NULL totals");
    }
    {
      arche::ModelCellPtr c1 = arche::model_cell_create_owned(model);
      arche::ModelCellPtr c2 = arche::model_cell_create_owned(model);
      std::vector<double> y1 = g.y, y2 = g.y;
      arche::HostCell<double> h1{y1.data(), nullptr, g.nH,
                                 g.T_K,     g.mu,    g.gamma};
      const arche::ChemFullRates r1 =
          arche::model_step(model, *c1, h1, 1.0e8, pc, sh);
      ArcheHostCellD h2{y2.data(), nullptr, g.nH, g.T_K, g.mu, g.gamma};
      ArcheChemFullRates r2;
      require(arche_model_step_host_d(
                  cm, reinterpret_cast<ArcheModelCell*>(c2.get()), &h2, 1.0e8,
                  &cp, &cs, &r2) == ARCHE_OK &&
                  c_rates(r2, r1) && y1 == y2 && same_bits(h1.mu, h2.mu) &&
                  same_bits(h1.gamma, h2.gamma),
              "C ABI step_host_d");
      h2.y = nullptr;
      require(arche_model_step_host_d(
                  cm, reinterpret_cast<ArcheModelCell*>(c2.get()), &h2, 1.0e8,
                  &cp, &cs, &r2) == ARCHE_ERR_NULL,
              "C ABI step_host_d: NULL y");
    }
  }
}

// 4000 steps of one cell of the primordial Minimal model with y stored in float
// between steps; returns the largest |H total - 1| over the steps.  With
// `restore`, *fixed tells whether every element total get_y_float returned is
// the float of the first one (the totals do not drift in float).
double float_storage_drift(const arche::ModelRuntime& model, bool restore,
                           bool* fixed) {
  arche::ModelCellPtr cell = arche::model_cell_create_owned(model);
  const int n = arche::model_n_species(model);
  double* y = arche::model_cell_y(*cell);
  for (int i = 0; i < n; ++i) y[i] = 0.0;
  set_species(model, *cell, "H", 1.0 - 1.0e-4 - 2.0 * 1.0e-6);
  set_species(model, *cell, "H2", 1.0e-6);
  set_species(model, *cell, "H+", 1.0e-4);
  set_species(model, *cell, "e", 1.0e-4);
  set_species(model, *cell, "He", arche::abundance_ref::yHe);
  float totals[arche::kNumElementTotals];
  std::vector<float> yf(static_cast<std::size_t>(n));
  arche::model_cell_get_y_float(model, *cell, yf.data(), totals);
  float first[arche::kNumElementTotals];
  std::copy(totals, totals + arche::kNumElementTotals, first);
  if (fixed) *fixed = true;
  arche::ChemParams params{};
  params.T_rad = 2.725;
  arche::ChemShielding shield{};
  shield.zeta = 1.0e-17;
  double drift = 0.0;
  for (int step = 0; step < 4000; ++step) {
    arche::model_cell_reset(*cell);
    if (restore) {
      arche::model_cell_set_y_float(model, *cell, yf.data(), totals);
    } else {
      for (int i = 0; i < n; ++i) y[i] = static_cast<double>(yf[i]);
    }
    arche::model_cell_nH(*cell) = 1.0e2;
    arche::model_cell_T_K(*cell) = 1000.0;
    arche::model_cell_mu(*cell) = 1.22;
    arche::model_cell_gamma(*cell) = 5.0 / 3.0;
    const arche::ChemFullRates r =
        arche::model_step(model, *cell, 1.0e9, params, shield);
    require(!r.solver_failed, "step of the float-storage cell");
    arche::model_cell_get_y_float(model, *cell, yf.data(), totals);
    if (fixed && !std::equal(totals, totals + kGrains, first)) *fixed = false;
    for (int i = 0; i < n; ++i) y[i] = static_cast<double>(yf[i]);
    double t[arche::kNumElementTotals];
    arche::model_cell_element_totals(model, *cell, t);
    drift = std::max(drift, std::fabs(t[kH] - 1.0));
  }
  return drift;
}

// A Nakauchi2021 cell from the written-out state (n_H = 1e10 cm^-3, T = 750 K,
// Z = 1e-2), T_rad from t0 to t1 over the steps (the T_gr seed T_rad), steps of
// 1e8 s, one cell throughout (no reset).  mode 0: y kept in double in the cell;
// 1: y stored in float between the steps through set_y_float / get_y_float; 2:
// y stored in float by a plain cast.  Returns the number of grains of the
// stored state after each step; gr_v, if given, the stored Gr_v; fixed, if
// given (mode 1), whether every element total get_y_float returned is the float
// of the first one.
std::vector<double> metal_run(const arche::ModelRuntime& model, int mode,
                              int steps, double t0, double t1,
                              std::vector<double>* gr_v,
                              bool* fixed = nullptr) {
  arche::ModelCellPtr cell = arche::model_cell_create_owned(model);
  load_state(model, *cell);
  const int n = arche::model_n_species(model);
  const int i_grv = species_index(model, "Gr_v");
  double* y = arche::model_cell_y(*cell);
  std::vector<float> yf(static_cast<std::size_t>(n));
  float totals[arche::kNumElementTotals], first[arche::kNumElementTotals];
  arche::ChemShielding shield{};
  shield.zeta = 1.0e-17;
  std::vector<double> grains;
  if (fixed) *fixed = true;
  for (int step = 0; step < steps; ++step) {
    arche::ChemParams params{};
    params.Z_metal = 1.0e-2;
    params.T_rad = t0 + (t1 - t0) * step / std::max(1, steps - 1);
    params.T_gr_K = params.T_rad;
    if (step > 0 && mode == 1)
      arche::model_cell_set_y_float(model, *cell, yf.data(), totals);
    if (step > 0 && mode == 2)
      for (int i = 0; i < n; ++i) y[i] = static_cast<double>(yf[i]);
    arche::model_cell_nH(*cell) = 1.0e10;
    arche::model_cell_T_K(*cell) = 750.0;
    require(!arche::model_step(model, *cell, 1.0e8, params, shield).solver_failed,
            "metal step");
    if (mode == 1) {
      arche::model_cell_get_y_float(model, *cell, yf.data(), totals);
      if (step == 0)
        std::copy(totals, totals + arche::kNumElementTotals, first);
      if (fixed && !std::equal(totals, totals + kGrains, first)) *fixed = false;
    }
    if (mode == 2)
      for (int i = 0; i < n; ++i) yf[i] = static_cast<float>(y[i]);
    grains.push_back(mode == 0 ? grains_of(model, y)
                               : grains_of(model, yf.data()));
    if (gr_v)
      gr_v->push_back(mode == 0 ? y[i_grv] : static_cast<double>(yf[i_grv]));
  }
  return grains;
}

// Abundances that change slowly in float.  Nakauchi2019, n_H = 1e2 cm^-3,
// T = 1000 K, from the state of the 4000-step run after 1e10 s in double: 1000
// steps of dt with one registry cell kept, HostCell<float> against
// HostCell<double>.  Returns, per dt, the change of y(e) and y(H2) kept by the
// float cell (its change over the steps / that of the double cell) and the
// relative change per step r = |dy| / y of the double cell's first step.
struct Kept {
  double dt, r_e, kept_e, r_h2, kept_h2;
};
std::vector<Kept> slow_species(const arche::ModelRuntime& model) {
  const int n = arche::model_n_species(model);
  const int ie = species_index(model, "e"), ih2 = species_index(model, "H2");
  std::vector<double> y0(static_cast<std::size_t>(n), 0.0);
  const auto set = [&](const char* s, double v) {
    y0[static_cast<std::size_t>(species_index(model, s))] = v;
  };
  set("H", 1.0 - 1.0e-4 - 2.0e-6);
  set("H2", 1.0e-6);
  set("H+", 1.0e-4);
  set("e", 1.0e-4);
  set("He", arche::abundance_ref::yHe);
  arche::ChemParams p{};
  p.T_rad = 2.725;
  arche::ChemShielding sh{};
  sh.zeta = 1.0e-17;
  {
    arche::ModelCellPtr c = arche::model_cell_create_owned(model);
    arche::HostCell<double> h{y0.data(), nullptr, 1.0e2,
                              1000.0,    1.22,    5.0 / 3.0};
    for (int k = 0; k < 10; ++k) arche::model_step(model, *c, h, 1.0e9, p, sh);
  }
  const std::vector<float> yf0(y0.begin(), y0.end());
  const std::vector<double> yd0(yf0.begin(), yf0.end());
  std::vector<Kept> out;
  for (const double dt : {1.0e5, 1.0e6, 1.0e7, 1.0e9}) {
    std::vector<double> yd = yd0, y1;
    std::vector<float> yf = yf0;
    float tot[arche::kNumElementTotals];
    arche::model_element_totals(model, yf.data(), tot);
    arche::ModelCellPtr cd = arche::model_cell_create_owned(model);
    arche::ModelCellPtr cf = arche::model_cell_create_owned(model);
    for (int k = 0; k < 1000; ++k) {
      arche::HostCell<double> hd{yd.data(), nullptr, 1.0e2, 1000.0, 1.22, 1.6};
      arche::HostCell<float> hf{yf.data(), tot, 1.0e2f, 1000.0f, 1.22f, 1.6f};
      require(!arche::model_step(model, *cd, hd, dt, p, sh).solver_failed &&
                  !arche::model_step(model, *cf, hf, dt, p, sh).solver_failed,
              "slow-species steps");
      if (k == 0) y1 = yd;
    }
    const auto kept = [&](int i) {
      const double a = yd0[static_cast<std::size_t>(i)];
      return (static_cast<double>(yf[static_cast<std::size_t>(i)]) - a) /
             (yd[static_cast<std::size_t>(i)] - a);
    };
    const auto r = [&](int i) {
      const double a = yd0[static_cast<std::size_t>(i)];
      return std::fabs(y1[static_cast<std::size_t>(i)] - a) / a;
    };
    out.push_back({dt, r(ie), kept(ie), r(ih2), kept(ih2)});
  }
  return out;
}

// Two threads, each with its own cell of one runtime, take 5 metal steps with y
// stored in float; equal cells must give equal results.
void threads(const arche::ModelRuntime& model) {
  std::vector<std::vector<float>> out(2);
  std::vector<std::string> err(2);
  const auto work = [&](int k) {
    try {
      arche::ModelCellPtr cell = arche::model_cell_create_owned(model);
      load_state(model, *cell);
      std::vector<float> yf(
          static_cast<std::size_t>(arche::model_n_species(model)));
      float totals[arche::kNumElementTotals];
      arche::model_cell_get_y_float(model, *cell, yf.data(), totals);
      arche::ChemParams params{};
      params.Z_metal = 1.0e-2;
      params.T_rad = 300.0;
      params.T_gr_K = 300.0;
      arche::ChemShielding shield{};
      shield.zeta = 1.0e-17;
      for (int step = 0; step < 5; ++step) {
        arche::model_cell_set_y_float(model, *cell, yf.data(), totals);
        arche::model_cell_nH(*cell) = 1.0e10;
        arche::model_cell_T_K(*cell) = 750.0;
        if (arche::model_step(model, *cell, 1.0e8, params, shield).solver_failed)
          throw std::runtime_error("step failed");
        arche::model_cell_get_y_float(model, *cell, yf.data(), totals);
      }
      out[static_cast<std::size_t>(k)] = yf;
    } catch (const std::exception& e) {
      err[static_cast<std::size_t>(k)] = e.what();
    }
  };
  std::thread a(work, 0), b(work, 1);
  a.join();
  b.join();
  require(err[0].empty() && err[1].empty(),
          "two threads: " + err[0] + " / " + err[1]);
  require(out[0] == out[1], "two threads: equal cells give equal results");
}

}  // namespace

int main(int argc, char** argv) {
  const std::string prim_table =
      (argc > 1) ? argv[1] : std::string(PRIM_CHEM_TABLE);
  const std::string metal_table =
      (argc > 2) ? argv[2] : std::string(METAL_CHEM_TABLE);
  try {
    for (int i = 0; i < arche::model_count(); ++i) {
      const char* name = arche::model_registry_name(i);
      const bool is_metal = std::string(name).find("2021") != std::string::npos;
      arche::ModelRuntimePtr model =
          arche::model_create_owned(name, is_metal ? metal_table : prim_table);
      verify_model(*model);
      verify_host_double(*model);
      verify_host_float(*model);
      {
        const char* other_name =
            arche::model_registry_name((i + 1) % arche::model_count());
        const bool other_metal =
            std::string(other_name).find("2021") != std::string::npos;
        arche::ModelRuntimePtr other = arche::model_create_owned(
            other_name, other_metal ? metal_table : prim_table);
        verify_wrong_cell(*model, *other);
      }
      std::printf(
          "[float_io] %-22s host cells: double = registry calls bit for "
          "bit (persistent, pooled), float = set/get_y_float, rates "
          "rounded; a cell of another model rejected; C ABI\n",
          name);
    }
    arche::ModelRuntimePtr pm =
        arche::model_create_owned("Nakauchi2019_Minimal", prim_table);
    bool fixed_prim = false;
    const double with = float_storage_drift(*pm, true, &fixed_prim);
    const double without = float_storage_drift(*pm, false, nullptr);
    std::printf(
        "[float_io] 4000 steps, y stored in float: max |H total - 1| = %.2e "
        "with set_y_float, %.2e with a plain cast\n",
        with, without);
    require(with <= 1.0e-7, "H total with set_y_float over 4000 steps");
    require(fixed_prim, "float element totals unchanged over 4000 steps");

    arche::ModelRuntimePtr mf =
        arche::model_create_owned("Nakauchi2021", metal_table);
    // A constant grain volume below 1: Gr_v rounded up would evaporate grains
    // at every step without the scaling of get_y_float.
    std::vector<double> grv;
    bool fixed_const = false, fixed_evap = false;
    const std::vector<double> g =
        metal_run(*mf, 1, 300, 300.0, 300.0, &grv, &fixed_const);
    const std::vector<double> g_c = metal_run(*mf, 2, 300, 300.0, 300.0, nullptr);
    const double change = g.back() / g.front() - 1.0;
    bool constant = true;
    for (std::size_t s = 1; s < grv.size(); ++s)
      if (grv[s] != grv[1]) constant = false;
    std::printf(
        "[float_io] Nakauchi2021, constant grain volume (Gr_v %.9g), 300 steps "
        "in float: grains changed by %.2e (cast %.2e)\n",
        grv[1], change, g_c.back() / g_c.front() - 1.0);
    require(grv[1] > 0.0 && grv[1] < 1.0, "grain volume below 1");
    require(constant, "Gr_v constant from the second step on");
    require(std::fabs(change) <= std::ldexp(1.0, -23),
            "grains at a constant grain volume");

    const std::vector<double> e_d = metal_run(*mf, 0, 500, 100.0, 250.0, nullptr);
    const std::vector<double> e_f =
        metal_run(*mf, 1, 500, 100.0, 250.0, nullptr, &fixed_evap);
    std::printf(
        "[float_io] Nakauchi2021, ice evaporating (T_rad 100 -> 250 K), 500 "
        "steps: grains %.3e of the start (double), float / double - 1 = "
        "%.2e\n",
        e_d.back() / e_d.front(), e_f.back() / e_d.back() - 1.0);
    require(e_d.back() < 0.9 * e_d.front(), "the ice evaporates");
    require(rel(e_f.back(), e_d.back()) <= 1.0e-8 * 500,
            "grains of the float cell while the ice evaporates");
    require(fixed_const && fixed_evap,
            "float element totals unchanged over the metal steps");
    std::printf(
        "[float_io] float element totals unchanged, bit for bit: 4000 "
        "primordial, 300 + 500 metal steps\n");

    {
      arche::ModelRuntimePtr pf =
          arche::model_create_owned("Nakauchi2019", prim_table);
      const std::vector<Kept> ks = slow_species(*pf);
      for (const Kept& k : ks)
        std::printf(
            "[float_io] Nakauchi2019, n_H = 1e2, T = 1000 K, 1000 steps of "
            "dt = %.0e s in float: change kept e %.3f (r %.1e), H2 %.3f (r "
            "%.1e)\n",
            k.dt, k.kept_e, k.r_e, k.kept_h2, k.r_h2);
      require(std::fabs(ks.back().kept_e - 1.0) <= 0.01 &&
                  std::fabs(ks.back().kept_h2 - 1.0) <= 0.01,
              "slow species: the change kept within 1 % at dt = 1e9 s");
    }
    threads(*mf);
    std::printf("[float_io] two threads: equal results\n");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FAIL: %s\n", e.what());
    return 1;
  }
  std::printf("api_float_io: PASS\n");
  return 0;
}
