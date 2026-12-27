// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
// ---------------------------------------------------------------------------
// arche_float_io.cc — single-precision abundance I/O of the registry cells
// (api/arche_api.h: model_cell_element_totals, model_cell_set_y_float,
// model_cell_get_y_float) and the steps of host cells in float or double
// (model_element_totals, model_step of HostCell<float> / HostCell<double>).
//
// A translation unit of its own, apart from arche_api.cc: the kernel is
// instantiated there, and code added to that unit can change how the compiler
// optimises the kernel, and with it the last bits of the double results.  This
// unit uses only the public registry calls and solve/element_totals.h.
// ---------------------------------------------------------------------------
#include <array>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <string>

#include "api/arche_api.h"
#include "solve/element_totals.h"

namespace arche {

static_assert(kNumElementTotals == element_totals::kN,
              "kNumElementTotals must equal the number of conserved totals");

namespace {

// Catalog index of every species of a model, in its y[] order.
struct SpeciesMap {
  std::string model;  // model_name of the map; empty: not built yet
  int n = 0;
  std::array<int, element_totals::kNCat> sp{};
};

// The map of model m.  model_species lists catalog names, so each is looked up in
// the catalog once per thread and model; a call with the same model as the thread's
// last one only compares the name.
const SpeciesMap& species_map(const ModelRuntime& m) {
  thread_local SpeciesMap map;
  const char* name = model_name(m);
  if (map.model == name) return map;
  const int n = model_n_species(m);
  if (n < 0 || n > element_totals::kNCat)
    throw std::runtime_error("arche: model species count outside the catalog");
  const char* const* names = model_species(m);
  SpeciesMap built;
  built.n = n;
  for (int i = 0; i < n; ++i) {
    int found = -1;
    for (int j = 0; j < element_totals::kNCat && found < 0; ++j)
      if (std::strcmp(names[i], species_name(static_cast<SpId>(j))) == 0)
        found = j;
    if (found < 0)
      throw std::runtime_error(std::string("arche: species '") + names[i] +
                               "' is not in the catalog");
    built.sp[i] = found;
  }
  built.model = name;
  map = built;
  return map;
}

// Throws std::invalid_argument if c was not created from m: the calls below
// read or write model_n_species(m) values of the cell's y.
void check_cell(const ModelRuntime& m, const ModelCell& c, const char* fn) {
  if (!model_cell_matches(m, c))
    throw std::invalid_argument(std::string("arche::") + fn +
                                ": the cell was not created from this model");
}

}  // namespace

void model_cell_element_totals(const ModelRuntime& m, const ModelCell& c,
                               double* totals) {
  if (!totals)
    throw std::invalid_argument("arche::model_cell_element_totals: totals is null");
  check_cell(m, c, "model_cell_element_totals");
  const SpeciesMap& map = species_map(m);
  const std::array<double, element_totals::kN> t =
      element_totals::totals(model_cell_y(c), map.sp.data(), map.n);
  for (int k = 0; k < element_totals::kN; ++k) totals[k] = t[k];
}

void model_cell_set_y_float(const ModelRuntime& m, ModelCell& c, const float* y,
                            const float* totals) {
  if (!y || !totals)
    throw std::invalid_argument(
        "arche::model_cell_set_y_float: y and totals must not be null");
  check_cell(m, c, "model_cell_set_y_float");
  const SpeciesMap& map = species_map(m);
  std::array<double, element_totals::kN> td{};
  for (int k = 0; k < element_totals::kN; ++k) {
    td[k] = static_cast<double>(totals[k]);
    if (!std::isfinite(td[k]) || td[k] < 0.0)
      throw std::invalid_argument(
          "arche::model_cell_set_y_float: the totals must be finite and "
          "non-negative");
  }
  std::array<double, element_totals::kNCat> yd{};
  for (int i = 0; i < map.n; ++i) {
    yd[i] = static_cast<double>(y[i]);
    if (!std::isfinite(yd[i]) || yd[i] < 0.0)
      throw std::invalid_argument(
          "arche::model_cell_set_y_float: y must be finite and non-negative");
  }
  const int k =
      element_totals::uncarried_row(yd.data(), map.sp.data(), map.n, td.data());
  if (k >= 0)
    throw std::invalid_argument(
        std::string("arche::model_cell_set_y_float: the totals have ") +
        (k < composition::kNElements ? composition::kElementNames[k]
                                     : "grains") +
        " but y holds none of it");
  if (!element_totals::restore(yd.data(), map.sp.data(), map.n, td.data(),
                               ChemParams{}.atol))
    throw std::invalid_argument(
        "arche::model_cell_set_y_float: y does not have the given element "
        "totals (a species would move by more than 1e-2 of itself, other than "
        "by at most 1e-16 per H nucleus, to reach them and zero net charge); "
        "the totals must be those of the gas that y describes");
  double* yc = model_cell_y(c);
  for (int i = 0; i < map.n; ++i) yc[i] = yd[i];
}

void model_cell_get_y_float(const ModelRuntime& m, const ModelCell& c, float* y,
                            float* totals) {
  if (!y || !totals)
    throw std::invalid_argument(
        "arche::model_cell_get_y_float: y and totals must not be null");
  check_cell(m, c, "model_cell_get_y_float");
  const SpeciesMap& map = species_map(m);
  std::array<double, element_totals::kN> td{};
  element_totals::store_float(model_cell_y(c), map.sp.data(), map.n, y,
                              td.data());
  for (int k = 0; k < element_totals::kN; ++k)
    totals[k] = static_cast<float>(td[k]);
}

namespace {

// The totals of the host's y in its own type (model_element_totals).
template <class Real>
void host_element_totals(const ModelRuntime& m, const Real* y, Real* totals) {
  if (!y || !totals)
    throw std::invalid_argument(
        "arche::model_element_totals: y and totals must not be null");
  const SpeciesMap& map = species_map(m);
  std::array<double, element_totals::kNCat> yd{};
  for (int i = 0; i < map.n; ++i) {
    yd[i] = static_cast<double>(y[i]);
    if (!std::isfinite(yd[i]) || yd[i] < 0.0)
      throw std::invalid_argument(
          "arche::model_element_totals: y must be finite and non-negative");
  }
  const std::array<double, element_totals::kN> t =
      element_totals::totals(yd.data(), map.sp.data(), map.n);
  for (int k = 0; k < element_totals::kN; ++k)
    totals[k] = static_cast<Real>(t[k]);
}

// The host's scalars in the registry cell.
template <class Real>
void load_scalars(ModelCell& c, const HostCell<Real>& h) {
  model_cell_nH(c) = h.nH;
  model_cell_T_K(c) = h.T_K;
  model_cell_mu(c) = h.mu;
  model_cell_gamma(c) = h.gamma;
}

// The rates in float: each rate rounded to nearest, status and flags as they
// are.
ChemFullRatesF to_float(const ChemFullRates& r) {
  static_assert(
      sizeof(ChemFullRates) == sizeof(SolveStatus) + 22 * sizeof(double) + 8,
      "ChemFullRates has a new member: add it to ChemFullRatesF and "
      "convert it here");
  ChemFullRatesF f;
  f.status = r.status;
  f.Lambda_net = static_cast<float>(r.Lambda_net);
  f.Lambda_line = static_cast<float>(r.Lambda_line);
  f.Lambda_cnt = static_cast<float>(r.Lambda_cnt);
  f.Lambda_chem = static_cast<float>(r.Lambda_chem);
  f.Gamma_CR = static_cast<float>(r.Gamma_CR);
  f.Gamma_X = static_cast<float>(r.Gamma_X);
  f.Lambda_H2 = static_cast<float>(r.Lambda_H2);
  f.Lambda_HD = static_cast<float>(r.Lambda_HD);
  f.Lambda_Lya = static_cast<float>(r.Lambda_Lya);
  f.Lambda_CO = static_cast<float>(r.Lambda_CO);
  f.Lambda_OH = static_cast<float>(r.Lambda_OH);
  f.Lambda_H2O = static_cast<float>(r.Lambda_H2O);
  f.Lambda_CII = static_cast<float>(r.Lambda_CII);
  f.Lambda_CI = static_cast<float>(r.Lambda_CI);
  f.Lambda_OI = static_cast<float>(r.Lambda_OI);
  f.Lambda_gr = static_cast<float>(r.Lambda_gr);
  f.Lambda_gas = static_cast<float>(r.Lambda_gas);
  f.k_gas = static_cast<float>(r.k_gas);
  f.k_gr = static_cast<float>(r.k_gr);
  f.tau_cnt = static_cast<float>(r.tau_cnt);
  f.esc_cnt = static_cast<float>(r.esc_cnt);
  f.T_gr_K = static_cast<float>(r.T_gr_K);
  f.solver_failed = r.solver_failed;
  f.conservation_projected = r.conservation_projected;
  return f;
}

}  // namespace

void model_element_totals(const ModelRuntime& m, const float* y,
                          float* totals) {
  host_element_totals(m, y, totals);
}
void model_element_totals(const ModelRuntime& m, const double* y,
                          double* totals) {
  host_element_totals(m, y, totals);
}

ChemFullRates model_step(const ModelRuntime& m, ModelCell& c,
                         HostCell<double>& cell, double dt,
                         const ChemParams& params,
                         const ChemShielding& shield) {
  if (!cell.y) throw std::invalid_argument("arche::model_step: cell.y is null");
  check_cell(m, c, "model_step");
  const int n = model_n_species(m);
  double* y = model_cell_y(c);
  for (int i = 0; i < n; ++i) y[i] = cell.y[i];
  load_scalars(c, cell);
  const ChemFullRates r = model_step(m, c, dt, params, shield);
  if (!r.solver_failed) {
    for (int i = 0; i < n; ++i) cell.y[i] = y[i];
    cell.mu = model_cell_mu(c);
    cell.gamma = model_cell_gamma(c);
  }
  return r;
}

ChemFullRatesF model_step(const ModelRuntime& m, ModelCell& c,
                          HostCell<float>& cell, double dt,
                          const ChemParams& params,
                          const ChemShielding& shield) {
  if (!cell.y || !cell.totals)
    throw std::invalid_argument(
        "arche::model_step: cell.y and cell.totals must not be null");
  check_cell(m, c, "model_step");
  model_cell_set_y_float(m, c, cell.y, cell.totals);
  load_scalars(c, cell);
  const ChemFullRates r = model_step(m, c, dt, params, shield);
  if (!r.solver_failed) {
    model_cell_get_y_float(m, c, cell.y, cell.totals);
    cell.mu = static_cast<float>(model_cell_mu(c));
    cell.gamma = static_cast<float>(model_cell_gamma(c));
  }
  return to_float(r);
}

}  // namespace arche
