// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// magnetic_eta_hall_cells.inc — the cells of the magnetic_eta_hall test: four
// composition/density/temperature states, loaded into any registered model
// (species a model lacks are skipped; the electrons balance what is present),
// and the field strengths.  Included by magnetic_eta_hall.cc, and by the program
// that wrote its table of eta_O and eta_A from the Hall-less library.
// Needs <cstring>, <stdexcept>, <string> and api/arche_api.h before it.

struct EtaState {
  double nH;    // [cm^-3]
  double T_K;   // [K]
  double y_H2;  // per H nucleus
  double y_Hp;
  double y_Cp;
  double y_Grm;  // Gr-, metal models only (in the MRN bins, see resistivity.h)
};

inline constexpr int kNEtaStates = 4;
inline constexpr EtaState kEtaStates[kNEtaStates] = {
    {1.0e4, 150.0, 1.0e-3, 1.0e-7, 0.0, 0.0},
    {1.0e8, 500.0, 0.2, 1.0e-8, 1.0e-9, 0.0},
    {1.0e12, 1000.0, 0.45, 1.0e-12, 1.0e-13, 0.0},
    {1.0e10, 300.0, 0.3, 1.0e-9, 1.0e-10, 5.0e-11},
};

inline constexpr int kNEtaB = 4;
inline constexpr double kEtaB_G[kNEtaB] = {1.0e-8, 1.0e-5, 1.0e-2, 1.0e1};

inline int eta_species_index(const arche::ModelRuntime& m, const char* name) {
  const char* const* names = arche::model_species(m);
  for (int i = 0; i < arche::model_n_species(m); ++i)
    if (std::strcmp(names[i], name) == 0) return i;
  return -1;
}

// Charge-neutral cell of the model: H, H2, He, H+, and C+ and Gr- where the
// model has them; e = H+ + C+ - Gr-.
inline void load_eta_cell(const arche::ModelRuntime& m, arche::ModelCell& cell,
                          const EtaState& s) {
  double* y = arche::model_cell_y(cell);
  for (int i = 0; i < arche::model_n_species(m); ++i) y[i] = 0.0;
  auto set = [&](const char* name, double v) {
    const int i = eta_species_index(m, name);
    if (i >= 0) y[i] = v;
    return i >= 0;
  };
  const bool has_Cp = set("C+", s.y_Cp);
  const bool has_Grm = set("Gr-", s.y_Grm);
  set("H2", s.y_H2);
  set("H+", s.y_Hp);
  set("H", 1.0 - 2.0 * s.y_H2 - s.y_Hp);
  set("He", arche::abundance_ref::yHe);
  set("e", s.y_Hp + (has_Cp ? s.y_Cp : 0.0) - (has_Grm ? s.y_Grm : 0.0));
  arche::model_cell_nH(cell) = s.nH;
  arche::model_cell_T_K(cell) = s.T_K;
}
