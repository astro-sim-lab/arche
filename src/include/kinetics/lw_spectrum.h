// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ---------------------------------------------------------------------------
// lw_spectrum.h — the spectral shape of the external field below 13.6 eV, and
// the H- photodetachment factor ChemShielding::Hm_photodetach it gives.
//
// J_LW21 is the intensity at 12.4 eV.  The H2 and HD photodissociation rates
// take it as it is (solve/integrator.h lw_rates); the H- photodetachment rate,
// set by the photons from the 0.74 eV threshold up, depends on the shape:
//
//   k_H- = 4 pi int_{0.74 eV}^{13.6 eV} J_nu sigma_H-(nu) / (h nu) dnu
//        = 1.1e-10 J_LW21 F   [s^-1],
//
// with sigma_H- of Tegmark et al. (1997, App. A; a fit to Wishart 1979),
// sigma = 3.486e-16 (x - 1)^1.5 x^-3.11 cm^2, x = h nu / 0.74 eV.  F is the
// ratio of the integral for the shape to that for J_nu flat in nu (F = 1, the
// default; 1.1e-10 is that rate per J_LW21).  J_nu = 0 above 13.6 eV.
//
// Shapes (each normalised to J_nu = 1e-21 J_LW21 at 12.4 eV):
//   flat       J_nu independent of nu (F = 1)
//   powerlaw   J_nu ∝ nu^-1 (Omukai 2001, type a)
//   blackbody  J_nu ∝ B_nu(T_bb) (T_bb = 1e4 K: Omukai 2001, type b; 1e4 and
//              1e5 K: Shang, Bryan & Haiman 2010, "T4" and "T5")
// ---------------------------------------------------------------------------
#include <cmath>
#include <initializer_list>
#include <limits>
#include <string>
#include <string_view>

#include "core/state.h"  // abundance::to_lower_ascii, phys::k_B_eV

namespace arche {


// Black-body temperatures accepted [K].
inline constexpr double kLwTbbMin = 1.0e3;
inline constexpr double kLwTbbMax = 1.0e7;

inline constexpr const char* kLwSpectrumNames = "flat, powerlaw, blackbody";

// Run-time name: flat, powerlaw, blackbody.
inline constexpr const char* lw_spectrum_name(LwSpectrum s) {
  switch (s) {
    case LwSpectrum::Flat:
      return "flat";
    case LwSpectrum::PowerLaw:
      return "powerlaw";
    case LwSpectrum::Blackbody:
      return "blackbody";
  }
  return "invalid";
}

// Parse a run-time name (case-insensitive).  Returns false, leaving `out`
// unchanged, for anything else (the caller stops the run).
inline bool parse_lw_spectrum(std::string_view s, LwSpectrum& out) {
  const std::string v = abundance::to_lower_ascii(s);
  for (const LwSpectrum c :
       {LwSpectrum::Flat, LwSpectrum::PowerLaw, LwSpectrum::Blackbody}) {
    if (v == lw_spectrum_name(c)) {
      out = c;
      return true;
    }
  }
  return false;
}

namespace lw_spectrum_detail {

// sigma_H- / 3.486e-16 cm^2 at E [eV] (the constant cancels in F).
inline double hm_sigma_shape(double E_eV) {
  const double x = E_eV / 0.74;
  return x > 1.0 ? std::pow(x - 1.0, 1.5) * std::pow(x, -3.11) : 0.0;
}

// J_nu(E) / J_nu(12.4 eV) of the shape.
inline double shape_ratio(LwSpectrum s, double T_bb_K, double E_eV) {
  constexpr double En = 12.4;
  switch (s) {
    case LwSpectrum::Flat:
      return 1.0;
    case LwSpectrum::PowerLaw:
      return En / E_eV;
    case LwSpectrum::Blackbody: {
      // B(E)/B(En) = (E/En)^3 (e^{En/kT} - 1)/(e^{E/kT} - 1), written without
      // overflow for E/kT up to 13.6 eV / (k_B 1e3 K) = 158.
      const double kT = phys::k_B_eV * T_bb_K;
      const double r = E_eV / En;
      return r * r * r * std::exp((En - E_eV) / kT) *
             (-std::expm1(-En / kT)) / (-std::expm1(-E_eV / kT));
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace lw_spectrum_detail

// ---------------------------------------------------------------------------
// hminus_photodetach_factor — F of the header comment for the shape s (T_bb_K
// is read for blackbody only).  Flat returns 1 exactly.  The two integrals
// over ln E from 0.74 to 13.6 eV use the same 16384-point midpoint rule (the
// relative error of F is below 1e-7 for the shapes above).  NaN for a
// blackbody with T_bb outside [kLwTbbMin, kLwTbbMax] or an invalid s.
// ---------------------------------------------------------------------------
inline double hminus_photodetach_factor(LwSpectrum s, double T_bb_K = 0.0) {
  using namespace lw_spectrum_detail;
  if (s == LwSpectrum::Flat) return 1.0;
  if (s != LwSpectrum::PowerLaw && s != LwSpectrum::Blackbody)
    return std::numeric_limits<double>::quiet_NaN();
  if (s == LwSpectrum::Blackbody &&
      !(T_bb_K >= kLwTbbMin && T_bb_K <= kLwTbbMax))
    return std::numeric_limits<double>::quiet_NaN();
  constexpr int n = 16384;
  const double a = std::log(0.74), b = std::log(13.6);
  const double dl = (b - a) / n;
  double num = 0.0, den = 0.0;
  for (int i = 0; i < n; ++i) {
    const double E = std::exp(a + (i + 0.5) * dl);
    const double sg = hm_sigma_shape(E);
    num += sg * shape_ratio(s, T_bb_K, E);
    den += sg;
  }
  return num / den;
}

}  // namespace arche
