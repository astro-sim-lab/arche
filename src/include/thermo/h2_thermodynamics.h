// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// h2_thermodynamics.h — H2 internal degrees of freedom for the EOS.

#include <algorithm>
#include <cmath>

#include "core/exp_range.h"

namespace arche::thermo {

// H2 with a fixed ortho:para ratio of 3:1 (normal H2): a rigid rotor
// (theta_rot = 85.4 K, levels E_K = theta_rot K(K+1)) and a harmonic oscillator
// (theta_vib = 6100 K).
//
// c_H2 — heat capacity at constant volume per H2 molecule in units of k_B,
// dE/dT = 1.5 + c_rot + c_vib (1/(gamma-1) of pure H2).
// e_H2 — internal energy per H2 molecule [K] (energy / k_B),
// 1.5 T + E_rot(T) + E_vib(T), with d e_H2/dT = c_H2.  Each spin species is
// measured from its lowest level: para from K = 0, ortho from K = 1.  The model
// does not convert ortho into para, so the ortho K = 1 energy (2 theta_rot) is
// not available as heat, and e_H2 -> 0 as T -> 0.  E_vib = theta_vib /
// (e^x - 1), x = theta_vib / T, is measured from the ground vibrational state.
//
// The rotational terms are evaluated from the para/ortho partition functions
// through 1e6 K.  Above 1000 K, include enough rotational states that the final
// state's Boltzmann exponent is at least 60.  At still higher temperatures use
// the rigid-rotor expansions E_rot = T - theta_rot/3 - theta_rot^2/(45 T)
// (minus the ortho offset 0.75 * 2 theta_rot) and c_rot = 1 + (theta_rot/T)^2/45;
// they avoid an impractical O(sqrt(T)) state sum in the public EOS inversion.
// Through 1000 K the sum keeps K_max = 20; the state count is continuous at
// 1000 K, so neither function has a classical switch there.  c_rot is the
// central difference of E_rot with relative step 1e-3.
//
// The Boltzmann factors exp(-theta K(K+1)/T) are the powers r^{K(K+1)} of
// r = exp(-theta/T), built by g_K = g_{K-1} s_K with s_K = r^{2K} = s_{K-1} r^2;
// every 16th level takes g_K and s_K from exp directly, so the rounding of the
// products does not accumulate over the long sums above 1000 K.  The vibrational
// terms use e^x - 1 = expm1(x), which keeps its precision as x = 6100 K / T -> 0.
namespace detail {

constexpr double kH2ThetaRotK = 85.4;
constexpr double kH2ThetaVibK = 6.1e3;
constexpr int kH2RotKAnchor = 16;
constexpr double kH2RotAsymptoticStartK = 1.0e6;

// Highest rotational level of the state sums at T_K <= kH2RotAsymptoticStartK.
inline int h2_rot_k_max(double T_K) {
  constexpr int k_max_legacy = 20;
  if (!(T_K > 1.0e3)) return k_max_legacy;
  const double root =
      0.5 * (std::sqrt(1.0 + 240.0 * T_K / kH2ThetaRotK) - 1.0);
  return std::max(k_max_legacy, static_cast<int>(std::ceil(root)));
}

inline double c_H2_eval(double T_K) {
  constexpr double theta_rot_K = kH2ThetaRotK;
  constexpr int k_anchor = kH2RotKAnchor;
  constexpr double asymptotic_start_K = kH2RotAsymptoticStartK;
  double c_rot;
  if (T_K > asymptotic_start_K) {
    const double theta_over_T = theta_rot_K / T_K;
    c_rot = 1.0 + theta_over_T * theta_over_T / 45.0;
  } else {
    const int K_max = h2_rot_k_max(T_K);

    constexpr double eps = 1.0e-3;
    const double T_b = (1.0 - eps) * T_K;
    const double T_f = (1.0 + eps) * T_K;
    const double rb = std::exp(-theta_rot_K / T_b);
    const double rf = std::exp(-theta_rot_K / T_f);
    const double rb2 = rb * rb, rf2 = rf * rf;
    double gb = 1.0, gf = 1.0;  // r^{K(K+1)}
    double sb = 1.0, sf = 1.0;  // r^{2K}
    double Zp_b = 0, Zp_f = 0, Xp_b = 0, Xp_f = 0;
    double Zo_b = 0, Zo_f = 0, Xo_b = 0, Xo_f = 0;
    for (int K = 0; K <= K_max; ++K) {
      const double E = theta_rot_K * static_cast<double>(K * (K + 1));
      if (K > 0 && K % k_anchor == 0) {
        const double E2K = theta_rot_K * static_cast<double>(2 * K);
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
    double Erot_f = 0.25 * (Xp_f / Zp_f) + 0.75 * (Xo_f / Zo_f);
    double Erot_b = 0.25 * (Xp_b / Zp_b) + 0.75 * (Xo_b / Zo_b);
    c_rot = (Erot_f - Erot_b) / (2.0 * eps * T_K);
  }
  const double x = kH2ThetaVibK / T_K;
  double c_vib = 0.0;
  if (x <= 1.0e2) {
    const double em1 = std::expm1(x);
    c_vib = (x * x * (em1 + 1.0)) / (em1 * em1);
  }
  return 1.5 + c_rot + c_vib;
}

// The ortho energies enter as theta_rot (K(K+1) - 2), exact integers times
// theta_rot, so measuring them from K = 1 loses no digits at low T.  The para
// and ortho weights stay r^{K(K+1)} (the shift cancels in each ratio X/Z).
inline double e_H2_eval(double T_K) {
  constexpr double theta_rot_K = kH2ThetaRotK;
  constexpr int k_anchor = kH2RotKAnchor;
  double e_rot;
  if (T_K > kH2RotAsymptoticStartK) {
    e_rot = T_K - theta_rot_K / 3.0 -
            theta_rot_K * theta_rot_K / (45.0 * T_K) - 1.5 * theta_rot_K;
  } else {
    const int K_max = h2_rot_k_max(T_K);
    const double r = std::exp(-theta_rot_K / T_K);
    const double r2 = r * r;
    double g = 1.0;  // r^{K(K+1)}
    double s = 1.0;  // r^{2K}
    double Zp = 0, Xp = 0, Zo = 0, Xo = 0;
    for (int K = 0; K <= K_max; ++K) {
      if (K > 0 && K % k_anchor == 0) {
        g = exp_or_zero(-theta_rot_K * static_cast<double>(K * (K + 1)) / T_K);
        s = std::exp(-theta_rot_K * static_cast<double>(2 * K) / T_K);
      } else if (K > 0) {
        s *= r2;
        g *= s;
      }
      const double w = static_cast<double>(2 * K + 1) * g;
      if (K % 2 == 0) {
        Zp += w;
        Xp += theta_rot_K * static_cast<double>(K * (K + 1)) * w;
      } else {
        Zo += w;
        Xo += theta_rot_K * static_cast<double>(K * (K + 1) - 2) * w;
      }
    }
    e_rot = 0.25 * (Xp / Zp) + 0.75 * (Xo / Zo);
  }
  const double x = kH2ThetaVibK / T_K;
  const double e_vib = (x <= 1.0e2) ? kH2ThetaVibK / std::expm1(x) : 0.0;
  return 1.5 * T_K + e_rot + e_vib;
}

}  // namespace detail

// c_H2(T) = detail::c_H2_eval(T) and e_H2(T) = detail::e_H2_eval(T).  Each is
// evaluated at one temperature many times in a row (every abundance column of an
// energy-row Jacobian shares the temperature), so each keeps its last value per
// thread.  Defined in thermo/eos.cc, so every caller shares one compiled
// evaluation and the kept value is exactly what that evaluation returns.
double c_H2(double T_K);
double e_H2(double T_K);

}  // namespace arche::thermo
