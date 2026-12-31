// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

#include "core/finite.h"  // arche::is_finite, is_nan, is_inf (finite-math-only safe)
#include "core/exp_range.h"
#include "kinetics/lw_spectrum.h"

namespace arche::hydrogen_excitation {

// H(n=1..5), Omukai (2001), Appendix B. Rates in s^-1; shell energies in eV.
inline constexpr double energy(int n) { return 13.598 * (1. - 1. / (n * n)); }
struct Line {
  int upper, lower;  // zero-based shell indices
  double A, oscillator, alpha, chi;
};
inline constexpr std::array<Line, 10> lines{{{1, 0, 6.27e8, .4162, 24, .28},
                                             {2, 0, 5.575e7, .07910, 22, .37},
                                             {2, 1, 4.410e7, .6407, 67, .30},
                                             {3, 0, 1.278e7, .02899, 22, .39},
                                             {3, 1, 8.419e6, .1193, 58, .45},
                                             {3, 2, 8.986e6, .8421, 124, .26},
                                             {4, 0, 4.125e6, .01394, 21, .41},
                                             {4, 1, 2.530e6, .04467, 56, .52},
                                             {4, 2, 2.201e6, .1506, 101, .42},
                                             {4, 3, 2.699e6, 1.038, 185, .21}}};

inline std::array<double, 10> photon_occupations(double J21,
                                                 LwSpectrum spectrum,
                                                 double Tbb) {
  std::array<double, 10> q{};
  if (J21 <= 0.) return q;
  constexpr double light = 2.99792458e10;
  for (unsigned i = 0; i < lines.size(); ++i) {
    const auto& line = lines[i];
    const double E = energy(line.upper + 1) - energy(line.lower + 1);
    const double nu = E * phys::eV_to_erg / phys::h_P;
    q[i] = 1.e-21 * J21 * lw_spectrum_detail::shape_ratio(spectrum, Tbb, E) *
           light * light / (2. * phys::h_P * nu * nu * nu);
  }
  return q;
}

using Shells = std::array<double, 5>;
using Transitions = std::array<Shells, 5>;

// Eliminate shells from highest to lowest by adding the rates of indirect
// paths. Back substitution and normalization give the stationary fractions.
// Only sums of positive rates occur, even in the coronal limit.
inline Shells stationary(Transitions rates) {
  Shells outgoing{};
  for (int u = 4; u > 0; --u) {
    for (int l = 0; l < u; ++l) outgoing[u] += rates[u][l];
    for (int l = 0; l < u; ++l)
      for (int k = 0; k < u; ++k)
        if (l != k) rates[l][k] += rates[l][u] * (rates[u][k] / outgoing[u]);
  }
  Shells x{1.};
  double sum = 1.;
  for (int u = 1; u < 5; ++u) {
    for (int l = 0; l < u; ++l) x[u] += x[l] * rates[l][u];
    x[u] /= outgoing[u];
    sum += x[u];
  }
  for (auto& value : x) value /= sum;
  return x;
}

struct AtomicFractions {
  Shells x;
  double partition;  // LTE partition divided by the ground degeneracy
  double s_fraction;  // share of 2s in n = 2 (1/4 when l-mixing dominates)
};

inline AtomicFractions solve(double T, double nHI, double ne, double radius,
                             double tff,
                             const std::array<double, 10>& photons) {
  constexpr double light = 2.99792458e10;
  const double v = std::sqrt(2. * phys::k_B * T / phys::m_p);
  const double xi = .9 * radius / (3. * tff * v);
  const double lya_geometry = 1.6 / (1. + .05 * std::pow(xi, 1.5));
  const double mix =
      6.21e-4 * std::max(0., std::log(5.7 * T) + .78) * ne / std::sqrt(T);
  const double frac_s = mix / (4. * mix + 3. * 8.23);
  const double two_photon = 8.23 * frac_s;
  std::array<double, 10> spontaneous{}, tau_scale{}, loss{}, ratio{};
  Transitions collisions{};
  double partition = 1.;
  for (int n = 2; n <= 5; ++n) {
    partition += n * n * exp_or_zero(-energy(n) / (phys::k_B_eV * T));
  }
  for (unsigned i = 0; i < lines.size(); ++i) {
    const auto& line = lines[i];
    const int u = line.upper, l = line.lower;
    const double U = u + 1, L = l + 1, g = U * U / (L * L),
                 d = 1. / (L * L) - 1. / (U * U);
    const double E = 13.598 * d, b = E / (phys::k_B_eV * T);
    const double qe = 1.e-8 * std::pow(L * L / (U * U - L * L), 1.5) * L * L /
                      g * line.alpha * std::sqrt(b) * (b + 1.) / (b + line.chi);
    const double qH = 7.86e-15 / g / (d * d) * line.oscillator * std::sqrt(T) *
                      (1. + 1.27e-5 * T / d) /
                      (1. + 4.76e-17 * T * T / (d * d));
    const double down = ne * qe + nHI * qH;
    collisions[u][l] = down;
    collisions[l][u] = down * g * exp_or_zero(-b);
    spontaneous[i] = line.A * (i == 0 ? 1. - frac_s : 1.);
    loss[i] = std::log1p((down + (i == 0 ? two_photon : 0.)) / spontaneous[i]);
    const double lambda = light * phys::h_P / (E * phys::eV_to_erg);
    const double path = i == 0 ? radius : std::min(radius, 3. * v * tff);
    tau_scale[i] = spontaneous[i] * lambda * lambda * lambda * nHI * path /
                   (8. * phys::pi * v);
    ratio[i] = g;
  }
  collisions[1][0] += two_photon;
  Shells x{1.};
  for (int iter = 0; iter < 120; ++iter) {
    Transitions rates = collisions;
    for (unsigned i = 0; i < lines.size(); ++i) {
      const int u = lines[i].upper, l = lines[i].lower;
      const double tau = tau_scale[i] * std::max(0., ratio[i] * x[l] - x[u]);
      const double scatter =
          i == 0 ? lya_geometry * tau
                 : (tau < 1.e4 ? 1.6 * tau : 160. * std::sqrt(tau));
      const double escape =
          spontaneous[i] * exp_or_zero(-scatter * loss[i]) / (1. + scatter);
      rates[u][l] += escape * (1. + photons[i]);
      rates[l][u] += escape * ratio[i] * photons[i];
    }
    const Shells next = stationary(rates);
    double err = 0.;
    for (int n = 0; n < 5; ++n) {
      if (!arche::is_finite(next[n])) return {next, partition, frac_s};
      err =
          std::max(err, std::abs(next[n] - x[n]) / std::max(next[n], 1.e-280));
      x[n] = iter < 5 ? next[n] : .5 * (x[n] + next[n]);
    }
    if (err < 1.e-7) return {next, partition, frac_s};
  }
  // Let the calling integrator reject an unresolved local state.
  x.fill(std::numeric_limits<double>::quiet_NaN());
  return {x, partition, frac_s};
}

// k_f*K is based on total neutral H. Replace the LTE entrance probabilities
// of the excited fragment and (for H+H) its ground-state collision partner.
// Combine the threshold and shell energy before exponentiating at low T.
// mn: slots of X+ + Y- -> X + Y, dr: of XY+ + e -> X + Y (X, Y = H or D),
// heh: of HeH+ + e -> H + He (-1: none).  A D atom takes the populations of H.
// Returns the populations for weight_photo_reverses.
template <int N, class Rates, std::size_t N_mn, std::size_t N_dr>
inline AtomicFractions correct(Rates& rates, const std::array<double, N>& lnK,
                               double T, double nH, double rho, double jeans,
                               const ChemParams& p,
                               const std::array<int, N_mn>& mn,
                               const std::array<int, N_dr>& dr, int heh) {
  const auto atom =
      solve(T, nH * p.H, nH * p.electron_fraction, .5 * jeans,
            std::sqrt(3. * phys::pi / (32. * phys::G * rho)), p.h_line_photons);
  const double ground = atom.partition * atom.x[0];
  auto channel = [&](int row, int n) {
    return rates[row] * exp_or_zero(lnK[row] + energy(n) / (phys::k_B_eV * T)) *
           (atom.partition * atom.x[n - 1] / (n * n));
  };
  // Low-energy MN product shells (Stenrup et al. 2009, Fig. 5).
  for (const int row : mn)
    if (rates.want(row + N))
      rates[row + N] =
          ground * (1.1e-5 * channel(row, 1) + .025 * channel(row, 2) +
                    .974989 * channel(row, 3));
  // Vibrationally cold ion approximation, H(2) plus H(1) or He.
  for (const int row : dr)
    if (rates.want(row + N)) rates[row + N] = ground * channel(row, 2);
  if (heh >= 0 && rates.want(heh + N)) rates[heh + N] = channel(heh, 2);
  return atom;
}

// Direct radiative recombination H+ + e -> H(n, l) + photon as fractions
// f = alpha_nl / alpha_B of the case-B coefficient of row 2 (Hui & Gnedin 1997,
// ratelaw::prim::r1_Hp_rec_caseB): 2s, 2p, n = 3, 4, 5 (n >= 3 summed over l)
// at log10(T / K) = 1.0, 1.1, ..., 6.0.  Computed from the exact
// non-relativistic hydrogenic bound-free cross sections and the Milne relation
// by tools/python/gen_h_level_recombination.py.  At 10^4 K the alpha_nl agree
// with Osterbrock & Ferland (2006, Table 2.1) within 0.5 %; the sum over
// n >= 2 is 0.988-1.005 alpha_B at 10 K-10^6 K (the difference falls in f_>5).
// Halving the radial step or doubling the outer radius changes f_n by <= 3.4e-4.
inline constexpr std::array<std::array<double, 5>, 51> recombination_fractions_table{{
     {0.02639, 0.07256, 0.06831, 0.05218, 0.04222},  // 1.0
     {0.02706, 0.07439, 0.07002, 0.05349, 0.04327},  // 1.1
     {0.02775, 0.07629, 0.07181, 0.05485, 0.04437},  // 1.2
     {0.02848, 0.07829, 0.07368, 0.05627, 0.04550},  // 1.3
     {0.02924, 0.08037, 0.07564, 0.05775, 0.04669},  // 1.4
     {0.03005, 0.08256, 0.07769, 0.05930, 0.04793},  // 1.5
     {0.03089, 0.08486, 0.07984, 0.06092, 0.04922},  // 1.6
     {0.03178, 0.08728, 0.08210, 0.06262, 0.05056},  // 1.7
     {0.03272, 0.08984, 0.08448, 0.06440, 0.05197},  // 1.8
     {0.03372, 0.09254, 0.08698, 0.06627, 0.05343},  // 1.9
     {0.03477, 0.09539, 0.08963, 0.06823, 0.05495},  // 2.0
     {0.03590, 0.09842, 0.09242, 0.07028, 0.05654},  // 2.1
     {0.03710, 0.10164, 0.09538, 0.07244, 0.05818},  // 2.2
     {0.03839, 0.10506, 0.09851, 0.07470, 0.05988},  // 2.3
     {0.03977, 0.10871, 0.10182, 0.07707, 0.06163},  // 2.4
     {0.04126, 0.11260, 0.10533, 0.07953, 0.06342},  // 2.5
     {0.04287, 0.11676, 0.10904, 0.08210, 0.06524},  // 2.6
     {0.04461, 0.12120, 0.11296, 0.08475, 0.06707},  // 2.7
     {0.04650, 0.12594, 0.11709, 0.08748, 0.06889},  // 2.8
     {0.04856, 0.13100, 0.12144, 0.09026, 0.07067},  // 2.9
     {0.05080, 0.13641, 0.12600, 0.09308, 0.07239},  // 3.0
     {0.05326, 0.14217, 0.13075, 0.09590, 0.07401},  // 3.1
     {0.05595, 0.14828, 0.13567, 0.09868, 0.07549},  // 3.2
     {0.05891, 0.15475, 0.14074, 0.10139, 0.07681},  // 3.3
     {0.06218, 0.16156, 0.14591, 0.10397, 0.07792},  // 3.4
     {0.06579, 0.16868, 0.15113, 0.10638, 0.07881},  // 3.5
     {0.06977, 0.17608, 0.15635, 0.10857, 0.07944},  // 3.6
     {0.07418, 0.18367, 0.16149, 0.11051, 0.07980},  // 3.7
     {0.07905, 0.19138, 0.16649, 0.11214, 0.07988},  // 3.8
     {0.08444, 0.19910, 0.17128, 0.11344, 0.07968},  // 3.9
     {0.09039, 0.20670, 0.17578, 0.11440, 0.07922},  // 4.0
     {0.09695, 0.21403, 0.17994, 0.11501, 0.07851},  // 4.1
     {0.10414, 0.22094, 0.18370, 0.11528, 0.07759},  // 4.2
     {0.11201, 0.22726, 0.18703, 0.11521, 0.07647},  // 4.3
     {0.12057, 0.23284, 0.18990, 0.11485, 0.07520},  // 4.4
     {0.12982, 0.23755, 0.19232, 0.11422, 0.07381},  // 4.5
     {0.13975, 0.24126, 0.19429, 0.11335, 0.07233},  // 4.6
     {0.15035, 0.24390, 0.19583, 0.11230, 0.07080},  // 4.7
     {0.16155, 0.24541, 0.19698, 0.11111, 0.06925},  // 4.8
     {0.17330, 0.24579, 0.19778, 0.10981, 0.06770},  // 4.9
     {0.18552, 0.24507, 0.19828, 0.10844, 0.06617},  // 5.0
     {0.19813, 0.24331, 0.19853, 0.10704, 0.06470},  // 5.1
     {0.21101, 0.24059, 0.19857, 0.10563, 0.06328},  // 5.2
     {0.22408, 0.23703, 0.19845, 0.10425, 0.06194},  // 5.3
     {0.23721, 0.23277, 0.19822, 0.10291, 0.06067},  // 5.4
     {0.25030, 0.22791, 0.19790, 0.10163, 0.05949},  // 5.5
     {0.26326, 0.22261, 0.19753, 0.10042, 0.05839},  // 5.6
     {0.27599, 0.21699, 0.19714, 0.09929, 0.05738},  // 5.7
     {0.28840, 0.21117, 0.19673, 0.09823, 0.05645},  // 5.8
     {0.30043, 0.20525, 0.19634, 0.09726, 0.05560},  // 5.9
     {0.31200, 0.19932, 0.19596, 0.09636, 0.05483},  // 6.0
}};

// f_2s, f_2p, f_3, f_4, f_5 at T, linear in log10 T; held at the table ends.
// A T that is not finite and positive gives NaN.
inline std::array<double, 5> recombination_fractions(double T) {
  std::array<double, 5> f{};
  if (!(T > 0.) || !arche::is_finite(T)) {
    f.fill(std::numeric_limits<double>::quiet_NaN());
    return f;
  }
  const double u = std::clamp(10. * (std::log10(T) - 1.), 0., 50.);
  const int i = std::min(static_cast<int>(u), 49);
  const double w = u - i;
  for (int k = 0; k < 5; ++k)
    f[k] = (1. - w) * recombination_fractions_table[i][k] +
           w * recombination_fractions_table[i + 1][k];
  return f;
}

// Photoionization weight of the case-B reverse (row 2) for b_n = x_n / x_n^LTE
// (b[n - 1], n = 2..5) and the 2s share s of n = 2, the levels above n = 5
// taken at b_5:
//   W = b_2 (4 s f_2s + (4/3)(1 - s) f_2p) + f_3 b_3 + f_4 b_4
//       + (f_5 + f_>5) b_5,  f_>5 = 1 - (f_2s + f_2p + f_3 + f_4 + f_5).
// All b = 1 with s = 1/4 gives W = 1 (up to rounding).
inline double recombination_reverse_weight(const std::array<double, 5>& f,
                                           const Shells& b, double s) {
  const double f_top = 1. - (f[0] + f[1] + f[2] + f[3]);  // f_5 + f_>5
  return b[1] * (4. * s * f[0] + (4. / 3.) * (1. - s) * f[1]) + f[2] * b[2] +
         f[3] * b[3] + f_top * b[4];
}

// k x W for a reverse coefficient k = e1 k_f(T_f) K(T_f) of row 2 in a field
// e1 B(T_f): the populations x_n of `atom` (at the gas temperature) against
// LTE at T_f, b_n = Z(T_f) x_n e^{E_n/kT_f} / n^2, and f_n(T_f).  Summed in
// logarithms (x_n e^{E_n/kT} and k can be far below / above the double range
// where the products are finite).  k <= 0 or NaN is returned unchanged; a NaN
// population gives NaN.
inline double weigh_recombination_reverse(double k, const AtomicFractions& atom,
                                          double T_f) {
  if (!(k > 0.)) return k;
  const auto f = recombination_fractions(T_f);
  const double kT = phys::k_B_eV * T_f;
  double Z = 1.;
  for (int n = 2; n <= 5; ++n) Z += n * n * std::exp(-energy(n) / kT);
  const double lnk = std::log(k);
  auto term = [&](int n, double weight) {
    return exp_or_zero(lnk + std::log(Z * atom.x[n - 1] / (n * n)) + energy(n) / kT +
                    std::log(weight));
  };
  const double s = atom.s_fraction;
  return term(2, 4. * s * f[0] + (4. / 3.) * (1. - s) * f[1]) + term(3, f[2]) +
         term(4, f[3]) + term(5, 1. - (f[0] + f[1] + f[2] + f[3]));
}

// PhotoReverseLevels::populations: the reverse of H+ + e -> H + photon (case
// B, index `rec`) on the coefficient the reverse loop wrote, k_rev x W at the
// gas temperature (weigh_recombination_reverse).  Detailed balance per level
// in the field (1 - e^{-tau}) B(T): photoionization from H(n >= 2) with the
// actual populations.  The levels above n = 5 are taken at b_5, the same
// closure as n = 3..5 (the excitation solve has no recombination feeding).
// The reverse of H + e -> H- + photon (photodetachment) does not depend on the
// H level populations and is not changed.
template <int N, class Rates>
inline void weight_photo_reverses(Rates& rates, const AtomicFractions& atom,
                                  double T, const ChemParams& p, int rec) {
  if (p.photo_reverse_levels != PhotoReverseLevels::populations) return;
  if (rates.want(rec + N))
    rates[rec + N] = weigh_recombination_reverse(rates[rec + N], atom, T);
}

}  // namespace arche::hydrogen_excitation
