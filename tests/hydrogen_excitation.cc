// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#include <cmath>
#include "kinetics/rates.h"

#include "kinetics/hydrogen_excitation.h"

int main() {
  using namespace arche;
  using namespace hydrogen_excitation;
  // A Planck field at T enforces microscopic detailed balance in every line.
  // Use only neutral colliders to leave the unpumped 2s two-photon channel off.
  for (double T : {3000., 8000., 25000.}) {
    std::array<double, 10> photons;
    for (unsigned i = 0; i < lines.size(); ++i) {
      const auto& line = lines[i];
      photons[i] =
          1. / std::expm1((energy(line.upper + 1) - energy(line.lower + 1)) /
                          (phys::k_B_eV * T));
    }
    for (double column_scale : {1.e10, 1.e20}) {
      auto result = solve(T, 100., 0., column_scale, 1.e14, photons);
      for (int n = 1; n <= 5; ++n) {
        const double lte = n * n * std::exp(-energy(n) / (phys::k_B_eV * T)) /
                           result.partition;
        if (!(std::abs(result.x[n - 1] / lte - 1.) < 1.e-6)) return 1;
      }
    }
  }
  auto low = solve(6500., 100., .01, 1.e20, 1.e14, {});
  auto high = solve(6500., 1.e18, 1.e12, 1.e12, 1.e6, {});
  auto ratio = [](const AtomicFractions& atom, int n) {
    return atom.x[n - 1] * atom.partition *
           std::exp(energy(n) / (6500. * phys::k_B_eV)) / (n * n);
  };
  if (!(ratio(low, 2) < 1.e-4 && ratio(low, 3) < 1.e-8)) return 2;
  if (!(std::abs(ratio(high, 2) - 1.) < 1.e-3 &&
        std::abs(ratio(high, 3) - 1.) < 1.e-3))
    return 3;
  const auto pumped =
      solve(39., .1, .00002, 1.e19, 1.e15,
            photon_occupations(300., LwSpectrum::Blackbody, 10000.));
  if (!(pumped.x[1] > 0. && pumped.x[2] > 0.)) return 4;
  // Check all three chemical entrance weights, including the second H(1s).
  // Rate units are immaterial here. Give every pair a known equilibrium ratio.
  constexpr int N = 3;
  std::array<double, 2 * N> k{1., 1., 1.};
  DirectRates<N> sink{k};
  constexpr double T = 25000., nH = 100.;
  std::array<double, N> lnK{-3., -5., -6.};
  ChemParams p;
  p.H = 1.;
  for (unsigned i = 0; i < lines.size(); ++i)
    p.h_line_photons[i] =
        1. /
        std::expm1((energy(lines[i].upper + 1) - energy(lines[i].lower + 1)) /
                   (phys::k_B_eV * T));
  correct<N>(sink, lnK, T, nH, nH * phys::m_p, 1.e20, p, std::array{0},
             std::array{1}, 2);
  for (int i = 0; i < N; ++i)
    if (!(std::abs(k[i + N] / std::exp(lnK[i]) - 1.) < 1.e-6)) return 5;
  p.h_line_photons = {};
  correct<N>(sink, lnK, 6500., 100., 100. * phys::m_p, 2.e20, p, std::array{0},
             std::array{1}, 2);
  if (!(std::abs(k[N] / std::exp(lnK[0]) - 1.1e-5) < 1.e-7 &&
        k[N + 1] / std::exp(lnK[1]) < 1.e-4 &&
        k[N + 2] / std::exp(lnK[2]) < 1.e-4))
    return 6;
}
