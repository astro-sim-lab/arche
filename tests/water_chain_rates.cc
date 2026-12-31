// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// water_chain_rates.cc — CTest gate for ChemParams::water_chain_rate22, the UMIST
// RATE22 coefficients of H2 + O+, OH+, H2O+ (reaction numbers 348, 377, 410;
// apply_water_chain_rate22, models/metal_grain/reaction_metal.h).
//
//   [a] default — ChemParams{}.water_chain_rate22 is false.
//   [b] formulas — with the switch on, the three forward slots equal 1.35e-9,
//       1.27e-9 (T/300)^0.18 and 9.70e-10 cm^3 s^-1 written out here, bit for bit,
//       also outside the file's validity range (no clamp).
//   [c] reverses follow — k_rev / k_f of each of the three is the same with the
//       switch on and off (relative 1e-13), where both reverses are normal doubles
//       (>= DBL_MIN = 2.2e-308 cm^3 s^-1); every other slot, forward and reverse,
//       is bit-identical.  A subnormal reverse carries fewer significant digits
//       (k_rev of number 377 at 17 K is 1.7e-312 cm^3 s^-1: one unit in the last
//       place, denorm_min = 4.9e-324, is 2.9e-12 of it), so where either reverse is
//       below DBL_MIN the reverse with the switch on is compared with
//       k_rev,off (k_f,on / k_f,off) to an absolute kSubnormalUlps = 4 denorm_min.  The
//       rounding budget is (1 + r / 2) denorm_min, r = k_f,on / k_f,off (at most 1.52
//       here): 1/2 for each of k_rev,on and the product, r / 2 for k_rev,off scaled by r;
//       the relative error of exp(ln k_f + ln K), about 1e-13, is below 1e-324 at these
//       values (measured: at most 1.00 denorm_min).  The number of such pairs by how they
//       fall is asserted (3 both subnormal, 0 one normal and one subnormal, 0 one of them
//       0, 12 both 0), so a reverse that becomes 0 on one side or takes another subnormal
//       value fails.
//   [d] compact model — Nakauchi2021_Minimal keeps each of the three reactions,
//       and has the same values in its slots of the kept reactions.
//
// Needs data/metal_grain.h5; runs from the project root.
#include <algorithm>
#include <array>
#include <iterator>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <string>

#include "half_jeans_column.h"
#include "solve/chemistry.h"
#include "models/metal_grain/reactions.h"  // metal_grain::net::kMetalMinimalKeep

namespace {

using arche::ChemParams;
using arche::Nakauchi2021;
using arche::Nakauchi2021_Minimal;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool bit_eq(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

constexpr int kNM = Nakauchi2021::N_react;
constexpr std::array<int, 3> kSlots = {347, 376, 409};  // numbers 348, 377, 410

// Temperatures [K]: inside and outside the validity ranges of the file (10-41000,
// 17-263, 17-218 K).  nH [cm^-3]: the depth of the photon reverses varies over them.
constexpr std::array<double, 7> kT = {5.0, 17.0, 100.0, 218.0, 263.0, 1000.0, 5.0e4};
constexpr std::array<double, 3> kNH = {1.0e2, 1.0e8, 1.0e14};
constexpr double kMu = 1.22;

ChemParams base_params() {
  ChemParams p{};
  p.T_rad = 2.725;
  p.T_gr_K = 20.0;
  p.Z_metal = 1.0e-4;
  p.H = 0.5;
  p.H2 = 0.9;
  p.He = 8.33e-2;
  return p;
}

std::array<double, 3> formulas(double T) {
  return {1.35e-9, 1.27e-9 * std::pow(T / 300.0, 0.18), 9.70e-10};
}

// Pairs of reverses (switch off, on) with at least one of them below DBL_MIN, by how
// they fall.  The expected counts are those of the 21 (nH, T) points above (measured
// with the reverses of compute_base_rates; kT and kNH fix them).
struct SubnormalCount {
  long both_subnormal = 0;  // both in (0, DBL_MIN)
  long mixed = 0;           // one >= DBL_MIN, the other in (0, DBL_MIN)
  long one_zero = 0;        // one exactly 0, the other not
  long both_zero = 0;       // both exactly 0
};
constexpr SubnormalCount kExpectedSubnormal = {3, 0, 0, 12};
// Absolute tolerance of a subnormal reverse, in units of denorm_min (see [c] above).
constexpr double kSubnormalUlps = 4.0;

void check_full(const arche::MetalGrainTable& mt) {
  using K = std::array<double, 2 * kNM>;
  auto k0 = std::make_unique<K>();
  auto k1 = std::make_unique<K>();
  long n = 0, bad_f = 0, other = 0, n_rev = 0, changed = 0, n_sub_bad = 0;
  constexpr double kNormalMin = std::numeric_limits<double>::min();
  constexpr double kDenormMin = std::numeric_limits<double>::denorm_min();
  double worst = 0.0, worst_sub = 0.0, worst_scale = 0.0;
  SubnormalCount sub;
  for (double nH : kNH)
    for (double T : kT) {
      const double column = half_jeans_column(nH, T, kMu);
      ChemParams p = base_params();
      arche::compute_base_rates<Nakauchi2021>(nH, T, kMu, p, mt, *k0, column);
      p.water_chain_rate22 = true;
      arche::compute_base_rates<Nakauchi2021>(nH, T, kMu, p, mt, *k1, column);
      const auto f = formulas(T);
      ++n;
      for (int m = 0; m < 3; ++m) {
        const int s = kSlots[m];
        if (!bit_eq((*k1)[s], f[m])) ++bad_f;
        if (!bit_eq((*k0)[s], (*k1)[s])) ++changed;
        const double r0 = (*k0)[s + kNM], r1 = (*k1)[s + kNM];
        if (r0 >= kNormalMin && r1 >= kNormalMin) {
          ++n_rev;
          worst = std::max(worst, std::abs((r1 / (*k1)[s]) / (r0 / (*k0)[s]) - 1.0));
          continue;
        }
        const bool z0 = r0 == 0.0, z1 = r1 == 0.0;
        if (z0 && z1) {
          ++sub.both_zero;
        } else if (z0 || z1) {
          ++sub.one_zero;
        } else if (r0 < kNormalMin && r1 < kNormalMin) {
          ++sub.both_subnormal;
        } else {
          ++sub.mixed;
        }
        const double scale = (*k1)[s] / (*k0)[s];
        const double err = std::abs(r1 - r0 * scale) / kDenormMin;
        worst_scale = std::max(worst_scale, scale);
        worst_sub = std::max(worst_sub, err);
        if (!(err <= kSubnormalUlps)) {
          ++n_sub_bad;
          std::printf("      slot %d nH %.0e T %.0f: off %.17g, on %.17g, off * k_f ratio %.17g (%.1f denorm_min)\n",
                      s + 1, nH, T, r0, r1, r0 * scale, err);
        }
      }
      for (int i = 0; i < 2 * kNM; ++i) {
        const int fwd = i < kNM ? i : i - kNM;
        if (fwd == kSlots[0] || fwd == kSlots[1] || fwd == kSlots[2]) continue;
        if (!bit_eq((*k0)[i], (*k1)[i])) ++other;
      }
    }
  check(bad_f == 0, "rate22: three forward slots == the formulas bit for bit at " +
                        std::to_string(n) + " (nH, T) points");
  check(changed > 0, "the switch changes them (" + std::to_string(changed) +
                         " differing values)");
  char buf[320];
  std::snprintf(buf, sizeof buf,
                "the reverses follow: k_rev / k_f unchanged at %ld values with both reverses normal, "
                "largest relative change %.3e <= 1e-13",
                n_rev, worst);
  check(n_rev > 0 && worst <= 1.0e-13, buf);
  std::snprintf(buf, sizeof buf,
                "below DBL_MIN: %ld both subnormal, %ld one normal, %ld one 0, %ld both 0 "
                "(expected %ld, %ld, %ld, %ld)",
                sub.both_subnormal, sub.mixed, sub.one_zero, sub.both_zero, kExpectedSubnormal.both_subnormal,
                kExpectedSubnormal.mixed, kExpectedSubnormal.one_zero, kExpectedSubnormal.both_zero);
  check(sub.both_subnormal == kExpectedSubnormal.both_subnormal && sub.mixed == kExpectedSubnormal.mixed &&
            sub.one_zero == kExpectedSubnormal.one_zero && sub.both_zero == kExpectedSubnormal.both_zero,
        buf);
  std::snprintf(buf, sizeof buf,
                "below DBL_MIN: k_rev,on = k_rev,off (k_f,on / k_f,off) within %.0f denorm_min, "
                "largest %.2f denorm_min (largest k_f ratio %.3f), %ld outside",
                kSubnormalUlps, worst_sub, worst_scale, n_sub_bad);
  check(n_sub_bad == 0, buf);
  check(other == 0, "every other slot bit-identical (" + std::to_string(other) +
                        " differing values)");
}

void check_minimal(const arche::MetalGrainTable& mt) {
  constexpr int Nc = Nakauchi2021_Minimal::N_react;
  const auto mn = std::make_unique<arche::metal_grain_minimal::MinimalTable>(
      arche::make_metal_minimal_table(mt));
  using KF = std::array<double, 2 * kNM>;
  using KC = std::array<double, 2 * Nc>;
  auto kf = std::make_unique<KF>();
  auto kc = std::make_unique<KC>();
  long diff = 0, kept = 0;
  for (double nH : kNH)
    for (double T : kT) {
      const double column = half_jeans_column(nH, T, kMu);
      ChemParams p = base_params();
      p.water_chain_rate22 = true;
      arche::compute_base_rates<Nakauchi2021>(nH, T, kMu, p, mt, *kf, column);
      arche::compute_base_rates<Nakauchi2021_Minimal>(nH, T, kMu, p, *mn, *kc, column);
      int s = 0;
      for (int full_num : arche::metal_grain::net::kMetalMinimalKeep) {
        for (int slot : kSlots)
          if (full_num - 1 == slot) ++kept;
        // Number 23, 2H + grain -> H2: the compact model carries it because it has no
        // grain-surface chemistry; the full model forms H2 through that chemistry and
        // holds this forward slot at 0.
        if (full_num != 23 && !bit_eq((*kc)[s], (*kf)[full_num - 1])) ++diff;
        if (!bit_eq((*kc)[s + Nc], (*kf)[full_num - 1 + kNM])) ++diff;
        ++s;
      }
    }
  for (int slot : kSlots) {
    const bool in_keep =
        std::find(std::begin(arche::metal_grain::net::kMetalMinimalKeep),
                  std::end(arche::metal_grain::net::kMetalMinimalKeep),
                  slot + 1) != std::end(arche::metal_grain::net::kMetalMinimalKeep);
    check(in_keep, "Nakauchi2021_Minimal keeps reaction number " + std::to_string(slot + 1));
  }
  const long n_pts = static_cast<long>(kNH.size() * kT.size());
  check(kept == 3 * n_pts, "Nakauchi2021_Minimal keeps " + std::to_string(kept) +
                               " values of the three reactions (expected " +
                               std::to_string(3 * n_pts) + ")");
  check(diff == 0, "Nakauchi2021_Minimal gathers the full model's coefficients with "
                   "rate22 (" + std::to_string(diff) + " differing)");
}

}  // namespace

int main() {
  const std::string h5 = "data/metal_grain.h5";
  try {
    std::printf("[a] default\n");
    check(!ChemParams{}.water_chain_rate22, "ChemParams{}.water_chain_rate22 == false");
    const auto mt = std::make_unique<arche::MetalGrainTable>(
        arche::make_metal_grain_table(h5));
    std::printf("[b][c] rate22 through compute_base_rates\n");
    check_full(*mt);
    std::printf("[d] compact model\n");
    check_minimal(*mt);
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
