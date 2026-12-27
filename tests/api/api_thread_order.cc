// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// api_thread_order.cc — a step through the C++ facade does not depend on the
// steps taken before it on the same thread, nor on other threads.
//
// The kernel keeps per-thread memos of pure functions (the H2 formation cascade,
// the fine-structure escape solve, ...), keyed by the bits of their inputs.  This
// test steps 4 primordial and 4 metal cells, each with two parameter sets that
// differ only in model choices read inside the memoized functions (the default
// ChemParams{}, h2heat_ncr = cascade; and cascade with lowt = extrap, highv =
// scale_v, rot = jmax, xrot = zero, grain = mix), and checks that
//   [a] the reference: each (cell, parameter set) stepped alone on a new thread
//       (empty memos);
//   [b] all of them stepped on one thread, in order: each cell with the first
//       set, then with the second, so that the first evaluations of the second
//       step repeat the temperature and abundances of the first with other
//       sub-options;
//   [c] the same, in reverse order;
//   [d] the same, every cell with the first set, then every cell with the second;
//   [e] [b] on one thread and [c] on another, concurrently;
// end with the same state and rates, bit for bit (the abundances, T_K, mu, gamma,
// and Lambda_net, Lambda_chem, Lambda_cnt, Lambda_gr, Lambda_line, T_gr_K of the
// rates).
//
// Usage:  api_thread_order [primordial.h5] [metal_grain.h5]
//   (defaults to PRIM_CHEM_TABLE / METAL_CHEM_TABLE of the source tree)
// Exit status 0 on success, 1 on a failure.

#include <cstdio>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#include "api/arche_api.h"

namespace {

namespace zm = arche::zero_metal;
namespace mg = arche::metal_grain;

int g_failures = 0;
void check(bool ok, const std::string& what) {
  std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

constexpr int kCells = 4;
// n_H [cm^-3], T [K], y(H2): from atomic warm gas to dense molecular gas.
constexpr double kNH[kCells] = {1.0e2, 1.0e5, 1.0e8, 1.0e11};
constexpr double kT[kCells] = {800.0, 120.0, 60.0, 1500.0};
constexpr double kYH2[kCells] = {1.0e-4, 1.0e-3, 0.05, 0.3};
constexpr double kDt = 1.0e10;  // [s]

arche::ChemParams params(int set) {
  arche::ChemParams p{};
  p.T_rad = 2.725;
  p.T_gr_K = 20.0;
  p.Z_metal = 1.0e-3;
  if (set == 1) {
    p.h2heat_cascade.lowt = arche::H2HeatCascadeLowT::Extrap;
    p.h2heat_cascade.highv = arche::H2HeatCascadeHighV::ScaleV;
    p.h2heat_cascade.rot = arche::H2HeatCascadeRot::Jmax;
    p.h2heat_cascade.xrot = arche::H2HeatCascadeXrot::Zero;
    p.h2heat_cascade.grain = arche::H2HeatCascadeGrain::Mix;
  }
  return p;
}

struct End {
  std::vector<double> v;  // abundances, T_K, mu, gamma, then the rates
  bool ok = false;
};

void append_rates(const arche::ChemFullRates& r, End& e) {
  e.v.insert(e.v.end(), {r.Lambda_net, r.Lambda_chem, r.Lambda_cnt, r.Lambda_gr,
                         r.Lambda_line, r.T_gr_K});
  e.ok = !r.solver_failed;
}

struct Tables {
  const arche::PrimTable* prim;
  const arche::MetalTable* metal;
};

// One step of cell c (0..kCells-1 primordial, kCells..2 kCells-1 metal) with
// parameter set `set`, from a fresh cell.
End step(const Tables& t, int c, int set) {
  const arche::ChemParams p = params(set);
  arche::ChemShielding sh{};
  sh.zeta = 1.0e-17;
  End e;
  if (c < kCells) {
    arche::PrimCellPtr cell = arche::prim_cell_create_owned();
    arche::ChemStateZM& s = arche::prim_cell_state(*cell);
    for (double& y : s.y) y = 0.0;
    s.y[zm::H2] = kYH2[c];
    s.y[zm::e] = 1.0e-6;
    s.y[zm::Hp] = 1.0e-6;
    s.y[zm::H] = 1.0 - 2.0 * kYH2[c] - 1.0e-6;
    s.y[zm::He] = arche::abundance_ref::yHe;
    s.nH = kNH[c];
    s.T_K = kT[c];
    s.mu = 1.2;
    s.gamma = 5.0 / 3.0;
    const arche::ChemFullRates r = arche::chem_full_step_prim(*cell, kDt, p, sh, *t.prim);
    e.v.assign(s.y.begin(), s.y.end());
    e.v.insert(e.v.end(), {s.T_K, s.mu, s.gamma});
    append_rates(r, e);
  } else {
    const int m = c - kCells;
    arche::MetalCellPtr cell = arche::metal_cell_create_owned();
    arche::ChemStateMG& s = arche::metal_cell_state(*cell);
    for (double& y : s.y) y = 0.0;
    s.y[mg::H2] = kYH2[m];
    s.y[mg::e] = 1.0e-6;
    s.y[mg::Hp] = 1.0e-6;
    s.y[mg::H] = 1.0 - 2.0 * kYH2[m] - 1.0e-6;
    s.y[mg::He] = arche::abundance_ref::yHe;
    s.nH = kNH[m];
    s.T_K = kT[m];
    s.mu = 1.2;
    s.gamma = 5.0 / 3.0;
    const arche::ChemFullRates r = arche::chem_full_step_metal(*cell, kDt, p, sh, *t.metal);
    e.v.assign(s.y.begin(), s.y.end());
    e.v.insert(e.v.end(), {s.T_K, s.mu, s.gamma});
    append_rates(r, e);
  }
  return e;
}

constexpr int kRuns = 2 * kCells * 2;  // cells x parameter sets
int cell_of(int k) { return k / 2; }
int set_of(int k) { return k % 2; }

bool identical(const End& a, const End& b) {
  if (!a.ok || !b.ok || a.v.size() != b.v.size()) return false;
  for (std::size_t i = 0; i < a.v.size(); ++i)
    if (!same_bits(a.v[i], b.v[i])) return false;
  return true;
}

// The runs in `order` on the calling thread.
std::vector<End> sequence(const Tables& t, const std::vector<int>& order) {
  std::vector<End> out(kRuns);
  for (const int k : order) out[k] = step(t, cell_of(k), set_of(k));
  return out;
}

int count_identical(const std::vector<End>& got, const std::vector<End>& ref) {
  int n = 0;
  for (int k = 0; k < kRuns; ++k) n += identical(got[k], ref[k]) ? 1 : 0;
  return n;
}

}  // namespace

int main(int argc, char** argv) {
  const char* prim_path = argc > 1 ? argv[1] : PRIM_CHEM_TABLE;
  const char* metal_path = argc > 2 ? argv[2] : METAL_CHEM_TABLE;
  arche::PrimTablePtr prim = arche::load_prim_table_owned(prim_path);
  arche::MetalTablePtr metal = arche::load_metal_table_owned(metal_path);
  const Tables t{prim.get(), metal.get()};

  // [a] each run alone on a new thread.
  std::vector<End> ref(kRuns);
  for (int k = 0; k < kRuns; ++k) {
    std::thread th([&, k] { ref[k] = step(t, cell_of(k), set_of(k)); });
    th.join();
  }
  int ok_ref = 0, diff_sets = 0;
  for (int k = 0; k < kRuns; ++k) ok_ref += ref[k].ok ? 1 : 0;
  for (int c = 0; c < 2 * kCells; ++c)
    diff_sets += identical(ref[2 * c], ref[2 * c + 1]) ? 0 : 1;
  check(ok_ref == kRuns, "[a] every reference step completes (" + std::to_string(ok_ref) + "/" +
                             std::to_string(kRuns) + ")");
  check(diff_sets == 2 * kCells,
        "[a] the two parameter sets give different results for every cell (" +
            std::to_string(diff_sets) + "/" + std::to_string(2 * kCells) +
            "): the memoized inputs differ between them");

  std::vector<int> fwd(kRuns), rev(kRuns), by_set;
  for (int k = 0; k < kRuns; ++k) {
    fwd[k] = k;
    rev[k] = kRuns - 1 - k;
  }
  for (int s = 0; s < 2; ++s)
    for (int c = 0; c < 2 * kCells; ++c) by_set.push_back(2 * c + s);

  const std::vector<End> b = sequence(t, fwd);
  check(count_identical(b, ref) == kRuns, "[b] one thread, in order: " +
                                              std::to_string(count_identical(b, ref)) + "/" +
                                              std::to_string(kRuns) + " identical to [a]");
  const std::vector<End> c = sequence(t, rev);
  check(count_identical(c, ref) == kRuns, "[c] one thread, reverse order: " +
                                              std::to_string(count_identical(c, ref)) + "/" +
                                              std::to_string(kRuns) + " identical to [a]");
  const std::vector<End> d = sequence(t, by_set);
  check(count_identical(d, ref) == kRuns, "[d] one thread, one set after the other: " +
                                              std::to_string(count_identical(d, ref)) + "/" +
                                              std::to_string(kRuns) + " identical to [a]");
  std::vector<End> e1, e2;
  std::thread t1([&] { e1 = sequence(t, fwd); });
  std::thread t2([&] { e2 = sequence(t, rev); });
  t1.join();
  t2.join();
  const int n1 = count_identical(e1, ref), n2 = count_identical(e2, ref);
  check(n1 == kRuns && n2 == kRuns, "[e] two threads concurrently (in order / reverse): " +
                                        std::to_string(n1) + "/" + std::to_string(kRuns) +
                                        " and " + std::to_string(n2) + "/" +
                                        std::to_string(kRuns) + " identical to [a]");

  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL", g_failures,
              g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
