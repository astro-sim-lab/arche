// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// h2heat_cascade_option.cc — CTest gate for h2heat_ncr = cascade and its
// sub-options ChemParams::h2heat_cascade (cooling/h2_formation_cascade.h).
//
//   [a] defaults and enumerators — ChemParams{}.h2heat_cascade is the
//       reference set; Cascade is a valid H2HeatNcr; a cast value is not.
//   [b] names — every sub-option name round-trips, parsing is
//       case-insensitive, unknown names and malformed weights are rejected
//       with the output unchanged.
//   [c] run-time rejection — read_h2heat_cascade_env (apps/common) rejects
//       unknown names, sub-options without cascade, weights without mix, mix
//       without weights and a grain sub-option for a model without grains;
//       chem_full_step throws std::invalid_argument for invalid sub-options
//       under cascade.
//   [d] HDF5 — write_h2heat_cascade_attr writes the attribute
//       h2heat_cascade (sub-options and the sha256 of the tables) only for
//       cascade; the h2heat_ncr description of cascade names its sources.
//   [e] Python reference — q_c and f_c of 82 points (T 5-8000 K, nH 1-1e12.9
//       cm^-3, every sub-option; 16 of them with lowt = extrap, 12 below
//       100 K) equal the values of an independent Python implementation of
//       the same model (table_eval: the same tables and interpolation; not
//       distributed) written here as literals: relative 1e-10 for values
//       >= 1e-8, absolute 1e-14 below.  Rebuild them when the tables change.
//   [f] limits — at n(H), n(H2) <= 1 cm^-3, f <= 1e-3 and d ln f/d ln n =
//       1 +- 0.01; at n(H) + n(H2) >= 10^12.9 cm^-3, 1 - f <= 1e-3 and
//       d ln(1 - f)/d ln n = -1 +- 0.01 (raw f, before clipping); the
//       three-body column (all in v = 14) is the exception at low density and
//       its clipped cases are counted.  xrot = one is excluded at low density
//       (f -> Rot/E_dep, not 0, by construction) and its f is reported.
//   [g] reduction — the solver with the levels {0, 2} (A = 1e-6 s^-1, <h nu>
//       = eps_2, K = n(H) L_eff + n(H2) gamma_10^H2, no excitation) gives the
//       lique2015 f = 1/(1 + n_cr/nH) within 1e-10.
//   [h] energy — |Gamma + Rot + P - E_dep| / E_dep <= 1e-12 and |sum dn| <=
//       1e-12 max|dn| before clipping, 0 <= f <= 1 after, on a grid of T, nH,
//       composition and every sub-option.
//   [i] mix and edges — the mix heat equals the weighted heats of the three
//       grain distributions (relative 1e-14); y(H) = y(H2) = 0 gives f = 0;
//       T = 1, 5, 1e4, 1e8 K give finite outputs; a non-finite input (NaN
//       T, NaN nH, infinite y) gives every f and q = 0; the LU of a matrix
//       with a zero row or a zero pivot reports failure and the solver
//       returns false.
//   [j] wiring — compute_chemistry_cooling with one formation channel on
//       returns -Lambda_chem equal to rate x q_c of the function (relative
//       1e-13), for the H-, H2+ and three-body channels (Nakauchi2019) and
//       the grain channel (Nakauchi2021, and Nakauchi2021_Minimal, whose
//       grain H2 formation rate is the steady state of grain_h2_hd with D:
//       y(D) = y(H) and k(HD) = 2 k(H2) make it 0.4 k(H2) y(H) nH).  This
//       checks the wiring (rates, signs, channel mapping), not the numbers:
//       the expected value comes from the function under test; [e] and
//       [f]-[h] check the numbers.
//   [k] lowt — extrap equals fix bit for bit at T >= 100 K (the Lique data
//       range) and differs below; at T = 10, 30, 50, 99 K the downward H-H2
//       rates K[v][w] (n(H2) = 0) of extrap are those of fix times
//       exp(slope x (log10 T - 2)), with the slope of each pair from the
//       100 K and 200 K table rows (relative 1e-12), for rot = lte and jmax
//       and v >= 4 through copy_v3.
//   [l] memo — h2_formation_heat_cascade answers repeated steady states from a
//       per-thread memo; every output equals that of the same call solved
//       without it (the `cols` form), bit for bit, for 96 points x 11
//       sub-option sets (each input of the memo key and each option applied
//       after the solve changed alone) called point by point (consecutive
//       calls differ in the sub-options alone, or in y_e, y_H+, y_He alone,
//       which change x_rot and not the steady state), set by set, in reverse,
//       and each twice in a row.
//
// Needs data/primordial.h5 for [c]; runs from the project root.  No external
// data otherwise.

#include <hdf5.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "collapse_driver.h"  // read_h2heat_cascade_env, write_h2heat_cascade_attr
#include "cooling/h2_formation_cascade.h"
#include "models/rate_kernel.h"  // grain_h2_hd
#include "solve/chemistry.h"

namespace {

using arche::ChemParams;
using arche::H2FormationHeat;
using arche::H2HeatCascade;
using arche::H2HeatNcr;
using S = arche::H2HeatCascadeSplit;
using G = arche::H2HeatCascadeGrain;
using H = arche::H2HeatCascadeHighV;
using R = arche::H2HeatCascadeRot;
using X = arche::H2HeatCascadeXrot;
using L = arche::H2HeatCascadeLowT;
namespace hc = arche::h2cascade;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

double rel_diff(double a, double b) {
  return std::abs(a - b) / std::abs(b);
}

// Difference measure of [e]: relative for |b| >= 1e-8, absolute below.
bool close_ref(double a, double b) {
  if (std::abs(b) >= 1.0e-8) return rel_diff(a, b) <= 1.0e-10;
  return std::abs(a - b) <= 1.0e-14;
}

void check_defaults() {
  const H2HeatCascade d = ChemParams{}.h2heat_cascade;
  check(d.split == S::Nascent && d.grain == G::Silicate &&
            d.highv == H::CopyV3 && d.rot == R::Lte && d.xrot == X::Cooling &&
            d.grain_weights[0] == 0.5 && d.grain_weights[1] == 0.0 &&
            d.grain_weights[2] == 0.5 && d.lowt == L::Fix,
        "ChemParams{}.h2heat_cascade = nascent, silicate, copy_v3, lte, "
        "cooling, weights (0.5, 0, 0.5), fix");
  check(static_cast<int>(H2HeatNcr::Cascade) == 4 &&
            arche::h2heat_ncr_valid(H2HeatNcr::Cascade) &&
            std::string(arche::h2heat_ncr_name(H2HeatNcr::Cascade)) ==
                "cascade",
        "Cascade = 4 is a valid H2HeatNcr named cascade");
  check(!arche::h2heat_ncr_valid(static_cast<H2HeatNcr>(7)) &&
            std::isnan(arche::h2_formation_heating_ncr(
                100.0, 0.95, 0.02, H2HeatNcr::Cascade)),
        "a cast value 7 stays invalid; h2_formation_heating_ncr(cascade) is "
        "NaN (no single n_cr)");
}

template <class E, int NE>
bool round_trip() {
  bool ok = true;
  for (int k = 0; k < NE; ++k) {
    const E e = static_cast<E>(k);
    E r = static_cast<E>((k + 1) % NE);
    ok = ok && arche::parse_h2heat_cascade(arche::h2heat_cascade_name(e), r) &&
         r == e;
  }
  return ok;
}

void check_names() {
  check(round_trip<S, 3>() && round_trip<G, 4>() && round_trip<H, 2>() &&
            round_trip<R, 2>() && round_trip<X, 3>() && round_trip<L, 2>(),
        "name -> parse round trip for every sub-option value");
  S s = S::Present;
  H h = H::CopyV3;
  X x = X::Cooling;
  L l = L::Fix;
  check(arche::parse_h2heat_cascade("NASCENT_XROT", s) && s == S::NascentXrot &&
            arche::parse_h2heat_cascade("Scale_V", h) && h == H::ScaleV &&
            arche::parse_h2heat_cascade("ONE", x) && x == X::One &&
            arche::parse_h2heat_cascade("Extrap", l) && l == L::Extrap,
        "parsing is case-insensitive");
  G g = G::Icy;
  bool rej = true;
  for (const char* bad : {"", "silicate ", "sil", "mixed", "0", "carbon"})
    rej = rej && !arche::parse_h2heat_cascade(bad, g);
  check(rej && g == G::Icy, "unknown names rejected, output unchanged");
  std::array<double, 3> w = {9.0, 9.0, 9.0};
  const bool good =
      arche::parse_h2heat_cascade_weights("silicate:0.5,carbonaceous:0.5", w) &&
      w[0] == 0.5 && w[1] == 0.0 && w[2] == 0.5 &&
      arche::parse_h2heat_cascade_weights("ICY:1", w) && w[1] == 1.0 &&
      w[0] == 0.0 &&
      arche::parse_h2heat_cascade_weights(
          "silicate:0.2,icy:0.3,carbonaceous:0.5000000000005", w);
  check(good, "weights accepted: silicate:0.5,carbonaceous:0.5; ICY:1; sum "
              "off by 5e-13");
  w = {9.0, 9.0, 9.0};
  bool wrej = true;
  for (const char* bad :
       {"", "silicate:0.5", "silicate:0.5,carbonaceous:0.4",
        "silicate:-0.5,carbonaceous:1.5", "silicate:0.5,silicate:0.5",
        "graphite:1", "silicate:0.5,", "silicate:abc", "silicate:1x",
        "silicate:0.5,carbonaceous:0.500000000002", "silicate:nan",
        "silicate"})
    wrej = wrej && !arche::parse_h2heat_cascade_weights(bad, w);
  check(wrej && w[0] == 9.0,
        "malformed weights rejected (sum, negative, duplicate, unknown name, "
        "trailing comma, non-numeric, sum off by 2e-12, NaN), output "
        "unchanged");
}

// Set or clear the seven sub-option variables of `pre`.
void set_env(const char* pre, const char* split, const char* grain,
             const char* weights, const char* xrot,
             const char* lowt = nullptr) {
  auto put = [&](const char* key, const char* val) {
    const std::string var = std::string(pre) + "_H2HEAT_CASCADE_" + key;
    if (val)
      setenv(var.c_str(), val, 1);
    else
      unsetenv(var.c_str());
  };
  put("SPLIT", split);
  put("GRAIN", grain);
  put("GRAIN_WEIGHTS", weights);
  put("HIGHV", nullptr);
  put("ROT", nullptr);
  put("XROT", xrot);
  put("LOWT", lowt);
}

void check_runtime_rejection() {
  using collapse_driver::read_h2heat_cascade_env;
  H2HeatCascade o;
  set_env("METAL", "present", "mix", "silicate:0.25,carbonaceous:0.75",
          "zero", "EXTRAP");
  bool ok = read_h2heat_cascade_env("METAL", H2HeatNcr::Cascade, true, o) &&
            o.split == S::Present && o.grain == G::Mix &&
            o.grain_weights[2] == 0.75 && o.xrot == X::Zero &&
            o.lowt == L::Extrap;
  check(ok, "METAL_* sub-options read under cascade");
  struct Case {
    const char* split;
    const char* grain;
    const char* weights;
    const char* xrot;
    const char* lowt;
    H2HeatNcr ncr;
    bool has_grain;
    const char* what;
  };
  const Case bad[] = {
      {"half", nullptr, nullptr, nullptr, nullptr, H2HeatNcr::Cascade, true,
       "unknown split"},
      {"present", nullptr, nullptr, nullptr, nullptr, H2HeatNcr::Lique2015,
       true, "split without cascade"},
      {nullptr, nullptr, nullptr, "one", nullptr, H2HeatNcr::Omukai2000, true,
       "xrot without cascade"},
      {nullptr, nullptr, nullptr, nullptr, "extrap", H2HeatNcr::Lique2015Extrap,
       true, "lowt without cascade"},
      {nullptr, nullptr, nullptr, nullptr, "hold", H2HeatNcr::Cascade, true,
       "unknown lowt"},
      {nullptr, "icy", "icy:1", nullptr, nullptr, H2HeatNcr::Cascade, true,
       "weights without mix"},
      {nullptr, "mix", nullptr, nullptr, nullptr, H2HeatNcr::Cascade, true,
       "mix without weights"},
      {nullptr, "mix", "silicate:0.5", nullptr, nullptr, H2HeatNcr::Cascade,
       true, "weights not summing to 1"},
      {nullptr, "icy", nullptr, nullptr, nullptr, H2HeatNcr::Cascade, false,
       "grain for a model without grains"},
  };
  bool all = true;
  for (const Case& c : bad) {
    set_env("PRIM", c.split, c.grain, c.weights, c.xrot, c.lowt);
    H2HeatCascade p;
    const bool r = read_h2heat_cascade_env("PRIM", c.ncr, c.has_grain, p);
    if (r) std::printf("      accepted unexpectedly: %s\n", c.what);
    all = all && !r;
  }
  set_env("PRIM", "nascent", nullptr, nullptr, "cooling", "fix");
  H2HeatCascade p;
  const bool dflt =
      read_h2heat_cascade_env("PRIM", H2HeatNcr::Omukai2000, false, p);
  set_env("PRIM", nullptr, nullptr, nullptr, nullptr);
  set_env("METAL", nullptr, nullptr, nullptr, nullptr);
  check(all, "9 invalid settings rejected (unknown names, sub-options without "
             "cascade, weights/mix mismatch, bad sum, grain without grains)");
  check(dflt, "default values written explicitly are accepted without "
              "cascade");

  using Model = arche::Nakauchi2019;
  const auto tbl = std::make_unique<arche::ZeroMetalTable>(
      arche::make_zero_metal_table("data/primordial.h5"));
  arche::ChemCell<Model> cell{};
  cell.state.nH = 1.0e8;
  cell.state.T_K = 100.0;
  cell.state.mu = 1.22;
  cell.state.y[Model::Sp::H] = 0.95;
  cell.state.y[Model::Sp::H2] = 0.02;
  cell.state.y[Model::Sp::He] = 8.33e-2;
  ChemParams pr{};
  pr.T_rad = 2.725;
  pr.h2heat_ncr = H2HeatNcr::Cascade;
  pr.h2heat_cascade.xrot = static_cast<X>(5);
  arche::ChemShielding sh{};
  bool t1 = false, t2 = false, t3 = false;
  try {
    (void)arche::chem_full_step<Model>(cell, 1.0e6, pr, sh, *tbl);
  } catch (const std::invalid_argument&) {
    t1 = true;
  }
  pr.h2heat_cascade = H2HeatCascade{};
  pr.h2heat_cascade.grain = G::Mix;
  pr.h2heat_cascade.grain_weights = {0.5, 0.5, 0.5};
  try {
    (void)arche::chem_full_step<Model>(cell, 1.0e6, pr, sh, *tbl);
  } catch (const std::invalid_argument&) {
    t2 = true;
  }
  pr.h2heat_cascade = H2HeatCascade{};
  // Ionised a little: a cell with no charged species at all is refused at zeta = 0.
  cell.state.y[Model::Sp::H] -= 1.0e-4;
  cell.state.y[Model::Sp::Hp] = 1.0e-4;
  cell.state.y[Model::Sp::e] = 1.0e-4;
  try {
    t3 = !arche::chem_full_step<Model>(cell, 1.0e6, pr, sh, *tbl).solver_failed;
  } catch (const std::exception&) {
  }
  check(t1 && t2, "chem_full_step throws std::invalid_argument for "
                  "a cast sub-option and for weights summing to 1.5");
  check(t3, "chem_full_step runs with h2heat_ncr = cascade and the reference "
            "sub-options");
}

std::string read_str_attr(hid_t fid, const char* name) {
  if (H5Aexists(fid, name) <= 0) return "";
  const hid_t a = H5Aopen(fid, name, H5P_DEFAULT);
  const hid_t t = H5Aget_type(a);
  const std::size_t n = H5Tget_size(t);
  std::string s(n, '\0');
  const hid_t mt = H5Tcopy(H5T_C_S1);
  H5Tset_size(mt, n);
  H5Aread(a, mt, s.data());
  H5Tclose(mt);
  H5Tclose(t);
  H5Aclose(a);
  return std::string(s.c_str());
}

void check_hdf5() {
  const std::string path = "tmp_h2heat_cascade_attr.h5";
  const hid_t fid =
      H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  H2HeatCascade o;
  o.grain = G::Mix;
  o.grain_weights = {0.25, 0.0, 0.75};
  const bool w1 =
      collapse_driver::write_h2heat_cascade_attr(fid, H2HeatNcr::Lique2015, o);
  const bool none = H5Aexists(fid, "h2heat_cascade") == 0;
  const bool w2 =
      collapse_driver::write_h2heat_cascade_attr(fid, H2HeatNcr::Cascade, o);
  const std::string s = read_str_attr(fid, "h2heat_cascade");
  H5Fclose(fid);
  std::remove(path.c_str());
  const std::string want =
      "split=nascent; grain=mix; weights=silicate:0.25,icy:0,carbonaceous:"
      "0.75; highv=copy_v3; rot=lte; xrot=cooling; lowt=fix; tables=" +
      std::string(hc::kTablesSha256);
  check(w1 && none && w2 && s == want,
        "attribute h2heat_cascade written only for cascade: '" + s + "'");
  const std::string d = arche::h2heat_ncr_description(H2HeatNcr::Cascade);
  check(d.find("Roueff") != std::string::npos &&
            d.find("Lique 2015") != std::string::npos &&
            d.find("Takahashi & Uehara 2001") != std::string::npos &&
            d.find("Launay") != std::string::npos &&
            d.find("Hollenbach & McKee 1979") != std::string::npos,
        "h2heat_ncr description of cascade names its sources");
}

struct Lit {
  double T, nH, ya, ym, ye, yHp, yHe;
  H2HeatCascade o;
  std::array<double, 4> q;  // grain, H-, H2+, three-body [eV]
  std::array<double, 4> f;
};

// Written by the Python implementation of the model (table_eval on the
// tables of the header), seed 20261011.
const Lit kLit[] = {
// BEGIN Python literals
    {5.0, 305082.9811034519, 0.023132660307512154, 0.4884336698462439, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.9015224915979907, 1.139209235336745, 0.48654486698739785, 0.27771612746378915}, {0.06831026535654482, 0.06901307823151343, 0.08034829976797053, 0.05800546006077818}},
    {10.0, 13668.44385840366, 0.7257788899322877, 0.13711055503385616, 1e-06, 1e-07, 0.0833, {S::Present, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.4884814678375292, 0.24516081068295456, 0.14753664389743926, 0.26248033295402207}, {0.06868606377084029, 0.0694506545844064, 0.08062111688384659, 0.058589360034379916}},
    {37.0, 498116.1134662791, 0.12616873307321919, 0.4369156334633904, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {1.6850067811390126, 1.564162296288219, 0.5816520347175508, 0.5192696320259079}, {0.1269782750623895, 0.13040980940350574, 0.14583997734260654, 0.1123292111312313}},
    {100.0, 1236176505970.4954, 0.817833600691323, 0.09108319965433848, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Icy, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.279990803530845, 3.7242309113249137, 1.8299948948830778, 4.479990771598943}, {0.9999975476082255, 0.9999971179773192, 0.9999965044577239, 0.9999979295768648}},
    {150.0, 630266604.7227385, 0.6445294514460818, 0.17773527427695912, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Carbonaceous, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.7333286914816757, 3.710854880332566, 1.8215765687532373, 4.46602895985911}, {0.9893813321539339, 0.995312157277105, 0.9942318347824048, 0.9968640793291468}},
    {333.0, 5.407927061450871, 0.6704499814205742, 0.1647750092897129, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::Cooling, {0.2, 0.3, 0.5}}, {0.8843938228441476, 0.8141432893493956, 0.36948035063067686, 0.03865631929912974}, {0.00040437525857798157, 0.00038895513278603734, 0.00044403395921032584, 0.0002974344151878349}},
    {1000.0, 213146876606.85333, 0.7716876809297429, 0.11415615953512853, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.031999369554799, 3.7242384635326973, 1.8299996752762997, 4.479999291186153}, {0.9999998123674996, 0.9999997911412739, 0.9999997776210743, 0.9999998382821614}},
    {2500.0, 398960.80010745727, 0.7206999171820986, 0.1396500414089507, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}}, {3.8572014876204626, 3.5932837085658678, 1.787466869710779, 4.159578623517952}, {0.9479766332203756, 0.9574955179083303, 0.9698139487787728, 0.9235514267836652}},
    {5000.0, 292485366.43255866, 0.7863159344637541, 0.10684203276812293, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Zero, {0.5, 0.0, 0.5}}, {4.031871160390065, 3.724141023919625, 1.8299756779767313, 4.4798032916879595}, {0.9999616548779956, 0.9999687687139694, 0.9999797934828124, 0.9999472955614033}},
    {8000.0, 2613.8163609623343, 0.20545956344041683, 0.3972702182797916, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::One, {0.5, 0.0, 0.5}}, {0.8359021429138194, 0.7870803694134173, 0.5188950496115029, 0.514414215579929}, {0.04878039967673194, 0.06459506652985005, 0.08758856044995579, 0.0}},
    {5.0, 1678774211.5396547, 0.675453784208452, 0.16227310789577398, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Icy, H::ScaleV, R::Jmax, X::One, {0.5, 0.0, 0.5}}, {4.275244742091595, 3.7203648664410833, 1.8280842757751254, 4.473112045550819}, {0.9984758788755113, 0.9985214932909867, 0.9986886059703156, 0.9984559787774253}},
    {10.0, 65.39416791642505, 0.9249291450944136, 0.0375354274527932, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.6770489140779972, 0.9517938281565115, 0.371760418825847, 0.024602636979613415}, {0.0015026529994038999, 0.0015162589100306116, 0.0017735038421468616, 0.0012669023495042}},
    {37.0, 32.7817564170071, 0.4825886371399436, 0.2587056814300282, 1e-06, 1e-07, 0.0833, {S::Present, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.2192147345825076, 0.016529743720832112, 0.009943315553046745, 0.017174023566616133}, {0.0045749368053589505, 0.004682646946411364, 0.0054335057666922105, 0.003833487403262529}},
    {100.0, 547474.0129218989, 0.9581463004620684, 0.020926849768965805, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.383638958868171, 2.2938483005155703, 0.9590176737550429, 1.664091314192064}, {0.3869962792167467, 0.39269571676891973, 0.40362667703125665, 0.36824131797047244}},
    {150.0, 1385915262.800669, 0.3782850967220299, 0.31085745163898504, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Icy, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.2689119375444164, 3.713947506318578, 1.8235267016188776, 4.469237710726498}, {0.9970431833451776, 0.9963953549312343, 0.9955672393504186, 0.9975843111852709}},
    {333.0, 306391277.6542743, 0.1690555886791909, 0.41547220566040455, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Carbonaceous, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.7177953059598936, 3.696118505575076, 1.8133527164777823, 4.450987280808475}, {0.9794874560254099, 0.9903406456560431, 0.9886068690272399, 0.9934695236515242}},
    {1000.0, 3147722825039.6343, 0.601477538089902, 0.199261230955049, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::Cooling, {0.2, 0.3, 0.5}}, {3.4653999386350463, 3.724239027337801, 1.8299999718605304, 4.47999988494899}, {0.9999999750635177, 0.9999999791896055, 0.9999999807293862, 0.9999999737507939}},
    {2500.0, 48610047.19270016, 0.9620944616649911, 0.018952769167504435, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.031330246788793, 3.723630839794465, 1.8297390474808082, 4.479139017971366}, {0.9998006686871406, 0.9998025789523088, 0.9998145730819431, 0.9997944957190865}},
    {5000.0, 27322651.92210196, 0.7787379711187197, 0.11063101444064016, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}}, {4.030351545899289, 3.7229948410833655, 1.8296924391260594, 4.4773080316821225}, {0.9995093886605025, 0.9996037407458589, 0.9997444950951674, 0.9992787483662713}},
    {8000.0, 355399373.0205458, 0.428316611460273, 0.2858416942698635, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Zero, {0.5, 0.0, 0.5}}, {4.031806896254024, 3.724092307320551, 1.829963629640596, 4.4797047536197745}, {0.999942528647031, 0.9999532538060414, 0.9999697839047648, 0.9999208941259065}},
    {193.93816261601748, 253260495049.43668, 0.7038803930263205, 0.14805980348683973, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::One, {0.5, 0.0, 0.5}}, {4.03197277197982, 3.7242130631182344, 1.829983583607705, 4.47997464642151}, {0.9999918964225656, 0.9999909285995117, 0.9999887604375556, 0.9999943062466363}},
    {1772.0643326147238, 3333.338453795551, 0.019378660691177663, 0.49031066965441117, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Icy, H::ScaleV, R::Jmax, X::One, {0.5, 0.0, 0.5}}, {1.1603325819604855, 1.794753605954972, 0.3676045084906312, 0.16596274821519152}, {0.0001065967822068321, 0.0, 0.0, 0.0}},
    {1730.125714391563, 730147175.3832912, 0.7937038874322916, 0.1031480562838542, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.03188333389147, 3.72414578575209, 1.8299642643026783, 4.4797907276576066}, {0.9999652779438897, 0.9999693678432858, 0.9999752613993727, 0.999951335245247}},
    {10.285970798405906, 4627.266632658419, 0.6861063478854453, 0.15694682605727733, 1e-06, 1e-07, 0.0833, {S::Present, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.437104017205786, 0.20117601058056075, 0.12179843383769519, 0.21367541612320676}, {0.05645333742994905, 0.05699037126928067, 0.06655652122278426, 0.04769540538464436}},
    {1018.2880951687524, 108540336.9037348, 0.7906199224420956, 0.10469003877895222, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.030740620297828, 3.723321203148087, 1.8293990050485733, 4.477515220519785}, {0.9995406587643235, 0.9995537812538052, 0.9995883847233618, 0.9994328490617618}},
    {669.0573215895995, 2831494.848139321, 0.8746045126691605, 0.06269774366541975, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Icy, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.1661195891601475, 3.630523951865732, 1.7828824816458335, 4.336183945746073}, {0.9696318904427059, 0.9683525263858603, 0.9677566303765129, 0.9674168104929491}},
    {22.772067868837837, 3262.6976476448212, 0.31227528020233386, 0.34386235989883307, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Carbonaceous, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {1.2879584727832798, 1.0922633056040576, 0.4659068111637783, 0.22879796675756084}, {0.06876335846068785, 0.057028988581324866, 0.06629985870606674, 0.04724207717372223}},
    {2355.4945276498743, 175781.05426135278, 0.5366544421950287, 0.23167277890248567, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::Cooling, {0.2, 0.3, 0.5}}, {3.1297394186290854, 3.3695908425769607, 1.702170629627464, 3.716129483572037}, {0.8769178878689241, 0.8846698842231963, 0.910069464737077, 0.818903796376313}},
    {15.012192556909492, 2536215.140549581, 0.6244011612904192, 0.1877994193547904, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.8748250835681652, 2.7638760067607224, 1.2199806228081154, 3.239140600191957}, {0.6556027034429063, 0.6548135315941709, 0.5824179766768749, 0.7218769269689645}},
    {1389.812832641157, 17.240993980415965, 0.5990494366418332, 0.2004752816790834, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}}, {0.6735083461958608, 0.6993526899395284, 0.3689399784849379, 0.13166683422474046}, {0.00044891255829186964, 0.0005073227241061285, 0.0006265469702517614, 0.00030319266115378795}},
    {11.183577609712678, 1390075505927.633, 0.7867935322467229, 0.10660323387663856, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Zero, {0.5, 0.0, 0.5}}, {4.031991019826997, 3.7242317198270776, 1.8299949169836776, 4.47999096476142}, {0.9999973273294631, 0.9999973470350172, 0.9999965204616424, 0.9999979747041646}},
    {1207.7029607395664, 65.01419441827812, 0.20654309738266408, 0.39672845130866796, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::One, {0.5, 0.0, 0.5}}, {0.6917241798624765, 0.726577317220962, 0.3776653467372531, 0.11426706242573914}, {0.00587029162573704, 0.005570290438530986, 0.006467419755197399, 0.0}},
    {29.934209257478305, 216.06297108252878, 0.18223105755369307, 0.40888447122315347, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Icy, H::ScaleV, R::Jmax, X::One, {0.5, 0.0, 0.5}}, {1.337542533722174, 1.3761695806599654, 0.47169050486841974, 0.24021315552379682}, {0.05690465824428656, 0.060714864458730415, 0.07042580023110184, 0.049836887469592736}},
    {10.797708972203868, 1907.108754425237, 0.972179768946726, 0.013910115526637012, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.7218433419319407, 0.9883432437665661, 0.39466080036186607, 0.07518943422474539}, {0.01483432795593472, 0.01500365818264572, 0.01744991589660486, 0.012628645304861236}},
    {23.323600204579375, 112520.05242633355, 0.6257043542997014, 0.1871478228501493, 1e-06, 1e-07, 0.0833, {S::Present, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.767875021394876, 0.48818862883656167, 0.28257214181881085, 0.5374950904808821}, {0.1352083384273514, 0.13829706199336025, 0.15441100645836658, 0.11997658269662545}},
    {1838.7434545311764, 243140298.76414102, 0.44452355431845103, 0.2777382228407745, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.031507830569901, 3.723904910588232, 1.829826769235398, 4.478944131417842}, {0.9998263101028225, 0.9998484971800944, 0.9998797364289692, 0.9997536313539229}},
    {748.2159468192694, 58499735.83786886, 0.7454440673919975, 0.12727796630400123, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Icy, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.27436764316198, 3.719689043958088, 1.8277660858831724, 4.472720120580054}, {0.998498038176528, 0.9984685470994479, 0.9984712182801556, 0.9983479160870804}},
    {594.1491115334908, 128103607226.55968, 0.783483140692594, 0.10825842965370303, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Carbonaceous, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.7499970110437686, 3.7242358481497675, 1.8299982983946002, 4.4799954585607376}, {0.9999980962062222, 0.9999989017830582, 0.99999883556447, 0.9999989725682582}},
    {94.13307983652001, 13963.063843615668, 0.4657802635013054, 0.2671098682493473, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::Cooling, {0.2, 0.3, 0.5}}, {1.0410908748534733, 1.0632946065023026, 0.4719986330466298, 0.2503789145672479}, {0.06334046536997662, 0.06131451757819057, 0.07020732774738972, 0.05112756863670325}},
    {17.010483796410814, 557712.3207375107, 0.07376350867152492, 0.46311824566423754, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {1.093313661627283, 1.290922380939373, 0.5485512831947267, 0.6231131207178835}, {0.12539097072240563, 0.1260701158944833, 0.12280439623503697, 0.13555412459295765}},
    {1101.3384268839588, 275554.16954687156, 0.8400079099676803, 0.07999604501615987, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}}, {3.5764613429398544, 3.381183817081938, 1.7051618568819087, 3.653102196298398}, {0.8644230187320994, 0.8858968066083216, 0.9144659399017647, 0.8109128281628288}},
    {290.8422483867213, 18774903.406981867, 0.6072574981384382, 0.1963712509307809, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Zero, {0.5, 0.0, 0.5}}, {3.8664673247356403, 3.561818020884617, 1.732588578921494, 4.313623982070034}, {0.9507343228379881, 0.9440006829402708, 0.9333287900091392, 0.9625786034099143}},
    {22.797789195551957, 4060205415.746001, 0.8712309267321748, 0.06438453663391258, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::One, {0.5, 0.0, 0.5}}, {4.029438850795243, 3.7220901774257866, 1.8285574674501341, 4.477395395391377}, {0.9992377532128699, 0.9992301071605086, 0.9990126098433827, 0.9994162693181928}},
    {42.00924165532141, 41967.22652804049, 0.5971631279370927, 0.20141843603145365, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Icy, H::ScaleV, R::Jmax, X::One, {0.5, 0.0, 0.5}}, {1.373202034287083, 1.4308053020444151, 0.49038677558012733, 0.300510461978563}, {0.06833398534842401, 0.07273111555493642, 0.08346307195697981, 0.06322736671169678}},
    {484.95718360396035, 295149014740.8286, 0.335223358159657, 0.3323883209201715, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.031994385303018, 3.7242336756178656, 1.8299970042639042, 4.479993289404031}, {0.9999983289592315, 0.9999981561350586, 0.9999979499294179, 0.9999984851033946}},
    {89.69664271844609, 1227.4546096465162, 0.7945042526909853, 0.10274787365450733, 1e-06, 1e-07, 0.0833, {S::Present, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.3588421246472181, 0.13831340516394589, 0.08249613100343547, 0.14509788904851653}, {0.03781955348743288, 0.03918226775182603, 0.04507985300734179, 0.032387921662615296}},
    {138.37813060521833, 152355937.30551538, 0.15037659482363552, 0.42481170258818224, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {3.867992029835544, 3.572573609917028, 1.7152773360395486, 4.266261164590641}, {0.9389855111176849, 0.93443603418823, 0.9214391493071626, 0.952029702765084}},
    {690.795212849941, 1674987256007.417, 0.14595540603401502, 0.4270222969829925, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Icy, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.279998871006785, 3.724238166181425, 1.8299995390116015, 4.479998560066198}, {0.9999996989351425, 0.9999996884142246, 0.9999996845335622, 0.9999996736120368}},
    {18.016389882287005, 1238114077675.948, 0.17112331491483013, 0.41443834254258494, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Carbonaceous, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.7499539550566032, 3.7242037098391134, 1.8299760311786646, 4.4799566727847}, {0.9999706720105754, 0.9999872986123534, 0.9999835926529695, 0.9999902891883306}},
    {74.73760768060174, 127.54100149916694, 0.9872831618629885, 0.006358419068505761, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::Cooling, {0.2, 0.3, 0.5}}, {0.8896344259953215, 0.9070230515704818, 0.37308224840729404, 0.030184158849179923}, {0.0025227072221212623, 0.0023870080754581206, 0.0027524509447830405, 0.001976656133234655}},
    {160.1353417705812, 79220869354.47261, 0.09190491040177651, 0.45404754479911175, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.031345373454737, 3.7236141723022644, 1.8295941711049186, 4.479446227884121}, {0.9998051706710527, 0.9997813680229476, 0.9997221065841471, 0.999875687772503}},
    {134.1571987315198, 4780.4847625854445, 0.052461912909332775, 0.4737690435453336, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}}, {0.8346207815276733, 1.0179602631802573, 0.454197442046124, 0.20861879706398903}, {0.04839904212133132, 0.050451271364217155, 0.05785823884183528, 0.04139627250448375}},
    {2314.2025883144915, 13881488.948835516, 0.09946902307139227, 0.45026548846430386, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Zero, {0.5, 0.0, 0.5}}, {3.9974098752047103, 3.6978996875508123, 1.8210231824261038, 4.416970667227107}, {0.9897053200014018, 0.9914297895236734, 0.993670389441401, 0.9850590137037556}},
    {2726.0684819644684, 1604336.757792334, 0.6645515416176119, 0.16772422919119406, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::One, {0.5, 0.0, 0.5}}, {3.991263844905864, 3.693161231423379, 1.819809820905512, 4.4058532680411755}, {0.9878761443172213, 0.9899414960951116, 0.9926900586482001, 0.9821505501848068}},
    {2381.72211505944, 23630912.178967163, 0.4422404764971565, 0.27887976175142176, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Icy, H::ScaleV, R::Jmax, X::One, {0.5, 0.0, 0.5}}, {4.276724364417443, 3.7223868385464423, 1.8287451427779522, 4.475421153656111}, {0.9989501168004624, 0.9990254726277187, 0.9991126273636264, 0.9989119786025703}},
    {132.96700587302996, 3491514.7570019583, 0.7416342439710312, 0.12918287801448441, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {3.1652221458145107, 2.9689958142462833, 1.4068966105037697, 3.4032385081420404}, {0.7420304005400328, 0.7349714460130696, 0.7102605952446509, 0.7583509653924865}},
    {415.99250989613176, 182506480.8513896, 0.3573767600170389, 0.32131161999148056, 1e-06, 1e-07, 0.0833, {S::Present, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {4.384049039607751, 3.514911996937337, 1.8210305232306816, 4.4657166841801885}, {0.9962021522875596, 0.9957257781692173, 0.9950986465741429, 0.9968117598616492}},
    {19.983861952262377, 291513265.9815246, 0.2535795240648109, 0.37321023796759456, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {3.94410585963115, 3.640117905612708, 1.7689247882030676, 4.365780652489979}, {0.967301518491857, 0.9671760646446955, 0.9581930354671068, 0.9744009770453316}},
    {738.5137384874761, 3.8506427018493508, 0.9196551183416984, 0.04017244082915078, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Icy, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.5304047507607099, 0.7546806372288045, 0.3687927716773374, 0.07287124644682967}, {0.0001079335361893095, 0.00012007591348305299, 0.00014111846098207307, 8.565747691733277e-05}},
    {143.56101679423904, 72057452.12145022, 0.06512784769688962, 0.4674360761515552, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Carbonaceous, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {2.218940599544773, 3.2197016329477606, 1.5371676953327829, 3.815221060036407}, {0.6617456048055878, 0.8231626390351612, 0.7994733233656083, 0.8507934752989355}},
    {24.258519943947327, 61502491857.21016, 0.9490414950364708, 0.02547925248176458, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::Cooling, {0.2, 0.3, 0.5}}, {3.4652373651195796, 3.7241081359633803, 1.8299123311894412, 4.479841806646795}, {0.9999244707793282, 0.9999531119670083, 0.99993999373309, 0.9999645469972861}},
    {109.02310624257034, 2.7721673050574744, 0.07617224452005877, 0.4619138777399706, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}}, {0.6746230609235092, 0.8847003489486586, 0.3709958885222426, 0.02611571676150296}, {0.000780672893901539, 0.0008115809601655587, 0.0009315940006447948, 0.0006687522150271444}},
    {25.407389315764902, 658563.4074577688, 0.6059358727637064, 0.1970320636181468, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}}, {1.3452804862359655, 1.5051713044188175, 0.7451365582337786, 0.7360869904244618}, {0.2003810970940373, 0.20587144849866476, 0.2574680210384971, 0.1609514659719277}},
    {265.253770522515, 292353171411.62524, 0.7601134613403698, 0.11994326932981508, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Zero, {0.5, 0.0, 0.5}}, {4.03198645103887, 3.7242257209665954, 1.8299917721285928, 4.479987221291396}, {0.9999959675710921, 0.9999953782671474, 0.999994368300511, 0.9999971271444826}},
    {789.6414124618567, 338343709.4561787, 0.9064476073057272, 0.04677619634713642, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::One, {0.5, 0.0, 0.5}}, {4.031351079335702, 3.723653988720539, 1.8297170602534518, 4.479037909612501}, {0.9998068688499112, 0.9998033810284996, 0.9998063602189076, 0.9997814875400716}},
    {16.111465596570167, 1886046.0552382928, 0.19107375638588975, 0.4044631218070551, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Icy, H::ScaleV, R::Jmax, X::One, {0.5, 0.0, 0.5}}, {1.8285594586110059, 1.7095026076393889, 0.7241268986041777, 0.9802335358151648}, {0.21428187775993773, 0.22065779634165505, 0.24298969512178906, 0.21558506626165214}},
    {19.09368033078402, 37932577.522034705, 0.4748989189215046, 0.2625505405392477, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {2.610330384164655, 2.564187002039699, 1.245688723613531, 2.4886295330322747}, {0.5768840429061473, 0.5837296911833012, 0.6000262838689131, 0.5536858762184881}},
    {25.868990006569025, 1.1439364079103707, 0.7650887813453231, 0.11745560932733845, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {0.6722672638626341, 0.9294702852667076, 0.3690846789639598, 0.018196292781417146}, {7.95428162601408e-05, 8.099467339453287e-05, 9.413060216052273e-05, 6.67634098547661e-05}},
    {10.515018091275412, 259889850407.14456, 0.7976983584123363, 0.10115082079383186, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Carbonaceous, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {2.7463204906786958, 3.7196409986521908, 1.8264870641652515, 4.475260811595167}, {0.9958187424115642, 0.9982431254732576, 0.997595247475484, 0.9989376671313448}},
    {74.88880812621814, 675980741363.2222, 0.5831191927238438, 0.2084404036380781, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::One, {0.2, 0.3, 0.5}, L::Extrap}, {3.465364330112017, 3.724208358731443, 1.8299807602048312, 4.479963902617079}, {0.999983593602412, 0.9999891181110858, 0.9999868304937937, 0.9999919039097827}},
    {80.40642190025113, 655714.7644523848, 0.6632139735363359, 0.16839301323183203, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {1.6565108292274455, 1.7438698360485172, 0.8314240710459397, 1.2391450504584922}, {0.2930091753653111, 0.29956248411457903, 0.31642056025005566, 0.2730693005789559}},
    {17.174928452799517, 38393.417321825465, 0.5047616692735525, 0.24761916536322376, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {0.8723064299902735, 1.1078044323586316, 0.4721862417441558, 0.2419539049083059}, {0.05961500892567662, 0.06035965957022073, 0.07053039153068397, 0.0501270095302695}},
    {62.95365749862581, 3.3803181593431137, 0.5091709037453505, 0.24541454812732477, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Carbonaceous, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {1.1862565143511115, 0.9107766204285078, 0.3695221278651586, 0.02216982127728158}, {0.000576274620665068, 0.0004738946734853033, 0.0005486063282288873, 0.00039007938786672197}},
    {10.860145428498864, 145613948163.12027, 0.8532170669898467, 0.07339146650507666, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::One, {0.2, 0.3, 0.5}, L::Extrap}, {3.4557288309714425, 3.716526671116962, 1.824557577877263, 4.472032331232409}, {0.995480886657554, 0.9972233898056337, 0.9962744330674203, 0.9982139902336629}},
    {26.508217399423298, 2665.0716379556566, 0.5671563754283093, 0.21642181228584534, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {0.8432952750593534, 1.0735764948243252, 0.4570732557227182, 0.20885174277125143}, {0.050980736624807545, 0.05193944033882518, 0.060334491499192525, 0.04279684767934618}},
    {77.69335415782082, 461012628.551921, 0.8775981468963674, 0.061200926551816304, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {3.998022666899956, 3.698736477516074, 1.8215020736365157, 4.4120932698171895}, {0.9898876984821295, 0.9909749140765686, 0.9941829592914703, 0.9847689473878085}},
    {98.47588684790881, 1509683.8340504763, 0.34669917931862426, 0.32665041034068787, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Carbonaceous, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {2.09868853170472, 2.419384549655153, 0.9527195233120895, 2.3160608149173147}, {0.2599922872605408, 0.4464854406961298, 0.3993223135146703, 0.5145203550893355}},
    {50.22465517761157, 2822.0966686350193, 0.5220115855570844, 0.2389942072214578, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::One, {0.2, 0.3, 0.5}, L::Extrap}, {1.039580355412713, 1.0783354838989148, 0.46822464212588155, 0.2343107546586119}, {0.06359441375673366, 0.058857641654941346, 0.06828576149014569, 0.04822323421539005}},
    {100.0, 2711.9938063845384, 0.8998777107960333, 0.050061144601983354, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {0.8322193851633795, 1.0269496737917954, 0.4524519574532585, 0.20552161872222738}, {0.047684340822434355, 0.04949095959550692, 0.056774312258962824, 0.04100625061819137}},
    {100.0001, 14335992.13868736, 0.5351619064321665, 0.23241904678391673, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Silicate, H::CopyV3, R::Jmax, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {3.2225543020376404, 3.0951775085244044, 1.5930845519209844, 3.0734196565820335}, {0.7590935422731071, 0.7783223757873282, 0.8377808034680034, 0.6844289201228163}},
    {150.0, 343654.1345387632, 0.8867664197720415, 0.05661679011397924, 1e-06, 1e-07, 0.0833, {S::NascentXrot, G::Carbonaceous, H::ScaleV, R::Lte, X::Cooling, {0.5, 0.0, 0.5}, L::Extrap}, {2.1180286481208337, 2.5135067730620584, 0.9956807724549085, 2.4593501616348803}, {0.28311810519312386, 0.4746174701797591, 0.428678052005716, 0.5464476851555539}},
    {2000.0, 60240.06925574461, 0.10943612389713775, 0.4452819380514311, 1e-06, 1e-07, 0.0833, {S::Nascent, G::Mix, H::CopyV3, R::Lte, X::One, {0.2, 0.3, 0.5}, L::Extrap}, {1.6623647759140108, 1.654291407195172, 0.9181708732758389, 1.195874404857673}, {0.309162912777157, 0.3233963739144964, 0.37317843511356413, 0.23367555334318046}},
// END Python literals
};

void check_python() {
  int n = 0, bad = 0;
  double worst = 0.0;
  for (const Lit& l : kLit) {
    const H2FormationHeat h = arche::h2_formation_heat_cascade(
        l.T, l.nH, l.ya, l.ym, l.ye, l.yHp, l.yHe, l.o, true);
    const double got[8] = {h.q_grain, h.q_hminus, h.q_h2plus, h.q_three_body,
                           h.f_grain, h.f_hminus, h.f_h2plus, h.f_three_body};
    for (int k = 0; k < 8; ++k) {
      const double ref = (k < 4) ? l.q[k] : l.f[k - 4];
      ++n;
      if (!close_ref(got[k], ref)) {
        ++bad;
        std::printf("      T=%g nH=%g k=%d got %.17g ref %.17g\n", l.T, l.nH, k,
                    got[k], ref);
      }
      if (std::abs(ref) >= 1.0e-8) worst = std::max(worst, rel_diff(got[k], ref));
    }
  }
  char buf[200];
  std::snprintf(buf, sizeof(buf),
                "%zu points, %d values equal the Python reference (max rel "
                "diff %.2e)",
                sizeof(kLit) / sizeof(kLit[0]), n, worst);
  check(bad == 0, buf);
}

// Raw f of the six columns.
std::array<double, hc::kNSrc> raw_f(double T, double nH, double ya, double ym,
                                    const H2HeatCascade& o) {
  std::array<hc::Column, hc::kNSrc> c{};
  H2HeatCascade oo = o;
  oo.grain = G::Mix;
  oo.grain_weights = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
  (void)arche::h2_formation_heat_cascade(T, nH, ya, ym, 0.0, 0.0, 0.0833, oo,
                                         true, &c);
  std::array<double, hc::kNSrc> f{};
  for (int s = 0; s < hc::kNSrc; ++s) f[s] = c[s].f_raw;
  return f;
}

void check_limits() {
  const double comps[3][2] = {{0.95, 0.02}, {0.01, 0.495}, {0.5, 0.25}};
  const double Ts[] = {10.0, 50.0, 100.0, 300.0, 1000.0, 2000.0, 3000.0, 5000.0};
  H2HeatCascade opts[4];
  opts[1].highv = H::ScaleV;
  opts[1].rot = R::Jmax;
  opts[2].xrot = X::One;
  opts[3].xrot = X::Zero;
  long n_lo = 0, bad_lo = 0, n3b = 0, clip3b = 0, n_hi = 0, bad_hi = 0;
  double fmax = 0.0, smin = 9.0, smax = -9.0, omax = 0.0, tmin = 9.0, tmax = -9.0;
  double fone = 0.0;  // max f at nH = 1 cm^-3 under xrot = one (reported)
  for (const H2HeatCascade& o : opts)
    for (const double T : Ts)
      for (const auto& c : comps) {
        // low density: nH = 1 cm^-3 (n(H), n(H2) <= 1)
        const auto f0 = raw_f(T, 1.0 / 1.01, c[0], c[1], o);
        const auto f1 = raw_f(T, 1.0, c[0], c[1], o);
        const auto f2 = raw_f(T, 1.01, c[0], c[1], o);
        for (int s = 0; s < hc::kNSrc; ++s) {
          const double sl = std::log(f2[s] / f0[s]) / std::log(1.01 * 1.01);
          if (o.xrot == X::One) {
            fone = std::max(fone, f1[s]);
            continue;
          }
          if (s == hc::kSrc3b) {
            ++n3b;
            if (f1[s] < 0.0) ++clip3b;
            continue;
          }
          ++n_lo;
          fmax = std::max(fmax, f1[s]);
          if (std::isfinite(sl)) {
            smin = std::min(smin, sl);
            smax = std::max(smax, sl);
          }
          if (!(f1[s] >= 0.0 && f1[s] <= 1.0e-3 && std::abs(sl - 1.0) <= 0.01))
            ++bad_lo;
        }
        // high density: n(H) + n(H2) = 10^12.9 cm^-3
        const double nh = std::pow(10.0, 12.9) / (c[0] + c[1]);
        const auto g0 = raw_f(T, nh / 1.01, c[0], c[1], o);
        const auto g1 = raw_f(T, nh, c[0], c[1], o);
        const auto g2 = raw_f(T, nh * 1.01, c[0], c[1], o);
        for (int s = 0; s < hc::kNSrc; ++s) {
          ++n_hi;
          const double om = 1.0 - g1[s];
          const double sl = std::log((1.0 - g2[s]) / (1.0 - g0[s])) /
                            std::log(1.01 * 1.01);
          omax = std::max(omax, om);
          tmin = std::min(tmin, sl);
          tmax = std::max(tmax, sl);
          if (!(om >= 0.0 && om <= 1.0e-3 && std::abs(sl + 1.0) <= 0.01))
            ++bad_hi;
        }
      }
  char buf[400];
  std::snprintf(buf, sizeof(buf),
                "low density (nH = 1 cm^-3), %ld cases: max f %.2e, slope "
                "[%.5f, %.5f]; three-body column excluded (%ld cases, %ld with "
                "f < 0, clipped to 0); xrot = one excluded (max f %.2e)",
                n_lo, fmax, smin, smax, n3b, clip3b, fone);
  check(bad_lo == 0, buf);
  std::snprintf(buf, sizeof(buf),
                "high density (n(H) + n(H2) = 10^12.9 cm^-3), %ld cases: max 1 "
                "- f %.2e, slope [%.5f, %.5f]",
                n_hi, omax, tmin, tmax);
  check(bad_hi == 0, buf);
}

void check_reduction() {
  long n = 0, bad = 0;
  double worst = 0.0;
  for (const double T : {50.0, 100.0, 150.0, 300.0, 1000.0, 3000.0, 4950.0})
    for (const double nH : {1.0e2, 1.0e5, 1.0e8, 1.0e11})
      for (const auto& c : {std::array<double, 2>{0.95, 0.02},
                            std::array<double, 2>{0.01, 0.495},
                            std::array<double, 2>{0.0, 0.5}}) {
        hc::System<2> sys;
        const double gL =
            std::pow(10.0, arche::lique2015_log10_gamma_H(T, H2HeatNcr::Lique2015));
        const double eps2 = 1.0;  // any positive value; <h nu> = eps_2
        sys.Em = {0.0, eps2};
        sys.A[1][0] = 1.0e-6;
        sys.AH[1] = 1.0e-6 * eps2;
        sys.K[1][0] = nH * c[0] * gL + nH * c[1] * hc::gamma10_h2(T);
        std::array<std::array<double, 2>, 1> p = {{{0.0, 1.0}}};
        std::array<hc::Column, 1> out{};
        hc::solve<2, 1>(sys, p, 1, 0.5, nullptr, out);
        const double f_ref =
            1.0 / (1.0 + arche::h2_formation_heating_ncr(T, c[0], c[1],
                                                         H2HeatNcr::Lique2015) /
                             nH);
        const double d = rel_diff(out[0].f_raw, f_ref);
        worst = std::max(worst, d);
        ++n;
        if (!(d <= 1.0e-10)) ++bad;
      }
  char buf[200];
  std::snprintf(buf, sizeof(buf),
                "levels {0, 2} reproduce lique2015 f at %ld points (max rel "
                "diff %.2e)",
                n, worst);
  check(bad == 0, buf);
}

void check_energy() {
  long n = 0, bad = 0, out_of_range = 0;
  double emax = 0.0, smax = 0.0;
  for (int split = 0; split < 3; ++split)
    for (int hv = 0; hv < 2; ++hv)
      for (int rot = 0; rot < 2; ++rot)
        for (int xr = 0; xr < 3; ++xr)
          for (const double T : {10.0, 100.0, 150.0, 500.0, 1500.0, 2000.0, 5000.0})
            for (const double nH : {1.0, 1.0e2, 1.0e4, 1.0e6, 1.0e8, 1.0e10, 1.0e12})
              for (const auto& c : {std::array<double, 2>{0.95, 0.02},
                                    std::array<double, 2>{0.01, 0.495}}) {
                H2HeatCascade o;
                o.split = static_cast<S>(split);
                o.highv = static_cast<H>(hv);
                o.rot = static_cast<R>(rot);
                o.xrot = static_cast<X>(xr);
                o.grain = G::Mix;
                o.grain_weights = {0.2, 0.3, 0.5};
                std::array<hc::Column, hc::kNSrc> col{};
                const H2FormationHeat h = arche::h2_formation_heat_cascade(
                    T, nH, c[0], c[1], 1e-6, 1e-7, 0.0833, o, true, &col);
                for (const hc::Column& k : col) {
                  ++n;
                  const double e = std::abs(k.Gamma + k.Rot + k.P - k.E_dep) /
                                   std::abs(k.E_dep);
                  const double s = std::abs(k.sum_dn) / k.max_abs_dn;
                  emax = std::max(emax, e);
                  smax = std::max(smax, s);
                  if (!(e <= 1.0e-12 && s <= 1.0e-12)) ++bad;
                }
                for (const double f :
                     {h.f_grain, h.f_hminus, h.f_h2plus, h.f_three_body})
                  if (!(f >= 0.0 && f <= 1.0)) ++out_of_range;
              }
  char buf[260];
  std::snprintf(buf, sizeof(buf),
                "%ld columns: max |Gamma + Rot + P - E_dep|/E_dep = %.2e, max "
                "|sum dn|/max|dn| = %.2e (<= 1e-12); clipped f outside [0, 1]: "
                "%ld",
                n, emax, smax, out_of_range);
  check(bad == 0 && out_of_range == 0, buf);
}

void check_mix_edges() {
  double worst = 0.0;
  for (int split = 0; split < 3; ++split)
    for (const double T : {30.0, 200.0, 1000.0, 4000.0})
      for (const double nH : {1.0e3, 1.0e7, 1.0e11}) {
        H2HeatCascade o;
        o.split = static_cast<S>(split);
        o.grain = G::Mix;
        o.grain_weights = {0.2, 0.3, 0.5};
        const double qm = arche::h2_formation_heat_cascade(
                              T, nH, 0.5, 0.25, 1e-6, 1e-7, 0.0833, o, true)
                              .q_grain;
        double qs = 0.0;
        for (int g = 0; g < 3; ++g) {
          H2HeatCascade og = o;
          og.grain = static_cast<G>(g);
          qs += o.grain_weights[g] *
                arche::h2_formation_heat_cascade(T, nH, 0.5, 0.25, 1e-6, 1e-7,
                                                 0.0833, og, true)
                    .q_grain;
        }
        worst = std::max(worst, rel_diff(qm, qs));
      }
  char buf[160];
  std::snprintf(buf, sizeof(buf),
                "mix heat = weighted heats of the three distributions (max rel "
                "diff %.2e <= 1e-14)",
                worst);
  check(worst <= 1.0e-14, buf);
  bool zero = true;
  for (const double T : {10.0, 300.0, 3000.0}) {
    H2HeatCascade o;
    const H2FormationHeat h =
        arche::h2_formation_heat_cascade(T, 1.0e6, 0.0, 0.0, 0.0, 0.0, 0.0, o);
    zero = zero && h.f_grain == 0.0 && h.f_hminus == 0.0 && h.f_h2plus == 0.0 &&
           h.f_three_body == 0.0 && std::isfinite(h.q_grain) &&
           std::isfinite(h.q_three_body);
  }
  check(zero, "y(H) = y(H2) = y(e) = y(H+) = y(He) = 0: every f = 0, q finite");
  bool fin = true;
  for (const double T : {1.0, 5.0, 1.0e4, 1.0e8})
    for (int split = 0; split < 3; ++split) {
      H2HeatCascade o;
      o.split = static_cast<S>(split);
      const H2FormationHeat h = arche::h2_formation_heat_cascade(
          T, 1.0e6, 0.5, 0.25, 1e-6, 1e-7, 0.0833, o);
      for (const double v : {h.q_grain, h.q_hminus, h.q_h2plus, h.q_three_body,
                             h.f_grain, h.f_hminus, h.f_h2plus, h.f_three_body,
                             h.x_rot})
        fin = fin && std::isfinite(v);
    }
  check(fin, "T = 1, 5, 1e4, 1e8 K: every output finite (held at 10 / 5000 K)");
  const double nan = std::nan("");
  const double inf = HUGE_VAL;
  bool guard = true;
  for (int k = 0; k < 4; ++k) {
    H2HeatCascade o;
    std::array<hc::Column, hc::kNSrc> col{};
    col[0].f_raw = 7.0;
    const double T_in = k == 0 ? nan : (k == 3 ? inf : 300.0);
    const H2FormationHeat h = arche::h2_formation_heat_cascade(
        T_in, k == 1 ? nan : 1.0e6, k == 2 ? inf : 0.5, 0.25,
        1e-6, 1e-7, 0.0833, o, true, &col);
    for (const double v : {h.q_grain, h.q_hminus, h.q_h2plus, h.q_three_body,
                           h.f_grain, h.f_hminus, h.f_h2plus, h.f_three_body,
                           h.x_rot})
      guard = guard && v == 0.0;
    guard = guard && col[0].f_raw == 0.0;
  }
  check(guard,
        "NaN T, NaN nH, infinite y(H), T = +inf: every f, q and x_rot = 0");
  std::array<std::array<double, 3>, 3> zrow = {
      {{1.0, 2.0, 3.0}, {0.0, 0.0, 0.0}, {4.0, 5.0, 6.0}}};
  std::array<std::array<double, 3>, 3> sing = {
      {{1.0, 2.0, 3.0}, {2.0, 4.0, 6.0}, {1.0, 0.0, 1.0}}};
  std::array<std::array<double, 3>, 3> good = {
      {{2.0, 1.0, 0.0}, {1.0, 3.0, 1.0}, {0.0, 1.0, 4.0}}};
  const bool lu_ok = !hc::Lu<3>(zrow).ok && !hc::Lu<3>(sing).ok &&
                     hc::Lu<3>(good).ok;
  // A 3-level System with no transitions: the rate matrix has zero rows.
  hc::System<3> sys0{};
  std::array<std::array<double, 3>, 1> p0 = {{{0.0, 0.0, 1.0}}};
  std::array<hc::Column, 1> out0{};
  out0[0].f_raw = 7.0;
  const bool s0 = hc::solve<3, 1>(sys0, p0, 1, 0.0, nullptr, out0);
  check(lu_ok && !s0 && out0[0].f_raw == 7.0,
        "LU reports a zero row and a zero pivot; solve() returns false and "
        "leaves its output unchanged for a matrix without transitions");
}

void check_lowt() {
  bool same = true, differ = true;
  for (const double T : {100.0, 100.5, 150.0, 1000.0, 5000.0, 8000.0, 50.0,
                         10.0, 1.0})
    for (const double nH : {1.0e2, 1.0e6, 1.0e10}) {
      H2HeatCascade a, b;
      a.grain = b.grain = G::Mix;
      a.grain_weights = b.grain_weights = {0.2, 0.3, 0.5};
      b.lowt = L::Extrap;
      const H2FormationHeat ha = arche::h2_formation_heat_cascade(
          T, nH, 0.5, 0.25, 1e-6, 1e-7, 0.0833, a);
      const H2FormationHeat hb = arche::h2_formation_heat_cascade(
          T, nH, 0.5, 0.25, 1e-6, 1e-7, 0.0833, b);
      const bool eq = ha.q_grain == hb.q_grain && ha.q_hminus == hb.q_hminus &&
                      ha.q_h2plus == hb.q_h2plus &&
                      ha.q_three_body == hb.q_three_body &&
                      ha.f_grain == hb.f_grain && ha.f_hminus == hb.f_hminus &&
                      ha.f_h2plus == hb.f_h2plus &&
                      ha.f_three_body == hb.f_three_body;
      if (T >= 100.0)
        same = same && eq;
      else
        differ = differ && !eq;
    }
  check(same && differ, "lowt = extrap equals fix bit for bit at T >= 100 K "
                        "and differs at 1, 10, 50 K");
  double worst = 0.0;
  long n = 0;
  constexpr int kPair[6][2] = {{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {3, 2}};
  for (int rot = 0; rot < 2; ++rot)
    for (const double T : {10.0, 30.0, 50.0, 99.0}) {
      H2HeatCascade a;
      a.rot = static_cast<R>(rot);
      H2HeatCascade b = a;
      b.lowt = L::Extrap;
      hc::System<hc::kNV> sa, sb;
      std::array<std::array<double, hc::kNV>, hc::kNSrc> p{};
      std::array<double, 2> e{};
      hc::build_system(T, 1.0, 0.0, a, sa, p, e);
      hc::build_system(T, 1.0, 0.0, b, sb, p, e);
      const auto& lnG = (rot == 1) ? hc::kLnGammaHJmax : hc::kLnGammaHLte;
      const double dl = arche::h2heat::kLog10T[1] - arche::h2heat::kLog10T[0];
      for (int k = 0; k < 6; ++k) {
        const double want =
            std::exp((lnG[1][k] - lnG[0][k]) / dl * (std::log10(T) - 2.0));
        const int v = kPair[k][0], w = kPair[k][1];
        worst = std::max(worst, rel_diff(sb.K[v][w] / sa.K[v][w], want));
        ++n;
        if (v == 3)  // copy_v3: v >= 4 take the v = 3 value of the same dv
          for (int u = 4; u < hc::kNV; ++u) {
            worst = std::max(worst, rel_diff(sb.K[u][u - (3 - w)] /
                                                 sa.K[u][u - (3 - w)],
                                             want));
            ++n;
          }
      }
    }
  char buf[200];
  std::snprintf(buf, sizeof(buf),
                "extrap / fix of %ld downward H-H2 rates at 10-99 K = the "
                "100-200 K power law of each pair (max rel diff %.2e <= 1e-12)",
                n, worst);
  check(worst <= 1.0e-12, buf);
}

// Recover the heat per formation from Lambda_chem with one channel on.
template <class Model>
double heat_from_lambda(int which, double T, double nH, double& q_fun) {
  using Sp = typename Model::Sp;
  using cidx = typename Model::cooling::rate_idx;
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;
  std::array<double, N_sp> y{};
  std::array<double, N_sp> dy{};
  auto k = std::make_unique<std::array<double, 2 * N_react>>();
  k->fill(0.0);
  y[Sp::H] = 0.6;
  y[Sp::H2] = 0.2;
  y[Sp::e] = 1.0e-6;
  y[Sp::Hp] = 1.0e-7;
  y[Sp::He] = 8.33e-2;
  const double kr = 1.0e-9;  // [cm^3 s^-1 or cm^6 s^-1], any positive value
  double rate = 0.0;         // formation rate per (nH * H nuclei)
  if (which == 0) {
    (*k)[cidx::Hm_H_to_H2_e] = kr;
    y[Sp::Hm] = 1.0e-9;
    rate = kr * y[Sp::Hm] * y[Sp::H];
  } else if (which == 1) {
    (*k)[cidx::H2p_H_to_H2_Hp] = kr;
    y[Sp::H2p] = 1.0e-10;
    rate = kr * y[Sp::H2p] * y[Sp::H];
  } else if (which == 2) {
    (*k)[cidx::three_H] = kr * 1.0e-23;
    rate = kr * 1.0e-23 * y[Sp::H] * y[Sp::H] * y[Sp::H] * nH;
  } else {
    if constexpr (Model::has_grain) {
      using gh2 = typename Model::cooling::grain_H2;
      (*k)[gh2::two_H] = kr * 1.0e-8;
      if constexpr (gh2::has_surface) {
        rate = kr * 1.0e-8 * y[Sp::H];
      } else {
        // The compact network forms H2 on grains at the steady-state rate of
        // grain_h2_hd, which with y(D) = y(H) and k(HD) = 2 k(H2) is 0.4 of
        // k(H2) y(H) nH.
        (*k)[gh2::two_D] = 2.0 * kr * 1.0e-8;
        y[Sp::D] = y[Sp::H];
        rate = arche::grain_h2_hd(2.0 * kr * 1.0e-8 * y[Sp::H] * nH,
                                  2.0 * kr * 1.0e-8 * y[Sp::D] * nH)
                   .R_H2 /
               nH;
      }
    }
  }
  const double yHe = arche::abundance_ref::yHe, dt = 1.0e10;
  ChemParams p{};
  p.h2heat_ncr = H2HeatNcr::Cascade;
  double Lambda = 0.0;
  arche::compute_chemistry_cooling<Model>(y, dy, *k, nH, T, dt,
                                          H2HeatNcr::Cascade, &p.h2heat_cascade,
                                          arche::kMassPerHConstant, Lambda);
  const H2FormationHeat h = arche::h2_formation_heat_cascade(
      T, nH, y[Sp::H], y[Sp::H2], y[Sp::e], y[Sp::Hp], y[Sp::He],
      p.h2heat_cascade, Model::has_grain);
  const double qs[4] = {h.q_hminus, h.q_h2plus, h.q_three_body, h.q_grain};
  q_fun = qs[which];
  return -Lambda * ((1.0 + 4.0 * yHe) * arche::phys::m_p) /
         (rate * nH * 1.60219e-12);
}

void check_wiring() {
  long n = 0, bad = 0;
  double worst = 0.0;
  for (const double T : {80.0, 300.0, 1500.0})
    for (const double nH : {1.0e4, 1.0e8, 1.0e12}) {
      for (int which = 0; which < 5; ++which) {
        double qf = 0.0;
        const double qg =
            (which < 3)
                ? heat_from_lambda<arche::Nakauchi2019>(which, T, nH, qf)
            : (which == 3)
                ? heat_from_lambda<arche::Nakauchi2021>(which, T, nH, qf)
                : heat_from_lambda<arche::Nakauchi2021_Minimal>(3, T, nH, qf);
        const double d = rel_diff(qg, qf);
        worst = std::max(worst, d);
        ++n;
        if (!(d <= 1.0e-13)) ++bad;
      }
    }
  char buf[220];
  std::snprintf(buf, sizeof(buf),
                "compute_chemistry_cooling uses the cascade heats: q from "
                "Lambda_chem == q_c of the function at %ld cases (H-, H2+, "
                "three-body, grain of the full and the compact metal "
                "network; max rel diff %.2e)",
                n, worst);
  check(bad == 0, buf);
}


// [l] The memo of the steady states returns what the solve returns.
bool same_heat(const H2FormationHeat& a, const H2FormationHeat& b) {
  const double va[] = {a.q_grain,  a.q_hminus, a.q_h2plus, a.q_three_body,
                       a.f_grain,  a.f_hminus, a.f_h2plus, a.f_three_body,
                       a.x_rot};
  const double vb[] = {b.q_grain,  b.q_hminus, b.q_h2plus, b.q_three_body,
                       b.f_grain,  b.f_hminus, b.f_h2plus, b.f_three_body,
                       b.x_rot};
  return std::memcmp(va, vb, sizeof va) == 0;
}

void check_memo() {
  const H2HeatCascade d = ChemParams{}.h2heat_cascade;
  std::vector<H2HeatCascade> opts(11, d);
  opts[1].lowt = L::Extrap;
  opts[2].highv = H::ScaleV;
  opts[3].rot = R::Jmax;
  opts[4].grain = G::Icy;
  opts[5].grain = G::Mix;  // the placeholder weights (0.5, 0, 0.5)
  opts[6].grain = G::Mix;
  opts[6].grain_weights = {0.2, 0.3, 0.5};
  opts[7].split = S::Present;
  opts[8].split = S::NascentXrot;
  opts[9].xrot = X::Zero;
  opts[10].xrot = X::One;
  struct Pt {
    double T, nH, ya, ym, ye, yHp, yHe;
    bool grain;
  };
  std::vector<Pt> pts;
  for (const double T : {30.0, 150.0, 700.0, 3000.0})
    for (const double nH : {1.0e2, 1.0e6, 1.0e10})
      for (const bool grain : {true, false})
        for (const double ym : {0.05, 0.4})
          // The two ionisation states are adjacent and share y(H) and y(H2):
          // the steady state repeats, x_rot changes.
          for (const double ye : {1.0e-4, 1.0e-8})
            pts.push_back({T, nH, 1.0 - 2.0 * ym - 1.0e-4, ym, ye, 2.0 * ye,
                           (ye > 1.0e-6) ? 0.0833 : 0.08, grain});
  const int np = static_cast<int>(pts.size());
  const int no = static_cast<int>(opts.size());
  auto call = [&](int i, int o, bool direct) {
    const Pt& p = pts[static_cast<std::size_t>(i)];
    std::array<hc::Column, hc::kNSrc> col{};
    return arche::h2_formation_heat_cascade(
        p.T, p.nH, p.ya, p.ym, p.ye, p.yHp, p.yHe,
        opts[static_cast<std::size_t>(o)], p.grain, direct ? &col : nullptr);
  };
  std::vector<H2FormationHeat> ref(static_cast<std::size_t>(np * no));
  for (int i = 0; i < np; ++i)
    for (int o = 0; o < no; ++o)
      ref[static_cast<std::size_t>(i * no + o)] = call(i, o, true);
  long n = 0, bad = 0;
  auto compare = [&](int i, int o) {
    ++n;
    if (!same_heat(call(i, o, false), ref[static_cast<std::size_t>(i * no + o)]))
      ++bad;
  };
  for (int i = 0; i < np; ++i)  // point by point
    for (int o = 0; o < no; ++o) compare(i, o);
  for (int o = 0; o < no; ++o)  // set by set
    for (int i = 0; i < np; ++i) compare(i, o);
  for (int i = np - 1; i >= 0; --i)  // reverse
    for (int o = no - 1; o >= 0; --o) compare(i, o);
  for (int i = 0; i < np; ++i)  // twice in a row
    for (int o = 0; o < no; ++o) {
      compare(i, o);
      compare(i, o);
    }
  // Every non-default set changes the outputs at some point, so the sets
  // above do reach the memo key or the heats.
  int sets_moving = 0;
  for (int o = 1; o < no; ++o) {
    bool moved = false;
    for (int i = 0; i < np && !moved; ++i)
      moved = !same_heat(ref[static_cast<std::size_t>(i * no + o)],
                         ref[static_cast<std::size_t>(i * no)]);
    sets_moving += moved ? 1 : 0;
  }
  char buf[260];
  std::snprintf(buf, sizeof(buf),
                "memo: %ld calls (%d points x %d sub-option sets, four orders) "
                "equal the calls solved without the memo, bit for bit (%ld "
                "differ); %d of %d non-default sets change the outputs",
                n, np, no, bad, sets_moving, no - 1);
  check(bad == 0 && sets_moving == no - 1, buf);
}

}  // namespace

int main() {
  try {
    std::printf("[a] defaults and enumerators\n");
    check_defaults();
    std::printf("[b] names\n");
    check_names();
    std::printf("[c] run-time rejection\n");
    check_runtime_rejection();
    std::printf("[d] HDF5 attribute and description\n");
    check_hdf5();
    std::printf("[e] Python reference values\n");
    check_python();
    std::printf("[f] low- and high-density limits\n");
    check_limits();
    std::printf("[g] reduction to the levels {0, 2}\n");
    check_reduction();
    std::printf("[h] energy identity and range\n");
    check_energy();
    std::printf("[i] mix and edges\n");
    check_mix_edges();
    std::printf("[j] wiring through compute_chemistry_cooling\n");
    check_wiring();
    std::printf("[k] lowt\n");
    check_lowt();
    std::printf("[l] memo of the steady states\n");
    check_memo();
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL",
              g_failures, g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
