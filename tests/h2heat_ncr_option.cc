// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// h2heat_ncr_option.cc — CTest gate for ChemParams::h2heat_ncr, the choice of
// the critical density n_cr in the heating fraction f = 1 / (1 + n_cr/nH) of
// the H2 formation energy (cooling/h2_formation_heating.h).
//
//   [a] default — ChemParams{}.h2heat_ncr is Cascade (Omukai2000 before the
//       switch).
//   [b] literals — for every choice, n_cr and f (nH = 1e8 cm^-3) agree with
//       values evaluated independently from the formulas at 40 significant
//       digits (mpmath) and written here as literals, relative difference
//       <= 1e-13 (196 points).  y(H) = 0.95, y(H2) = 0.02 (atomic) and
//       y(H) = 0.01, y(H2) = 0.495 (mixed: both terms matter) at T = 30, 50,
//       100, 110, 130, 150, 160, 190, 200, 230, 280, 300, 350, 450, 600, 850,
//       1000, 1500, 3000, 4950, 6000 K (below 100 K, on nodes, inside
//       intervals including the last one, and above 5000 K); y(H) = 0,
//       y(H2) = 0.5 (molecular, H term 0) at T = 50, 100, 130, 150, 200, 300,
//       1000 K.
//   [c] table edges and lookup — at 100 K the tables return their first node
//       exactly; below 100 K lique2015 / lique2015_l20 hold it and
//       lique2015_extrap follows the 100-200 K slope; at and above 5000 K the
//       last node is held exactly; kLog10T is within 1 ulp of std::log10 of
//       the node temperatures (the literals are a C library's log10; Intel's
//       libimf rounds the one of 1600 K the other way), and every node
//       returns its table value exactly; next to the nodes and on a log grid
//       the direct interval index agrees with a search of the grid within
//       1e-12 dex.
//   [d] earlier default bit-identical — Omukai2000 equals, bit for bit, the
//       expression the kernel used before the choice existed (copied below)
//       on a grid of T and abundances, including y(H) = y(H2) = 0.  With
//       y(H) = y(H2) = 0 every choice returns n_cr = 1e50 cm^-3 (f = 0).
//       compute_chemistry_cooling with Omukai2000 equals, bit for bit, the
//       whole kernel as it was before the choice existed (copied below as
//       chemistry_cooling_before) for Nakauchi2019, Nakauchi2019_Minimal,
//       Nakauchi2021 and Nakauchi2021_Minimal, with every rate
//       coefficient and abundance set, below and above nH = 1e13 cm^-3.  The
//       copy includes the rule that the net radiative recombinations of H+, He+
//       and He++ leave the ion changes below 1e13 cm^-3 (see recombination_heat).  Both sides are
//       compiled in this file, so the comparison does not depend on how the
//       library was compiled.
//   [e] wiring — compute_chemistry_cooling of Nakauchi2019 with only the
//       H- + H -> H2 + e- formation channel switched on returns the heating
//       3.53 eV f per formation; f recovered from Lambda_chem matches
//       1 / (1 + n_cr/nH) for every choice.  Nakauchi2021_Minimal (no
//       grain-surface chemistry) with only the grain channel on returns
//       (0.2 + 4.2 f) eV per formation at the formation rate of grain_h2_hd
//       (the steady-state H2 rate with D), for every single-step choice.
//       Through the integrator (Nakauchi2019): integ::evaluate gives the
//       Lambda_chem of compute_chemistry_cooling with ChemParams::h2heat_ncr,
//       and the energy row of integ::assemble_newton_matrix (column H) is
//       the finite difference of energy_row with the cooling terms of that
//       choice, for omukai2000, lique2015 and cascade; the three differ.
//   [f] invalid values — parse_h2heat_ncr rejects unknown names and leaves
//       its output unchanged; a value made by a cast is not valid, gives NaN,
//       and chem_full_step throws std::invalid_argument on it.
//   [g] tables against the thermal average — the L_eff and L20 nodes at 100,
//       300, 1000 and 5000 K equal log10(<S2> + <S1>/2) and log10(<S2>)
//       computed here from the per-level sums S2_j, S1_j (j = 0-11) of the
//       Lique 2015 (MNRAS 453, 810) supplementary rate coefficients, with the
//       rotational-LTE weights and the level energies of Borysow, Frommhold &
//       Moraldi 1989 (ApJ 336, 495) eq. A11 (E_H2_BFM below), within 1e-9 dex (tables rounded to
//       1e-10, literals to 11 significant digits).  The per-level sums are
//       output of tools/python/gen_h2heat_lique_table.py, so this part does
//       not check the sum over j'.  No value of the supplementary file itself
//       is kept here (its redistribution terms are unverified); the tables
//       against the file are the separate CTest h2heat_lique_table (needs
//       -DARCHE_LIQUE2015_RATES).
//
// Needs data/primordial.h5 for [f]; runs from the project root.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include "cooling/h2_formation_heating.h"
#include "models/rate_kernel.h"  // grain_h2_hd
#include "solve/chemistry.h"

namespace {

using arche::ChemParams;
using arche::H2HeatNcr;

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("    [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

bool bit_eq(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// a and b are the same or neighbouring doubles.
bool within_1ulp(double a, double b) {
  return bit_eq(a, b) || bit_eq(std::nextafter(b, a), a);
}

double rel_diff(double a, double b) {
  return std::abs(a - b) / std::abs(b);
}

constexpr double kNHf = 1.0e8;  // nH [cm^-3] of the f literals
constexpr double kTol = 1.0e-13;

struct Literal {
  H2HeatNcr c;
  double T_K;
  double yH;
  double yH2;
  double n_cr;  // [cm^-3]
  double f;     // at nH = kNHf
};

// Generated at 40 digits from the formulas (n_cr = 1e6 T^-1/2 / [1.6 y(H)
// exp(-(400/T)^2) + 1.4 y(H2) exp(-12000/(T+1200))] for omukai2000; n_cr =
// 1e-6 / [y(H) 10^lg(T) + y(H2) 1.4e-12 T^1/2 exp(-12000/(T+1200))] with lg
// interpolated in the decimal 50-point tables for the Lique choices).
// {choice, T [K], y(H), y(H2), n_cr [cm^-3], f at nH = 1e8 cm^-3}
constexpr Literal kLiterals[] = {
    {H2HeatNcr::Omukai2000, 30.0, 0.95, 0.02, 1.1253838460840425243e+11, 8.8779682297164914594e-4},
    {H2HeatNcr::Omukai2000, 50.0, 0.95, 0.02, 7.4573408341127279252e+10, 1.3391648007169346692e-3},
    {H2HeatNcr::Omukai2000, 100.0, 0.95, 0.02, 3.431199167056549095e+10, 2.9059637395395401072e-3},
    {H2HeatNcr::Omukai2000, 110.0, 0.95, 0.02, 1.6750243732177496335e+10, 5.9346322575167498783e-3},
    {H2HeatNcr::Omukai2000, 130.0, 0.95, 0.02, 7.2533993182839209914e+8, 1.2116219771224202734e-1},
    {H2HeatNcr::Omukai2000, 150.0, 0.95, 0.02, 6.5626170873181670423e+7, 6.0376931660497673512e-1},
    {H2HeatNcr::Omukai2000, 160.0, 0.95, 0.02, 2.6904642231619304916e+7, 7.8799323839931366611e-1},
    {H2HeatNcr::Omukai2000, 190.0, 0.95, 0.02, 4.0133835437106729066e+6, 9.6141473907514906303e-1},
    {H2HeatNcr::Omukai2000, 200.0, 0.95, 0.02, 2.5394320860939677942e+6, 9.7523458015681406802e-1},
    {H2HeatNcr::Omukai2000, 230.0, 0.95, 0.02, 8.9291730576345434833e+5, 9.9114985145035104539e-1},
    {H2HeatNcr::Omukai2000, 280.0, 0.95, 0.02, 3.0260362484498761485e+5, 9.9698309302142549171e-1},
    {H2HeatNcr::Omukai2000, 300.0, 0.95, 0.02, 2.2472893050437558298e+5, 9.9775774968011934291e-1},
    {H2HeatNcr::Omukai2000, 350.0, 0.95, 0.02, 1.2982290927475108035e+5, 9.9870345412083290582e-1},
    {H2HeatNcr::Omukai2000, 450.0, 0.95, 0.02, 6.8341447614270814306e+4, 9.9931705226022910023e-1},
    {H2HeatNcr::Omukai2000, 600.0, 0.95, 0.02, 4.1887522867026094912e+4, 9.9958130015432334106e-1},
    {H2HeatNcr::Omukai2000, 850.0, 0.95, 0.02, 2.8157509857877317073e+4, 9.9971850416363909966e-1},
    {H2HeatNcr::Omukai2000, 1000.0, 0.95, 0.02, 2.441200099825663009e+4, 9.9975593957005202895e-1},
    {H2HeatNcr::Omukai2000, 1500.0, 0.95, 0.02, 1.8234467377461261231e+4, 9.9981768856974366286e-1},
    {H2HeatNcr::Omukai2000, 3000.0, 0.95, 0.02, 1.2213752509491826712e+4, 9.9987787739065834486e-1},
    {H2HeatNcr::Omukai2000, 4950.0, 0.95, 0.02, 9.3874353878414816288e+3, 9.999061344576887211e-1},
    {H2HeatNcr::Omukai2000, 6000.0, 0.95, 0.02, 8.5015059781279663575e+3, 9.9991499216716471071e-1},
    {H2HeatNcr::Omukai2000, 30.0, 0.01, 0.495, 4.5470054387234041384e+9, 2.1519234551933592265e-2},
    {H2HeatNcr::Omukai2000, 50.0, 0.01, 0.495, 3.0130670036819102728e+9, 3.2122662275411110579e-2},
    {H2HeatNcr::Omukai2000, 100.0, 0.01, 0.495, 1.4727444317279180309e+9, 6.3583121314970149485e-2},
    {H2HeatNcr::Omukai2000, 110.0, 0.01, 0.495, 1.3081816532093291879e+9, 7.1013565453074957805e-2},
    {H2HeatNcr::Omukai2000, 130.0, 0.01, 0.495, 1.0336236296611646914e+9, 8.8212698980074698233e-2},
    {H2HeatNcr::Omukai2000, 150.0, 0.01, 0.495, 7.5163511395885868607e+8, 1.1742117998768996463e-1},
    {H2HeatNcr::Omukai2000, 160.0, 0.01, 0.495, 5.9478811604217013987e+8, 1.4392877150755771357e-1},
    {H2HeatNcr::Omukai2000, 190.0, 0.01, 0.495, 2.3129544145663654277e+8, 3.0184538477294158432e-1},
    {H2HeatNcr::Omukai2000, 200.0, 0.01, 0.495, 1.6663943242387044606e+8, 3.7503830206566126954e-1},
    {H2HeatNcr::Omukai2000, 230.0, 0.01, 0.495, 7.0567115424831529913e+7, 5.8627948154560737513e-1},
    {H2HeatNcr::Omukai2000, 280.0, 0.01, 0.495, 2.6126178437804661297e+7, 7.9285681401432453684e-1},
    {H2HeatNcr::Omukai2000, 300.0, 0.01, 0.495, 1.9659907414934091839e+7, 8.3570179987887532471e-1},
    {H2HeatNcr::Omukai2000, 350.0, 0.01, 0.495, 1.153276882667692328e+7, 8.9659748477508914569e-1},
    {H2HeatNcr::Omukai2000, 450.0, 0.01, 0.495, 6.0891507953567036807e+6, 9.4260345426741588311e-1},
    {H2HeatNcr::Omukai2000, 600.0, 0.01, 0.495, 3.6644361700935234426e+6, 9.6465098055343797776e-1},
    {H2HeatNcr::Omukai2000, 850.0, 0.01, 0.495, 2.3159623994184440202e+6, 9.7736460328274635112e-1},
    {H2HeatNcr::Omukai2000, 1000.0, 0.01, 0.495, 1.9052003464397921066e+6, 9.813041891879627409e-1},
    {H2HeatNcr::Omukai2000, 1500.0, 0.01, 0.495, 1.1206515495117931735e+6, 9.8891767871013877344e-1},
    {H2HeatNcr::Omukai2000, 3000.0, 0.01, 0.495, 3.288506629695754665e+5, 9.9672227219990519518e-1},
    {H2HeatNcr::Omukai2000, 4950.0, 0.01, 0.495, 1.2427366330504012916e+5, 9.9875880584439549648e-1},
    {H2HeatNcr::Omukai2000, 6000.0, 0.01, 0.495, 8.7930517674297345299e+4, 9.9912146732158909113e-1},
    {H2HeatNcr::Omukai2000, 50.0, 0.0, 0.5, 2.9829363336450911701e+9, 3.2436608861709967085e-2},
    {H2HeatNcr::Omukai2000, 100.0, 0.0, 0.5, 1.4580556516759495179e+9, 6.4182559777266793959e-2},
    {H2HeatNcr::Omukai2000, 130.0, 0.0, 0.5, 1.0384288302663360406e+9, 8.7840361506485166849e-2},
    {H2HeatNcr::Omukai2000, 150.0, 0.0, 0.5, 8.4576892650563883936e+8, 1.0573407224264920122e-1},
    {H2HeatNcr::Omukai2000, 200.0, 0.0, 0.5, 5.3322572420866348485e+8, 1.5792156916077454719e-1},
    {H2HeatNcr::Omukai2000, 300.0, 0.0, 0.5, 2.4586527089450096727e+8, 2.8912992548044214439e-1},
    {H2HeatNcr::Omukai2000, 1000.0, 0.0, 0.5, 1.056284609981771482e+7, 9.0446296859723178015e-1},
    {H2HeatNcr::Lique2015, 30.0, 0.95, 0.02, 6.3255111569359265311e+6, 9.4050805786769740075e-1},
    {H2HeatNcr::Lique2015, 50.0, 0.95, 0.02, 6.3253301574722440666e+6, 9.4050965891096536869e-1},
    {H2HeatNcr::Lique2015, 100.0, 0.95, 0.02, 6.3247691022055736417e+6, 9.4051462179874722851e-1},
    {H2HeatNcr::Lique2015, 110.0, 0.95, 0.02, 4.743029829431627079e+6, 9.5471746580984534e-1},
    {H2HeatNcr::Lique2015, 130.0, 0.95, 0.02, 2.8640319881428173506e+6, 9.7215710941145146255e-1},
    {H2HeatNcr::Lique2015, 150.0, 0.95, 0.02, 1.8591263753399184704e+6, 9.8174806282463843388e-1},
    {H2HeatNcr::Lique2015, 160.0, 0.95, 0.02, 1.5299220851017891574e+6, 9.8493131823917468016e-1},
    {H2HeatNcr::Lique2015, 190.0, 0.95, 0.02, 9.1052705822569106446e+5, 9.9097688730036744242e-1},
    {H2HeatNcr::Lique2015, 200.0, 0.95, 0.02, 7.7987103033092824034e+5, 9.9226163893287562785e-1},
    {H2HeatNcr::Lique2015, 230.0, 0.95, 0.02, 5.3081192644065340316e+5, 9.9471990809316198984e-1},
    {H2HeatNcr::Lique2015, 280.0, 0.95, 0.02, 3.0887083290618091877e+5, 9.9692080241416837596e-1},
    {H2HeatNcr::Lique2015, 300.0, 0.95, 0.02, 2.5544466330041273665e+5, 9.9745206193879741464e-1},
    {H2HeatNcr::Lique2015, 350.0, 0.95, 0.02, 1.8148781415647863741e+5, 9.9818840967411912505e-1},
    {H2HeatNcr::Lique2015, 450.0, 0.95, 0.02, 1.0806523225449266991e+5, 9.9892051422626361573e-1},
    {H2HeatNcr::Lique2015, 600.0, 0.95, 0.02, 6.5213077183570834152e+4, 9.9934829422555399092e-1},
    {H2HeatNcr::Lique2015, 850.0, 0.95, 0.02, 3.9082386432184761255e+4, 9.9960932881929867326e-1},
    {H2HeatNcr::Lique2015, 1000.0, 0.95, 0.02, 3.149278386485495396e+4, 9.996851713096704405e-1},
    {H2HeatNcr::Lique2015, 1500.0, 0.95, 0.02, 1.9271030947384566933e+4, 9.9980732682063417723e-1},
    {H2HeatNcr::Lique2015, 3000.0, 0.95, 0.02, 9.2535154207238872028e+3, 9.9990747340775524277e-1},
    {H2HeatNcr::Lique2015, 4950.0, 0.95, 0.02, 6.0620238942364776126e+3, 9.9993938343564825009e-1},
    {H2HeatNcr::Lique2015, 6000.0, 0.95, 0.02, 6.0138260055648830267e+3, 9.9993986535633719012e-1},
    {H2HeatNcr::Lique2015, 30.0, 0.01, 0.495, 5.3080342728428422083e+8, 1.5852799093136980313e-1},
    {H2HeatNcr::Lique2015, 50.0, 0.01, 0.495, 5.0102726358156765046e+8, 1.6638180338790675711e-1},
    {H2HeatNcr::Lique2015, 100.0, 0.01, 0.495, 4.2680359731157563555e+8, 1.8982406443374274546e-1},
    {H2HeatNcr::Lique2015, 110.0, 0.01, 0.495, 3.35220116286274893e+8, 2.2976879114250997512e-1},
    {H2HeatNcr::Lique2015, 130.0, 0.01, 0.495, 2.1606175278083328885e+8, 3.1639386645224043651e-1},
    {H2HeatNcr::Lique2015, 150.0, 0.01, 0.495, 1.4636994660796369198e+8, 4.0589366266789452595e-1},
    {H2HeatNcr::Lique2015, 160.0, 0.01, 0.495, 1.223942121682393654e+8, 4.4965198970353974231e-1},
    {H2HeatNcr::Lique2015, 190.0, 0.01, 0.495, 7.5407072177644049296e+7, 5.7010244090229551226e-1},
    {H2HeatNcr::Lique2015, 200.0, 0.01, 0.495, 6.5132393327222801864e+7, 6.0557470272862907664e-1},
    {H2HeatNcr::Lique2015, 230.0, 0.01, 0.495, 4.5019045096563190563e+7, 6.8956460121091986234e-1},
    {H2HeatNcr::Lique2015, 280.0, 0.01, 0.495, 2.6617012483694957354e+7, 7.8978328455567888348e-1},
    {H2HeatNcr::Lique2015, 300.0, 0.01, 0.495, 2.2107902018603688501e+7, 8.1894781866585955988e-1},
    {H2HeatNcr::Lique2015, 350.0, 0.01, 0.495, 1.5716485219599788341e+7, 8.641811044487396275e-1},
    {H2HeatNcr::Lique2015, 450.0, 0.01, 0.495, 9.2929712670118350698e+6, 9.1497192217138710616e-1},
    {H2HeatNcr::Lique2015, 600.0, 0.01, 0.495, 5.4642446483728538476e+6, 9.4818865230968912569e-1},
    {H2HeatNcr::Lique2015, 850.0, 0.01, 0.495, 3.0554351817948520021e+6, 9.7035153772913661282e-1},
    {H2HeatNcr::Lique2015, 1000.0, 0.01, 0.495, 2.3368296799934126157e+6, 9.7716531099018150631e-1},
    {H2HeatNcr::Lique2015, 1500.0, 0.01, 0.495, 1.1610529989047301829e+6, 9.8852272723063389926e-1},
    {H2HeatNcr::Lique2015, 3000.0, 0.01, 0.495, 3.0151355403521609375e+5, 9.9699392817364832333e-1},
    {H2HeatNcr::Lique2015, 4950.0, 0.01, 0.495, 1.1544846548966551093e+5, 9.9884684664295879153e-1},
    {H2HeatNcr::Lique2015, 6000.0, 0.01, 0.495, 8.4141104006023440568e+4, 9.9915929633728299476e-1},
    {H2HeatNcr::Lique2015, 50.0, 0.0, 0.5, 2.9829363336450911701e+9, 3.2436608861709967085e-2},
    {H2HeatNcr::Lique2015, 100.0, 0.0, 0.5, 1.4580556516759495179e+9, 6.4182559777266793959e-2},
    {H2HeatNcr::Lique2015, 130.0, 0.0, 0.5, 1.0384288302663360406e+9, 8.7840361506485166849e-2},
    {H2HeatNcr::Lique2015, 150.0, 0.0, 0.5, 8.4576892650563883936e+8, 1.0573407224264920122e-1},
    {H2HeatNcr::Lique2015, 200.0, 0.0, 0.5, 5.3322572420866348485e+8, 1.5792156916077454719e-1},
    {H2HeatNcr::Lique2015, 300.0, 0.0, 0.5, 2.4586527089450096727e+8, 2.8912992548044214439e-1},
    {H2HeatNcr::Lique2015, 1000.0, 0.0, 0.5, 1.056284609981771482e+7, 9.0446296859723178015e-1},
    {H2HeatNcr::Lique2015Extrap, 30.0, 0.95, 0.02, 2.3945366780238668956e+8, 2.9459101339925749568e-1},
    {H2HeatNcr::Lique2015Extrap, 50.0, 0.95, 0.02, 5.1273524755221658558e+7, 6.6105420734931477585e-1},
    {H2HeatNcr::Lique2015Extrap, 100.0, 0.95, 0.02, 6.3247691022055736417e+6, 9.4051462179874722851e-1},
    {H2HeatNcr::Lique2015Extrap, 110.0, 0.95, 0.02, 4.743029829431627079e+6, 9.5471746580984534e-1},
    {H2HeatNcr::Lique2015Extrap, 130.0, 0.95, 0.02, 2.8640319881428173506e+6, 9.7215710941145146255e-1},
    {H2HeatNcr::Lique2015Extrap, 150.0, 0.95, 0.02, 1.8591263753399184704e+6, 9.8174806282463843388e-1},
    {H2HeatNcr::Lique2015Extrap, 160.0, 0.95, 0.02, 1.5299220851017891574e+6, 9.8493131823917468016e-1},
    {H2HeatNcr::Lique2015Extrap, 190.0, 0.95, 0.02, 9.1052705822569106446e+5, 9.9097688730036744242e-1},
    {H2HeatNcr::Lique2015Extrap, 200.0, 0.95, 0.02, 7.7987103033092824034e+5, 9.9226163893287562785e-1},
    {H2HeatNcr::Lique2015Extrap, 230.0, 0.95, 0.02, 5.3081192644065340316e+5, 9.9471990809316198984e-1},
    {H2HeatNcr::Lique2015Extrap, 280.0, 0.95, 0.02, 3.0887083290618091877e+5, 9.9692080241416837596e-1},
    {H2HeatNcr::Lique2015Extrap, 300.0, 0.95, 0.02, 2.5544466330041273665e+5, 9.9745206193879741464e-1},
    {H2HeatNcr::Lique2015Extrap, 350.0, 0.95, 0.02, 1.8148781415647863741e+5, 9.9818840967411912505e-1},
    {H2HeatNcr::Lique2015Extrap, 450.0, 0.95, 0.02, 1.0806523225449266991e+5, 9.9892051422626361573e-1},
    {H2HeatNcr::Lique2015Extrap, 600.0, 0.95, 0.02, 6.5213077183570834152e+4, 9.9934829422555399092e-1},
    {H2HeatNcr::Lique2015Extrap, 850.0, 0.95, 0.02, 3.9082386432184761255e+4, 9.9960932881929867326e-1},
    {H2HeatNcr::Lique2015Extrap, 1000.0, 0.95, 0.02, 3.149278386485495396e+4, 9.996851713096704405e-1},
    {H2HeatNcr::Lique2015Extrap, 1500.0, 0.95, 0.02, 1.9271030947384566933e+4, 9.9980732682063417723e-1},
    {H2HeatNcr::Lique2015Extrap, 3000.0, 0.95, 0.02, 9.2535154207238872028e+3, 9.9990747340775524277e-1},
    {H2HeatNcr::Lique2015Extrap, 4950.0, 0.95, 0.02, 6.0620238942364776126e+3, 9.9993938343564825009e-1},
    {H2HeatNcr::Lique2015Extrap, 6000.0, 0.95, 0.02, 6.0138260055648830267e+3, 9.9993986535633719012e-1},
    {H2HeatNcr::Lique2015Extrap, 30.0, 0.01, 0.495, 3.7908778122000872981e+9, 2.5701141188871013589e-2},
    {H2HeatNcr::Lique2015Extrap, 50.0, 0.01, 0.495, 1.8620452429214848275e+9, 5.0967224308803413464e-2},
    {H2HeatNcr::Lique2015Extrap, 100.0, 0.01, 0.495, 4.2680359731157563555e+8, 1.8982406443374274546e-1},
    {H2HeatNcr::Lique2015Extrap, 110.0, 0.01, 0.495, 3.35220116286274893e+8, 2.2976879114250997512e-1},
    {H2HeatNcr::Lique2015Extrap, 130.0, 0.01, 0.495, 2.1606175278083328885e+8, 3.1639386645224043651e-1},
    {H2HeatNcr::Lique2015Extrap, 150.0, 0.01, 0.495, 1.4636994660796369198e+8, 4.0589366266789452595e-1},
    {H2HeatNcr::Lique2015Extrap, 160.0, 0.01, 0.495, 1.223942121682393654e+8, 4.4965198970353974231e-1},
    {H2HeatNcr::Lique2015Extrap, 190.0, 0.01, 0.495, 7.5407072177644049296e+7, 5.7010244090229551226e-1},
    {H2HeatNcr::Lique2015Extrap, 200.0, 0.01, 0.495, 6.5132393327222801864e+7, 6.0557470272862907664e-1},
    {H2HeatNcr::Lique2015Extrap, 230.0, 0.01, 0.495, 4.5019045096563190563e+7, 6.8956460121091986234e-1},
    {H2HeatNcr::Lique2015Extrap, 280.0, 0.01, 0.495, 2.6617012483694957354e+7, 7.8978328455567888348e-1},
    {H2HeatNcr::Lique2015Extrap, 300.0, 0.01, 0.495, 2.2107902018603688501e+7, 8.1894781866585955988e-1},
    {H2HeatNcr::Lique2015Extrap, 350.0, 0.01, 0.495, 1.5716485219599788341e+7, 8.641811044487396275e-1},
    {H2HeatNcr::Lique2015Extrap, 450.0, 0.01, 0.495, 9.2929712670118350698e+6, 9.1497192217138710616e-1},
    {H2HeatNcr::Lique2015Extrap, 600.0, 0.01, 0.495, 5.4642446483728538476e+6, 9.4818865230968912569e-1},
    {H2HeatNcr::Lique2015Extrap, 850.0, 0.01, 0.495, 3.0554351817948520021e+6, 9.7035153772913661282e-1},
    {H2HeatNcr::Lique2015Extrap, 1000.0, 0.01, 0.495, 2.3368296799934126157e+6, 9.7716531099018150631e-1},
    {H2HeatNcr::Lique2015Extrap, 1500.0, 0.01, 0.495, 1.1610529989047301829e+6, 9.8852272723063389926e-1},
    {H2HeatNcr::Lique2015Extrap, 3000.0, 0.01, 0.495, 3.0151355403521609375e+5, 9.9699392817364832333e-1},
    {H2HeatNcr::Lique2015Extrap, 4950.0, 0.01, 0.495, 1.1544846548966551093e+5, 9.9884684664295879153e-1},
    {H2HeatNcr::Lique2015Extrap, 6000.0, 0.01, 0.495, 8.4141104006023440568e+4, 9.9915929633728299476e-1},
    {H2HeatNcr::Lique2015Extrap, 50.0, 0.0, 0.5, 2.9829363336450911701e+9, 3.2436608861709967085e-2},
    {H2HeatNcr::Lique2015Extrap, 100.0, 0.0, 0.5, 1.4580556516759495179e+9, 6.4182559777266793959e-2},
    {H2HeatNcr::Lique2015Extrap, 130.0, 0.0, 0.5, 1.0384288302663360406e+9, 8.7840361506485166849e-2},
    {H2HeatNcr::Lique2015Extrap, 150.0, 0.0, 0.5, 8.4576892650563883936e+8, 1.0573407224264920122e-1},
    {H2HeatNcr::Lique2015Extrap, 200.0, 0.0, 0.5, 5.3322572420866348485e+8, 1.5792156916077454719e-1},
    {H2HeatNcr::Lique2015Extrap, 300.0, 0.0, 0.5, 2.4586527089450096727e+8, 2.8912992548044214439e-1},
    {H2HeatNcr::Lique2015Extrap, 1000.0, 0.0, 0.5, 1.056284609981771482e+7, 9.0446296859723178015e-1},
    {H2HeatNcr::Lique2015L20, 30.0, 0.95, 0.02, 1.4416333695393846481e+7, 8.7400108682232476727e-1},
    {H2HeatNcr::Lique2015L20, 50.0, 0.95, 0.02, 1.4415393582966151913e+7, 8.7400826819239927928e-1},
    {H2HeatNcr::Lique2015L20, 100.0, 0.95, 0.02, 1.441247989535023559e+7, 8.7403052614074171496e-1},
    {H2HeatNcr::Lique2015L20, 110.0, 0.95, 0.02, 1.0471728349570032879e+7, 9.0520897512860547272e-1},
    {H2HeatNcr::Lique2015L20, 130.0, 0.95, 0.02, 5.9822276689429854645e+6, 9.435544260531144084e-1},
    {H2HeatNcr::Lique2015L20, 150.0, 0.95, 0.02, 3.7030714403869778905e+6, 9.6429159340265380739e-1},
    {H2HeatNcr::Lique2015L20, 160.0, 0.95, 0.02, 2.9827443368854702106e+6, 9.7103646483601101124e-1},
    {H2HeatNcr::Lique2015L20, 190.0, 0.95, 0.02, 1.6767006299314146641e+6, 9.8350949018267189547e-1},
    {H2HeatNcr::Lique2015L20, 200.0, 0.95, 0.02, 1.4118458835912345211e+6, 9.8607809697880989106e-1},
    {H2HeatNcr::Lique2015L20, 230.0, 0.95, 0.02, 9.5634836688273048891e+5, 9.9052711015846877902e-1},
    {H2HeatNcr::Lique2015L20, 280.0, 0.95, 0.02, 5.5272740169123133539e+5, 9.945031088069528105e-1},
    {H2HeatNcr::Lique2015L20, 300.0, 0.95, 0.02, 4.5603593423111803853e+5, 9.9546034312433265637e-1},
    {H2HeatNcr::Lique2015L20, 350.0, 0.95, 0.02, 3.261383287187283793e+5, 9.9674921875643079471e-1},
    {H2HeatNcr::Lique2015L20, 450.0, 0.95, 0.02, 1.9693309742044744763e+5, 9.9803453966770648137e-1},
    {H2HeatNcr::Lique2015L20, 600.0, 0.95, 0.02, 1.2137383279155095458e+5, 9.9878773304694907371e-1},
    {H2HeatNcr::Lique2015L20, 850.0, 0.95, 0.02, 7.4182920960927160903e+4, 9.9925872069303311534e-1},
    {H2HeatNcr::Lique2015L20, 1000.0, 0.95, 0.02, 6.0014003250946694089e+4, 9.9940021991952752634e-1},
    {H2HeatNcr::Lique2015L20, 1500.0, 0.95, 0.02, 3.6325083257752052268e+4, 9.9963688107067588112e-1},
    {H2HeatNcr::Lique2015L20, 3000.0, 0.95, 0.02, 1.6333887522362247223e+4, 9.9983668780000743461e-1},
    {H2HeatNcr::Lique2015L20, 4950.0, 0.95, 0.02, 1.0195327841760131369e+4, 9.9989805711499373642e-1},
    {H2HeatNcr::Lique2015L20, 6000.0, 0.95, 0.02, 1.0101164978111025667e+4, 9.9989899855254172778e-1},
    {H2HeatNcr::Lique2015L20, 30.0, 0.01, 0.495, 1.0526345005676173166e+9, 8.6757770959271813272e-2},
    {H2HeatNcr::Lique2015L20, 50.0, 0.01, 0.495, 9.4165492750943310293e+8, 9.6001081892923135923e-2},
    {H2HeatNcr::Lique2015L20, 100.0, 0.01, 0.495, 7.0969357623771755799e+8, 1.2350351161812977854e-1},
    {H2HeatNcr::Lique2015L20, 110.0, 0.01, 0.495, 5.6528976865639015096e+8, 1.5031044322530104729e-1},
    {H2HeatNcr::Lique2015L20, 130.0, 0.01, 0.495, 3.6865599959929583107e+8, 2.133761225408416874e-1},
    {H2HeatNcr::Lique2015L20, 150.0, 0.01, 0.495, 2.492134094663333057e+8, 2.8635784677575710932e-1},
    {H2HeatNcr::Lique2015L20, 160.0, 0.01, 0.495, 2.0750778115231777801e+8, 3.2519502311542164411e-1},
    {H2HeatNcr::Lique2015L20, 190.0, 0.01, 0.495, 1.2533425111086480972e+8, 4.4378517472161762504e-1},
    {H2HeatNcr::Lique2015L20, 200.0, 0.01, 0.495, 1.0739354497025161577e+8, 4.821750841586893636e-1},
    {H2HeatNcr::Lique2015L20, 230.0, 0.01, 0.495, 7.4688138146377207045e+7, 5.7244871381138973555e-1},
    {H2HeatNcr::Lique2015L20, 280.0, 0.01, 0.495, 4.437683298295776554e+7, 6.9263189899590050723e-1},
    {H2HeatNcr::Lique2015L20, 300.0, 0.01, 0.495, 3.6890717661397961096e+7, 7.3050972124605322805e-1},
    {H2HeatNcr::Lique2015L20, 350.0, 0.01, 0.495, 2.6383170388802085453e+7, 7.9124459128824235698e-1},
    {H2HeatNcr::Lique2015L20, 450.0, 0.01, 0.495, 1.5710330600643858843e+7, 8.6422707014064619532e-1},
    {H2HeatNcr::Lique2015L20, 600.0, 0.01, 0.495, 9.2318946578516233098e+6, 9.1548352533141718432e-1},
    {H2HeatNcr::Lique2015L20, 850.0, 0.01, 0.495, 5.0038577453339823895e+6, 9.5234596277910239954e-1},
    {H2HeatNcr::Lique2015L20, 1000.0, 0.01, 0.495, 3.7163318158865487781e+6, 9.6416830646803392992e-1},
    {H2HeatNcr::Lique2015L20, 1500.0, 0.01, 0.495, 1.6533210623555046609e+6, 9.8373569062892361931e-1},
    {H2HeatNcr::Lique2015L20, 3000.0, 0.01, 0.495, 3.5417046022232252101e+5, 9.964707948000755374e-1},
    {H2HeatNcr::Lique2015L20, 4950.0, 0.01, 0.495, 1.2566125691079338167e+5, 9.9874496452424557555e-1},
    {H2HeatNcr::Lique2015L20, 6000.0, 0.01, 0.495, 8.9473173165769373038e+4, 9.9910606809758134137e-1},
    {H2HeatNcr::Lique2015L20, 50.0, 0.0, 0.5, 2.9829363336450911701e+9, 3.2436608861709967085e-2},
    {H2HeatNcr::Lique2015L20, 100.0, 0.0, 0.5, 1.4580556516759495179e+9, 6.4182559777266793959e-2},
    {H2HeatNcr::Lique2015L20, 130.0, 0.0, 0.5, 1.0384288302663360406e+9, 8.7840361506485166849e-2},
    {H2HeatNcr::Lique2015L20, 150.0, 0.0, 0.5, 8.4576892650563883936e+8, 1.0573407224264920122e-1},
    {H2HeatNcr::Lique2015L20, 200.0, 0.0, 0.5, 5.3322572420866348485e+8, 1.5792156916077454719e-1},
    {H2HeatNcr::Lique2015L20, 300.0, 0.0, 0.5, 2.4586527089450096727e+8, 2.8912992548044214439e-1},
    {H2HeatNcr::Lique2015L20, 1000.0, 0.0, 0.5, 1.056284609981771482e+7, 9.0446296859723178015e-1},
};

void check_literals() {
  double worst_n = 0.0, worst_f = 0.0;
  int n_bad = 0, n_pts = 0;
  for (const Literal& L : kLiterals) {
    const double n = arche::h2_formation_heating_ncr(L.T_K, L.yH, L.yH2, L.c);
    const double f = 1.0 / (1.0 + n / kNHf);
    const double dn = rel_diff(n, L.n_cr);
    const double df = rel_diff(f, L.f);
    worst_n = std::max(worst_n, dn);
    worst_f = std::max(worst_f, df);
    ++n_pts;
    if (!(dn <= kTol) || !(df <= kTol)) {
      ++n_bad;
      std::printf("      %s T=%g yH=%g yH2=%g: n_cr %.17g vs %.17g (%.2e), "
                  "f %.17g vs %.17g (%.2e)\n",
                  arche::h2heat_ncr_name(L.c), L.T_K, L.yH, L.yH2, n, L.n_cr,
                  dn, f, L.f, df);
    }
  }
  char buf[200];
  std::snprintf(buf, sizeof(buf),
                "%d (choice, T, y) points: n_cr and f within %.0e of the "
                "literals (max rel diff n_cr %.2e, f %.2e)",
                n_pts, kTol, worst_n, worst_f);
  check(n_bad == 0 && n_pts == 196, buf);
}

void check_edges() {
  namespace t = arche::h2heat;
  using arche::lique2015_log10_gamma_H;
  constexpr int kN = t::kNNode;
  // Exactly at 100 K (log10(100) == 2 in IEEE double) the first node.
  check(bit_eq(lique2015_log10_gamma_H(100.0, H2HeatNcr::Lique2015),
               t::kLog10Leff[0]) &&
            bit_eq(lique2015_log10_gamma_H(100.0, H2HeatNcr::Lique2015Extrap),
                   t::kLog10Leff[0]) &&
            bit_eq(lique2015_log10_gamma_H(100.0, H2HeatNcr::Lique2015L20),
                   t::kLog10L20[0]),
        "T = 100 K: every Lique table returns its first node exactly");
  // Below 100 K: held (lique2015, lique2015_l20) or extrapolated.
  bool held = true;
  for (const double T : {1.0, 10.0, 50.0, 99.999})
    held = held &&
           bit_eq(lique2015_log10_gamma_H(T, H2HeatNcr::Lique2015),
                  t::kLog10Leff[0]) &&
           bit_eq(lique2015_log10_gamma_H(T, H2HeatNcr::Lique2015L20),
                  t::kLog10L20[0]);
  check(held, "T < 100 K: lique2015 and lique2015_l20 hold the 100 K value");
  // Extrapolation: log gamma(50 K) = L0 - slope * log10(2), slope from the
  // 100 and 200 K nodes: (-11.8697718012 + 12.7788436427) / log10(2) = 3.0199.
  const double slope =
      (-11.8697718012 - -12.7788436427) / (std::log10(200.0) - 2.0);
  const double expect50 = -12.7788436427 + slope * (std::log10(50.0) - 2.0);
  const double got50 = lique2015_log10_gamma_H(50.0, H2HeatNcr::Lique2015Extrap);
  check(std::abs(got50 - expect50) <= 1.0e-13 * std::abs(expect50) &&
            got50 < t::kLog10Leff[0],
        "T = 50 K: lique2015_extrap follows the 100-200 K power law (slope " +
            std::to_string(slope) + ") below the 100 K node");
  // At and above 5000 K: the last node, exactly; just below 5000 K the last
  // interval.
  bool last_ok = true;
  for (const H2HeatNcr c : {H2HeatNcr::Lique2015, H2HeatNcr::Lique2015Extrap,
                            H2HeatNcr::Lique2015L20}) {
    const double g_last = (c == H2HeatNcr::Lique2015L20)
                              ? t::kLog10L20[kN - 1]
                              : t::kLog10Leff[kN - 1];
    for (const double T : {5000.0, 5000.0001, 1.0e4, 1.0e6})
      last_ok = last_ok && bit_eq(lique2015_log10_gamma_H(T, c), g_last);
    const double below = lique2015_log10_gamma_H(std::nextafter(5000.0, 0.0), c);
    last_ok = last_ok && below <= g_last && g_last - below < 1.0e-12;
  }
  check(last_ok, "T >= 5000 K: every Lique table holds its last node exactly");
  // The 50 nodes: kLog10T is std::log10 of the node temperature to 1 ulp (the
  // literals are a C library's log10), and every node returns its table value
  // exactly.
  bool grid_ok = true, nodes_ok = true;
  int grid_ulp = 0;
  for (int i = 0; i < kN; ++i) {
    const double T = 100.0 * (i + 1);
    grid_ok = grid_ok && within_1ulp(std::log10(T), t::kLog10T[i]);
    grid_ulp += !bit_eq(std::log10(T), t::kLog10T[i]);
    for (const H2HeatNcr c : {H2HeatNcr::Lique2015, H2HeatNcr::Lique2015Extrap,
                              H2HeatNcr::Lique2015L20}) {
      const double g = (c == H2HeatNcr::Lique2015L20) ? t::kLog10L20[i]
                                                      : t::kLog10Leff[i];
      nodes_ok = nodes_ok && bit_eq(lique2015_log10_gamma_H(T, c), g);
    }
  }
  check(grid_ok, "kLog10T within 1 ulp of std::log10(100, 200, ..., 5000 K) (" +
                     std::to_string(grid_ulp) + " of 50 differ by 1 ulp here)");
  check(nodes_ok, "the 50 nodes return their table values exactly");
  // The direct interval index i = floor(T/100) - 1 against a search for the
  // interval lT[i] <= log10 T < lT[i + 1]: equal within 1e-12 dex next to the
  // nodes (a few ulp, 1e-9 to 1e-6 relative) and on a log grid.  A wrong
  // interval would differ by >= 1e-6 dex there.
  auto reference = [](double T_K, H2HeatNcr c) {
    const std::array<double, kN>& g =
        (c == H2HeatNcr::Lique2015L20) ? t::kLog10L20 : t::kLog10Leff;
    const std::array<double, kN>& lT = t::kLog10T;
    const double x = std::log10(T_K);
    std::size_t i = 0;
    while (i + 2 < static_cast<std::size_t>(kN) && x >= lT[i + 1]) ++i;
    return g[i] + (g[i + 1] - g[i]) / (lT[i + 1] - lT[i]) * (x - lT[i]);
  };
  long n = 0, bad = 0;
  double worst = 0.0;
  auto probe = [&](double T) {
    if (!(T > 100.0 && T < 5000.0)) return;
    for (const H2HeatNcr c : {H2HeatNcr::Lique2015, H2HeatNcr::Lique2015Extrap,
                              H2HeatNcr::Lique2015L20}) {
      ++n;
      const double d = std::abs(lique2015_log10_gamma_H(T, c) - reference(T, c));
      worst = std::max(worst, d);
      if (!(d <= 1.0e-12)) ++bad;
    }
  };
  for (int i = 0; i < kN; ++i) {
    const double Tn = 100.0 * (i + 1);
    double up = Tn, dn = Tn;
    for (int k = 0; k < 8; ++k) {
      up = std::nextafter(up, 1.0e9);
      dn = std::nextafter(dn, 0.0);
      probe(up);
      probe(dn);
    }
    for (const double r : {1.0e-9, 1.0e-8, 1.0e-7, 1.0e-6}) {
      probe(Tn * (1.0 + r));
      probe(Tn * (1.0 - r));
    }
  }
  for (double lT = 2.0; lT <= 3.7; lT += 1.0e-4) probe(std::pow(10.0, lT));
  char buf[200];
  std::snprintf(buf, sizeof(buf),
                "direct interval index == search of the grid within 1e-12 dex "
                "at %ld (T, choice) points (%ld differ, max %.2e dex)",
                n, bad, worst);
  check(bad == 0 && n > 10000, buf);
  // Omukai2000 has no table; NaN temperature gives NaN.
  check(std::isnan(lique2015_log10_gamma_H(200.0, H2HeatNcr::Omukai2000)) &&
            std::isnan(lique2015_log10_gamma_H(
                std::numeric_limits<double>::quiet_NaN(), H2HeatNcr::Lique2015)),
        "lique2015_log10_gamma_H is NaN for omukai2000 (no table) and for "
        "T = NaN");
}

// The expression of solve/chemreact.h before the choice existed, verbatim.
double ncr_before(double T_K, double yH, double yH2) {
  double denom_cr = 1.6 * yH * std::exp(-std::pow(400.0 / T_K, 2.0)) +
                    1.4 * yH2 * std::exp(-12000.0 / (T_K + 1200.0));
  double n_cr =
      (denom_cr > 1.0e-30) ? 1.0e6 / std::sqrt(T_K) / denom_cr : 1.0e50;
  return n_cr;
}

void check_default_bits() {
  long n = 0, diff = 0;
  const std::array<std::array<double, 2>, 6> ys = {{{0.95, 0.02},
                                                    {0.0, 0.5},
                                                    {0.01, 0.495},
                                                    {1.0, 0.0},
                                                    {0.0, 0.0},
                                                    {1.0e-12, 1.0e-20}}};
  for (double lT = 0.5; lT <= 5.5; lT += 0.01) {
    const double T = std::pow(10.0, lT);
    for (const auto& y : ys) {
      ++n;
      if (!bit_eq(arche::h2_formation_heating_ncr(T, y[0], y[1],
                                                  H2HeatNcr::Omukai2000),
                  ncr_before(T, y[0], y[1])))
        ++diff;
    }
  }
  check(diff == 0 && n > 3000,
        "omukai2000 == the previous kernel expression bit for bit at " +
            std::to_string(n) + " (T, y) points (" + std::to_string(diff) +
            " differ)");
  bool zero_ok = true;
  for (const H2HeatNcr c : {H2HeatNcr::Omukai2000, H2HeatNcr::Lique2015,
                            H2HeatNcr::Lique2015Extrap,
                            H2HeatNcr::Lique2015L20})
    for (const double T : {10.0, 50.0, 100.0, 1000.0, 1.0e4})
      zero_ok = zero_ok &&
                arche::h2_formation_heating_ncr(T, 0.0, 0.0, c) == 1.0e50;
  check(zero_ok,
        "y(H) = y(H2) = 0: n_cr = 1e50 cm^-3 (f = 0) for all four choices at "
        "T = 10, 50, 100, 1000, 1e4 K");
}

// [e] compute_chemistry_cooling with only the H- channel: k_rxn all 0 but
// H- + H -> H2 + e-, dy = 0.  Then dyHp = 0 and Lambda_chem =
// -k y(H-) y(H) 3.53 f nH 1.60219e-12 / ((1 + 4 yHe) m_p).
void check_wiring() {
  using Model = arche::Nakauchi2019;
  using Sp = Model::Sp;
  using cidx = Model::cooling::rate_idx;
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;
  std::array<double, N_sp> y{};
  std::array<double, N_sp> dy{};
  auto k = std::make_unique<std::array<double, 2 * N_react>>();
  k->fill(0.0);
  const double kHm = 1.3e-9;  // [cm^3 s^-1], any positive value
  (*k)[cidx::Hm_H_to_H2_e] = kHm;
  y[Sp::H] = 0.95;
  y[Sp::H2] = 0.02;
  y[Sp::Hm] = 1.0e-9;
  const double yHe = arche::abundance_ref::yHe, dt = 1.0e10;
  long bad = 0, n = 0;
  double worst = 0.0;
  for (const H2HeatNcr c : {H2HeatNcr::Omukai2000, H2HeatNcr::Lique2015,
                            H2HeatNcr::Lique2015Extrap,
                            H2HeatNcr::Lique2015L20})
    for (const double T : {50.0, 100.0, 150.0, 300.0, 1000.0})
      for (const double nH : {1.0e4, 1.0e8, 1.0e12}) {
        double Lambda = 0.0;
        arche::compute_chemistry_cooling<Model>(y, dy, *k, nH, T, dt, c,
                                                nullptr,
                                                arche::kMassPerHConstant,
                                                Lambda);
        const double per_f = kHm * y[Sp::Hm] * y[Sp::H] * 3.53 * nH *
                             1.60219e-12 /
                             ((1.0 + 4.0 * yHe) * arche::phys::m_p);
        const double f_got = -Lambda / per_f;
        const double f_exp =
            1.0 / (1.0 + arche::h2_formation_heating_ncr(T, y[Sp::H],
                                                         y[Sp::H2], c) /
                             nH);
        const double d = rel_diff(f_got, f_exp);
        worst = std::max(worst, d);
        ++n;
        if (!(d <= 1.0e-13)) ++bad;
      }
  char buf[200];
  std::snprintf(buf, sizeof(buf),
                "compute_chemistry_cooling uses the chosen n_cr: f from "
                "Lambda_chem == 1/(1 + n_cr/nH) at %ld points (max rel diff "
                "%.2e)",
                n, worst);
  check(bad == 0, buf);
  // The choice changes the heating where the H term matters (100 K, 1e8).
  double L_om = 0.0, L_li = 0.0;
  arche::compute_chemistry_cooling<Model>(y, dy, *k, 1.0e8, 100.0, dt,
                                          H2HeatNcr::Omukai2000, nullptr,
                                          arche::kMassPerHConstant, L_om);
  arche::compute_chemistry_cooling<Model>(y, dy, *k, 1.0e8, 100.0, dt,
                                          H2HeatNcr::Lique2015, nullptr,
                                          arche::kMassPerHConstant, L_li);
  check(L_li < L_om * 100.0 && L_li < 0.0,
        "T = 100 K, nH = 1e8: lique2015 heating > 100 x omukai2000 heating "
        "(f 0.941 vs 0.0029)");
}

// The kernel of solve/chemreact.h before the choice existed, verbatim except
// for the name, the merge of its two overloads, the arche:: qualification and
// the recombination rule below (the net radiative recombinations of H+, He+ and
// He++ leave the ion changes of the heat), written out here as in the new kernel.
template <class Model>
double chemistry_cooling_before(
    const std::array<double, Model::N_sp>& y,
    const std::array<double, Model::N_sp>& dy,
    const std::array<double, 2 * Model::N_react>& k_rxn, double nH, double T_K,
    double dt, double mH) {
  using Sp = typename Model::Sp;
  constexpr int N_react = Model::N_react;
  constexpr double m_p = arche::phys::m_p;
  double exp_H = 0.0, exp_H2 = 0.0, sqrt_T = 0.0;
  if (nH < 1.0e13) {
    exp_H = std::exp(-std::pow(400.0 / T_K, 2.0));
    exp_H2 = std::exp(-12000.0 / (T_K + 1200.0));
    sqrt_T = std::sqrt(T_K);
  }

  double L_H2 = 0.0;
  double dyHp = dy[Sp::Hp];
  double dyHep = 0.0;
  double dyHepp = 0.0;
  if constexpr (Model::cooling::has_he_ion) {
    dyHep = dy[Sp::Hep];
  }
  if constexpr (Model::cooling::has_he_pp) {
    dyHepp = dy[Sp::Hepp];
  }

  if (nH < 1.0e13) {
    double denom_cr = 1.6 * y[Sp::H] * exp_H + 1.4 * y[Sp::H2] * exp_H2;
    double n_cr = (denom_cr > 1.0e-30) ? 1.0e6 / sqrt_T / denom_cr : 1.0e50;
    double crit = 1.0 / (1.0 + n_cr / nH);

    using cidx = typename Model::cooling::rate_idx;
    double rtHm = k_rxn[cidx::Hm_H_to_H2_e] * y[Sp::Hm] * y[Sp::H];
    double rtH2p = k_rxn[cidx::H2p_H_to_H2_Hp] * y[Sp::H2p] * y[Sp::H];
    double rt3b_sum =
        k_rxn[cidx::three_H] * y[Sp::H] * y[Sp::H] * y[Sp::H] +
        k_rxn[cidx::H2H2_dis + N_react] * y[Sp::H] * y[Sp::H] * y[Sp::H2];
    if constexpr (Model::cooling::has_h2_he_cool)
      rt3b_sum +=
          k_rxn[cidx::H2_He_dis + N_react] * y[Sp::H] * y[Sp::H] * y[Sp::He];
    double rt3b = rt3b_sum * nH;
    double rtdis = k_rxn[cidx::three_H + N_react] * y[Sp::H2] * y[Sp::H] +
                   k_rxn[cidx::H2H2_dis] * y[Sp::H2] * y[Sp::H2];
    if constexpr (Model::cooling::has_h2_he_cool)
      rtdis += k_rxn[cidx::H2_He_dis] * y[Sp::H2] * y[Sp::He];

    if constexpr (Model::has_grain) {
      using gh2 = typename Model::cooling::grain_H2;
      double rtgrain;
      if constexpr (gh2::has_surface)
        rtgrain = k_rxn[gh2::two_H] * y[Sp::H] +
                  k_rxn[gh2::surface_grgr] * y[Sp::H_p] * y[Sp::H_p] +
                  k_rxn[gh2::surface_grdust] * y[Sp::H_p] * y[Sp::H_c] +
                  k_rxn[gh2::H_dust_3body] * y[Sp::H] * y[Sp::H_c] * nH +
                  k_rxn[gh2::H_gr_3body] * y[Sp::H] * y[Sp::H_p] * nH;
      else
        rtgrain = arche::grain_h2_hd(2.0 * k_rxn[gh2::two_H] * y[Sp::H] * nH,
                                     k_rxn[gh2::two_D] * y[Sp::D] * nH)
                      .R_H2 /
                  nH;

      L_H2 = -(rtgrain * (0.2 + 4.2 * crit) + rtHm * 3.53 * crit +
               rtH2p * 1.83 * crit + (rt3b * crit - rtdis) * 4.48) *
             nH * 1.60219e-12;
    } else {
      L_H2 = -(rtHm * 3.53 * crit + rtH2p * 1.83 * crit +
               (rt3b * crit - rtdis) * 4.48) *
             nH * 1.60219e-12;
    }

    if constexpr (Model::cooling::has_cr_loss) {
      using Hp = typename Model::cooling::Hp_producers;
      double h2_cr_loss = k_rxn[Hp::H2_CR_ch1];
      if constexpr (Hp::H2_CR_ch2 >= 0) h2_cr_loss += k_rxn[Hp::H2_CR_ch2];
      dyHp =
          dy[Sp::Hp] + (k_rxn[cidx::Hp_rec_caseB] * y[Sp::Hp] * y[Sp::e] * nH -
                        k_rxn[cidx::Hp_rec_caseB + N_react] * y[Sp::H] -
                        (k_rxn[Hp::H_CR] + k_rxn[Hp::H_CRph]) * y[Sp::H] -
                        h2_cr_loss * y[Sp::H2]) *
                           dt;
    } else {
      dyHp = dy[Sp::Hp] +
             (k_rxn[cidx::Hp_rec_caseB] * y[Sp::Hp] * y[Sp::e] * nH -
              k_rxn[cidx::Hp_rec_caseB + N_react] * y[Sp::H]) *
                 dt;
    }
    if constexpr (Model::cooling::has_he_ion) {
      if constexpr (Model::cooling::has_cr_loss) {
        using Hep = typename Model::cooling::Hep_producers;
        dyHep = dy[Sp::Hep] +
                (k_rxn[cidx::Hep_rec] * y[Sp::Hep] * y[Sp::e] * nH -
                 k_rxn[cidx::Hep_rec + N_react] * y[Sp::He] -
                 (k_rxn[Hep::He_CR] + k_rxn[Hep::He_CRph]) * y[Sp::He]) *
                    dt;
      } else {
        dyHep = dy[Sp::Hep] +
                (k_rxn[cidx::Hep_rec] * y[Sp::Hep] * y[Sp::e] * nH -
                 k_rxn[cidx::Hep_rec + N_react] * y[Sp::He]) *
                    dt;
      }
    }
    if constexpr (Model::cooling::has_he_pp) {
      const double rec = (k_rxn[cidx::Hepp_rec_caseB] * y[Sp::Hepp] * y[Sp::e] * nH -
                          k_rxn[cidx::Hepp_rec_caseB + N_react] * y[Sp::Hep]) *
                         dt;
      dyHepp += rec;
      dyHep -= rec;
    }

  } else {
    double dyH2 = dy[Sp::H2];
    L_H2 = -7.18e-12 * dyH2 / dt;
    constexpr double L_H2_max = 1.0e20;
    L_H2 = std::max(-L_H2_max, std::min(L_H2, L_H2_max));
  }

  return ((2.18e-11 * dyHp + 3.94e-11 * dyHep + 12.66e-11 * dyHepp) / dt +
          L_H2) /
         (mH * m_p);
}

// Deterministic pseudo-random numbers in [0, 1) (64-bit LCG, Knuth MMIX).
struct Lcg {
  unsigned long long s;
  double next() {
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(s >> 11) * (1.0 / 9007199254740992.0);
  }
};

// [d] compute_chemistry_cooling with Omukai2000 against the previous kernel:
// every rate coefficient log-uniform in [1e-20, 1e-8], every abundance in
// [1e-12, 1], dy signed in [-1e-6, 1e-6]; 4 nH (two above 1e13 cm^-3) x 5 T
// x 20 draws.
template <class Model>
void check_default_kernel(const char* nm) {
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;
  Lcg rng{20261119ULL};
  auto y = std::make_unique<std::array<double, N_sp>>();
  auto dy = std::make_unique<std::array<double, N_sp>>();
  auto k = std::make_unique<std::array<double, 2 * N_react>>();
  long n = 0, diff = 0;
  for (const double nH : {1.0e2, 1.0e8, 2.0e13, 1.0e16})
    for (const double T : {20.0, 90.0, 400.0, 2000.0, 8000.0})
      for (int draw = 0; draw < 20; ++draw) {
        for (double& v : *k) v = std::pow(10.0, -20.0 + 12.0 * rng.next());
        for (double& v : *y) v = std::pow(10.0, -12.0 + 12.0 * rng.next());
        for (double& v : *dy) v = 2.0e-6 * (rng.next() - 0.5);
        const double dt = 1.0e10, mH = arche::kMassPerHConstant;
        double L_new = 0.0;
        arche::compute_chemistry_cooling<Model>(*y, *dy, *k, nH, T, dt,
                                                H2HeatNcr::Omukai2000, nullptr,
                                                mH, L_new);
        const double L_old =
            chemistry_cooling_before<Model>(*y, *dy, *k, nH, T, dt, mH);
        ++n;
        if (!bit_eq(L_new, L_old) || !std::isfinite(L_new)) ++diff;
      }
  check(diff == 0 && n == 400,
        std::string(nm) +
            ": compute_chemistry_cooling(omukai2000) == the previous kernel "
            "bit for bit at " +
            std::to_string(n) + " points (" + std::to_string(diff) +
            " differ)");
}

// [e] Nakauchi2021_Minimal with only the grain channel: k_rxn all 0 but the
// grain H2 and HD formation coefficients, dy = 0, y(D) = y(H) and k(HD) =
// 2 k(H2), so that a = b in grain_h2_hd and R_H2 = a / 5 (not a / 2 as
// without D).  Lambda_chem = -R_H2 (0.2 + 4.2 f) 1.60219e-12 / (m_H m_p).
void check_minimal_grain() {
  using Model = arche::Nakauchi2021_Minimal;
  using Sp = Model::Sp;
  using gh2 = Model::cooling::grain_H2;
  constexpr int N_sp = Model::N_sp;
  constexpr int N_react = Model::N_react;
  static_assert(!gh2::has_surface, "the compact network has no surface species");
  std::array<double, N_sp> y{};
  std::array<double, N_sp> dy{};
  auto k = std::make_unique<std::array<double, 2 * N_react>>();
  k->fill(0.0);
  const double kg = 3.0e-17;  // [cm^3 s^-1], any positive value
  (*k)[gh2::two_H] = kg;
  (*k)[gh2::two_D] = 2.0 * kg;
  y[Sp::H] = 0.3;
  y[Sp::D] = 0.3;
  y[Sp::H2] = 0.35;
  y[Sp::He] = arche::abundance_ref::yHe;
  const double dt = 1.0e10, mH = arche::kMassPerHConstant;
  long n = 0, bad = 0;
  double worst = 0.0, ratio = 0.0;
  for (const H2HeatNcr c : {H2HeatNcr::Omukai2000, H2HeatNcr::Lique2015,
                            H2HeatNcr::Lique2015Extrap,
                            H2HeatNcr::Lique2015L20})
    for (const double T : {50.0, 150.0, 1000.0})
      for (const double nH : {1.0e4, 1.0e8, 1.0e12}) {
        double Lambda = 0.0;
        arche::compute_chemistry_cooling<Model>(y, dy, *k, nH, T, dt, c,
                                                nullptr, mH, Lambda);
        const double R =
            arche::grain_h2_hd(2.0 * kg * y[Sp::H] * nH,
                               2.0 * kg * y[Sp::D] * nH)
                .R_H2;  // [s^-1 per H nucleus]
        ratio = R / (kg * y[Sp::H] * nH);
        const double q_got =
            -Lambda * mH * arche::phys::m_p / (R * 1.60219e-12);
        const double f =
            1.0 / (1.0 + arche::h2_formation_heating_ncr(T, y[Sp::H],
                                                         y[Sp::H2], c) /
                             nH);
        const double d = rel_diff(q_got, 0.2 + 4.2 * f);
        worst = std::max(worst, d);
        ++n;
        if (!(d <= 1.0e-13)) ++bad;
      }
  char buf[260];
  std::snprintf(buf, sizeof(buf),
                "Nakauchi2021_Minimal grain channel: (0.2 + 4.2 f) eV per "
                "grain_h2_hd formation at %ld points (max rel diff %.2e; "
                "R_H2 / (k y_H nH) = %.3f)",
                n, worst, ratio);
  check(bad == 0 && std::abs(ratio - 0.4) <= 1.0e-12, buf);
}

// [e] Through the integrator (Nakauchi2019, nH = 1e8 cm^-3, T = 100 K, y =
// y0 so that dy = 0): integ::evaluate and the energy row of
// integ::assemble_newton_matrix read ChemParams::h2heat_ncr.
void check_integrator() {
  using Model = arche::Nakauchi2019;
  using Sp = Model::Sp;
  constexpr int N = Model::N_sp;
  constexpr int M = N + 1;
  const auto tbl = std::make_unique<arche::ZeroMetalTable>(
      arche::make_zero_metal_table("data/primordial.h5"));
  std::array<double, N> y{};
  y[Sp::H] = 0.95 - 2.0e-4;
  y[Sp::H2] = 0.02;
  y[Sp::Hp] = 1.0e-4;
  y[Sp::e] = 1.0e-4;
  y[Sp::Hm] = 1.0e-9;
  y[Sp::He] = arche::abundance_ref::yHe;
  const double nH = 1.0e8, T = 100.0, h = 1.0e8;
  bool ok = true;
  double L[3] = {0.0, 0.0, 0.0}, row_H[3] = {0.0, 0.0, 0.0};
  int i = 0;
  for (const H2HeatNcr c :
       {H2HeatNcr::Omukai2000, H2HeatNcr::Lique2015, H2HeatNcr::Cascade}) {
    ChemParams p{};
    p.T_rad = 2.725;
    p.h2heat_ncr = c;
    // The expressions below rebuild the energy row on the LTE table's continuum.
    p.cont_emission = arche::ContEmission::lte_table;
    arche::ChemShielding sh{};
    arche::integ::EscOf<Model> es0{};
    arche::integ::Context<Model> ctx;
    if (!arche::integ::make_context<Model>(nH, y, T, h, p, sh, *tbl, es0,
                                           nullptr, ctx)) {
      check(false, "make_context failed");
      return;
    }
    arche::integ::Eval<Model> ev;
    arche::integ::evaluate<Model>(ctx, y, T, &ev);
    const std::array<double, N> dy0{};
    double L_direct = 0.0;
    arche::compute_chemistry_cooling<Model>(y, dy0, ev.k, nH, T, h, c,
                                            &p.h2heat_cascade,
                                            p.mass_factor_per_h_nucleus,
                                            L_direct);
    ok = ok && bit_eq(ev.L_chem, L_direct);
    auto A = std::make_unique<std::array<double, M * M>>();
    arche::integ::assemble_newton_matrix<Model>(ctx, y, T, T, h, ev, *A);
    arche::integ::RowTerms tt;
    tt.cool = arche::chemistry_cooling_terms(nH, T, c, &p.h2heat_cascade);
    const double f0 = arche::integ::energy_row<Model>(ctx, y, T, ev, tt, false);
    const int j = Sp::H;
    const double d = arche::integ::kFdYRel *
                     std::max(std::abs(y[j]), arche::integ::kFdYFloor);
    std::array<double, N> y2 = y;
    y2[j] += d;
    const double row = arche::integ::energy_row<Model>(ctx, y2, T, ev, tt, true);
    ok = ok && bit_eq((*A)[N * M + j], (row - f0) / d);
    L[i] = ev.L_chem;
    row_H[i] = (*A)[N * M + j];
    ++i;
  }
  check(ok, "integ::evaluate and the energy row of assemble_newton_matrix use "
            "ChemParams::h2heat_ncr (omukai2000, lique2015, cascade; bit for "
            "bit against the same expressions here)");
  const bool distinct = rel_diff(L[1], L[0]) > 1.0e-2 &&
                        rel_diff(L[2], L[0]) > 1.0e-2 &&
                        rel_diff(row_H[1], row_H[0]) > 1.0e-6 &&
                        rel_diff(row_H[2], row_H[0]) > 1.0e-6;
  char buf[260];
  std::snprintf(buf, sizeof(buf),
                "the three choices give different Lambda_chem (%.4e, %.4e, "
                "%.4e erg g^-1 s^-1) and energy rows",
                L[0], L[1], L[2]);
  check(distinct, buf);
}

void check_invalid() {
  H2HeatNcr out = H2HeatNcr::Lique2015L20;
  bool rejected = true;
  for (const char* bad : {"", "omukai", "lique", "lique2015-extrap",
                          "lique2015_L21", "0", "1", "omukai2000 "})
    rejected = rejected && !arche::parse_h2heat_ncr(bad, out);
  check(rejected && out == H2HeatNcr::Lique2015L20,
        "parse_h2heat_ncr rejects unknown names and leaves the output "
        "unchanged");
  bool accepted = arche::parse_h2heat_ncr("omukai2000", out) &&
                  out == H2HeatNcr::Omukai2000 &&
                  arche::parse_h2heat_ncr("LIQUE2015", out) &&
                  out == H2HeatNcr::Lique2015 &&
                  arche::parse_h2heat_ncr("Lique2015_Extrap", out) &&
                  out == H2HeatNcr::Lique2015Extrap &&
                  arche::parse_h2heat_ncr("lique2015_l20", out) &&
                  out == H2HeatNcr::Lique2015L20;
  check(accepted, "parse_h2heat_ncr accepts the four names, case-insensitive");
  bool round = true;
  for (const H2HeatNcr c : {H2HeatNcr::Omukai2000, H2HeatNcr::Lique2015,
                            H2HeatNcr::Lique2015Extrap,
                            H2HeatNcr::Lique2015L20}) {
    H2HeatNcr r = H2HeatNcr::Omukai2000;
    round = round && arche::h2heat_ncr_valid(c) &&
            arche::parse_h2heat_ncr(arche::h2heat_ncr_name(c), r) && r == c;
  }
  check(round, "name -> parse round trip for the four enumerators");

  const H2HeatNcr cast = static_cast<H2HeatNcr>(7);
  check(!arche::h2heat_ncr_valid(cast) &&
            std::isnan(arche::h2_formation_heating_ncr(100.0, 0.95, 0.02,
                                                       cast)),
        "a value made by a cast is not valid and gives n_cr = NaN");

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
  ChemParams p{};
  p.T_rad = 2.725;
  p.h2heat_ncr = cast;
  arche::ChemShielding sh{};
  bool threw = false;
  try {
    (void)arche::chem_full_step<Model>(cell, 1.0e6, p, sh, *tbl);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  check(threw, "chem_full_step throws std::invalid_argument for a cast value");
}

// [g] Per-level sums of the Lique 2015 supplementary rate coefficients
// [cm^3 s^-1], 11 significant digits: S2_j = sum_j' k(2, j -> 0, j') and
// S1_j = sum_j' k(2, j -> 1, j') for the initial j = 0..11 of v = 2, at the
// table temperature T_K (node index `node`).  Written by
// tools/python/gen_h2heat_lique_table.py (FILE.perj.csv), i.e. the sum over
// j' is the generator's (checked against the file by h2heat_lique_table).
struct LevelSums {
  double T_K;
  int node;
  std::array<double, 12> S2;
  std::array<double, 12> S1;
};

constexpr LevelSums kLevelSums[] = {
    {100.0, 0,
     {6.7213793000e-14, 7.4920700000e-14, 1.2737342611e-13,
      1.8225256450e-13, 1.2353002700e-13, 7.6399652000e-14,
      6.0739110000e-14, 4.9122010650e-14, 5.0092000000e-14,
      7.1286180000e-14, 1.1236098000e-13, 2.1012820000e-13},
     {2.1377577000e-13, 1.6884406000e-13, 3.0779900000e-13,
      3.8924250000e-13, 2.9237856000e-13, 2.5111310000e-13,
      2.5196470000e-13, 2.4018480000e-13, 2.2209315000e-13,
      2.7925074000e-13, 3.9669570800e-13, 6.6103657660e-13}},
    {300.0, 2,
     {2.5930829000e-12, 2.4450981000e-12, 2.0690942500e-12,
      1.5162010700e-12, 1.0409955000e-12, 7.4975150000e-13,
      6.0112790000e-13, 5.5035667000e-13, 6.3432000000e-13,
      9.2266000000e-13, 1.4451720000e-12, 2.2611480000e-12},
     {3.9911900000e-12, 3.7802490000e-12, 3.3422100000e-12,
      2.6992400000e-12, 2.1085400000e-12, 1.7471300000e-12,
      1.6744600000e-12, 1.6886510000e-12, 1.6870600000e-12,
      2.2222190000e-12, 3.1479420000e-12, 4.5474210000e-12}},
    {1000.0, 9,
     {2.5199800000e-11, 2.2805000000e-11, 1.9240590000e-11,
      1.5705160000e-11, 1.2890400000e-11, 1.1045680000e-11,
      9.9936000000e-12, 1.0081970000e-11, 1.1259900000e-11,
      1.3711640000e-11, 1.6701800000e-11, 1.9792670000e-11},
     {4.1522000000e-11, 3.8378400000e-11, 3.4040000000e-11,
      2.8662600000e-11, 2.6995100000e-11, 2.4263800000e-11,
      2.3516600000e-11, 2.4709800000e-11, 2.4033800000e-11,
      2.6506720000e-11, 3.0162600000e-11, 3.3142630000e-11}},
    {5000.0, 49,
     {1.1248200000e-10, 1.1114750000e-10, 1.1040600000e-10,
      1.0479980000e-10, 1.0054300000e-10, 1.0422790000e-10,
      9.9858000000e-11, 1.0212580000e-10, 1.0139610000e-10,
      1.0528450000e-10, 1.0405040000e-10, 9.8065300000e-11},
     {1.3118500000e-10, 1.2609100000e-10, 1.2601200000e-10,
      1.1831400000e-10, 1.4017500000e-10, 1.3867970000e-10,
      1.4405600000e-10, 1.6291910000e-10, 1.4935620000e-10,
      1.4914980000e-10, 1.5365290000e-10, 1.4715690000e-10}},
};

// H2 vibrational+rotational energy levels, BFM 1989 (ApJ 336,495) eq.(A11):
// the fit the per-level sums were weighted with (it was
// kinetics/partition_function.h's until the H2 partition function stopped
// using the level sum).
// Returns E[K] for vibrational quantum number iv and rotational quantum J.
inline double E_H2_BFM(int iv, int J) {
  constexpr double Ev0 = 0.38496, Ev1 = -0.04609, Ev2 = 0.00178, Ev3 = -7.0e-5,
                   Ev4 = 2.9511e-6;
  constexpr double Bv0 = 54.438, Bv1 = 4.6063, Bv2 = -2.0050, Bv3 = 0.19260,
                   Bv4 = -6.2953e-3;
  constexpr double Dv0 = -0.72593, Dv1 = 5.9990, Dv2 = -1.5187, Dv3 = 0.12721,
                   Dv4 = -3.3391e-3;
  constexpr double Fv0 = -12.662, Fv1 = 20.047, Fv2 = -4.7873, Fv3 = 0.36900,
                   Fv4 = -9.003e-3;
  constexpr double Gv0 = -24.006, Gv1 = 33.989, Gv2 = -7.6841, Gv3 = 0.52413,
                   Gv4 = -1.1297e-2;
  constexpr double Hv0 = -22.384, Hv1 = 31.150, Hv2 = -6.6139, Hv3 = 0.39226,
                   Hv4 = -9.496e-3;
  constexpr double Ov0 = -10.541, Ov1 = 14.746, Ov2 = -2.9476, Ov3 = 0.16016,
                   Ov4 = -6.5005e-3;
  constexpr double Pv0 = -2.0021, Pv1 = 2.8400, Pv2 = -0.54654, Pv3 = 0.031636,
                   Pv4 = -2.4398e-3;

  double vv = iv + 0.5;
  double vv2 = vv * vv, vv3 = vv2 * vv, vv4 = vv3 * vv;
  double Ev = Ev0 + Ev1 * vv + Ev2 * vv2 + Ev3 * vv3 + Ev4 * vv4;
  double Bv = Bv0 + Bv1 * vv + Bv2 * vv2 + Bv3 * vv3 + Bv4 * vv4;
  double Dv = Dv0 + Dv1 * vv + Dv2 * vv2 + Dv3 * vv3 + Dv4 * vv4;
  double Fv = Fv0 + Fv1 * vv + Fv2 * vv2 + Fv3 * vv3 + Fv4 * vv4;
  double Gv = Gv0 + Gv1 * vv + Gv2 * vv2 + Gv3 * vv3 + Gv4 * vv4;
  double Hv = Hv0 + Hv1 * vv + Hv2 * vv2 + Hv3 * vv3 + Hv4 * vv4;
  double Ov = Ov0 + Ov1 * vv + Ov2 * vv2 + Ov3 * vv3 + Ov4 * vv4;
  double Pv = Pv0 + Pv1 * vv + Pv2 * vv2 + Pv3 * vv3 + Pv4 * vv4;

  double rrot = static_cast<double>(J * (J + 1));
  return 1.43879 *
         (-Ev * 1e5 + Bv * rrot - Dv * 1e-2 * rrot * rrot +
          Fv * 1e-5 * rrot * rrot * rrot -
          Gv * 1e-8 * rrot * rrot * rrot * rrot +
          Hv * 1e-11 * rrot * rrot * rrot * rrot * rrot -
          Ov * 1e-14 * rrot * rrot * rrot * rrot * rrot * rrot +
          Pv * 1e-17 * rrot * rrot * rrot * rrot * rrot * rrot * rrot);
}

void check_thermal_average() {
  namespace t = arche::h2heat;
  constexpr double kTolDex = 1.0e-9;  // 5e-11 (tables) + 2e-11 (literals)
  double worst = 0.0;
  bool ok = true;
  for (const LevelSums& L : kLevelSums) {
    // Rotational-LTE weights (2j + 1) w_j exp(-[E(2,j) - E(2,0)] / T),
    // w_j = 3 for odd j (ortho), 1 for even j (para).
    const double e0 = E_H2_BFM(2, 0);
    double q = 0.0, a2 = 0.0, a1 = 0.0;
    for (int j = 0; j < 12; ++j) {
      const double w = ((j % 2) ? 3.0 : 1.0) * (2 * j + 1) *
                       std::exp(-(E_H2_BFM(2, j) - e0) / L.T_K);
      q += w;
      a2 += w * L.S2[j];
      a1 += w * L.S1[j];
    }
    a2 /= q;
    a1 /= q;
    const double dLeff =
        std::abs(std::log10(a2 + 0.5 * a1) - t::kLog10Leff[L.node]);
    const double dL20 = std::abs(std::log10(a2) - t::kLog10L20[L.node]);
    worst = std::max(worst, std::max(dLeff, dL20));
    ok = ok && dLeff <= kTolDex && dL20 <= kTolDex &&
         std::abs(std::log10(L.T_K) - t::kLog10T[L.node]) <= 5.0e-7;
  }
  char buf[220];
  std::snprintf(buf, sizeof(buf),
                "L_eff and L20 nodes at 100, 300, 1000, 5000 K equal the "
                "rotational-LTE averages of the per-level sums within 1e-9 dex "
                "(max %.2e dex)",
                worst);
  check(ok, buf);
}

}  // namespace

int main() {
  try {
    std::printf("[a] default\n");
    check(ChemParams{}.h2heat_ncr == H2HeatNcr::Cascade,
          "ChemParams{}.h2heat_ncr == Cascade");
    std::printf("[b] n_cr and f against 40-digit literals\n");
    check_literals();
    std::printf("[c] table edges and lookup\n");
    check_edges();
    std::printf("[d] Omukai2000 (the earlier default) bit-identical to the previous expression\n");
    check_default_bits();
    check_default_kernel<arche::Nakauchi2019>("Nakauchi2019");
    check_default_kernel<arche::Nakauchi2019_Minimal>("Nakauchi2019_Minimal");
    check_default_kernel<arche::Nakauchi2021>("Nakauchi2021");
    check_default_kernel<arche::Nakauchi2021_Minimal>("Nakauchi2021_Minimal");
    std::printf("[e] wiring through compute_chemistry_cooling\n");
    check_wiring();
    check_minimal_grain();
    check_integrator();
    std::printf("[f] invalid values\n");
    check_invalid();
    std::printf("[g] tables against the thermal average of the rate data\n");
    check_thermal_average();
  } catch (const std::exception& e) {
    std::printf("EXCEPTION: %s\n", e.what());
    return 2;
  }
  std::printf("%s (%d failure%s)\n", g_failures == 0 ? "PASS" : "FAIL",
              g_failures, g_failures == 1 ? "" : "s");
  return g_failures == 0 ? 0 : 1;
}
