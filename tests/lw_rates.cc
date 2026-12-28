// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// lw_rates.cc — CTest gate for the Lyman-Werner rate coefficients
// (arche::integ::lw_rates, solve/integrator.h) and the H- photodetachment factor of the
// spectral shape (kinetics/lw_spectrum.h).
//
//   [a] H2: bit-identical to WG19 eqs. 7-8 written out here, times 1.38e-12 J_LW21.
//   [b] HD: 1.5e-12 J_LW21 f_sh with f_sh of Wolcott-Green & Haiman (2011)
//       eq. 8, against literals evaluated independently at 40 digits (mpmath);
//       relative tolerance 1e-13 (a few ulp of pow/exp).
//   [c] H-: 1.1e-10 J_LW21 Hm_photodetach, bit-identical to 1.1e-10 J_LW21 at
//       the default Hm_photodetach = 1.
//   [d] hminus_photodetach_factor: flat = 1 exactly; powerlaw and blackbody
//       against adaptive quadrature (scipy.integrate.quad, epsrel 1e-13) of the
//       same integrals, relative tolerance 1e-7 (the bound the header states
//       for its 16384-point midpoint rule).
//   [e] the same factor against the literature, J_21 normalised at 13.6 eV
//       (alpha = F x 1.1e-10 / 1e-10 / [J(13.6)/J(12.4)]): Omukai (2001, App.
//       A) alpha = 8 (nu^-1) and 2e3 (black body 1e4 K), Shang, Bryan & Haiman
//       (2010, Appendix, reaction 25) alpha = 2000 (T4) and 0.1 (T5), both with
//       J_21 just below 13.6 eV.  Their values are given to one significant
//       figure and use other cross sections (Omukai 2001: John 1988), so the
//       tolerance is 20%.
//   [f] names, parsing, and NaN outside [kLwTbbMin, kLwTbbMax].
//   [g] the run-time reader of the collapse applications
//       (collapse_driver::read_lw_spectrum_env): defaults, blackbody with T_bb,
//       and the rejection of an unknown name, blackbody without T_bb, T_bb
//       without blackbody, and T_bb out of range.
//   [h] cross-shielding (ChemParams::lw_cross_shield, default wg11): the factors of
//       WG11 eq. 12 / Table 1 (lw_shield_by_HI, lw_shield_by_H2) against 40-digit
//       literals (Python decimal), relative 1e-13, and exactly 1 at N = 0;
//       lw_rates with wg11 = the rates with none times f_HI (H2) and f_HI f_H2
//       (HD), bit for bit, H- unchanged; zero columns give the none rates bit for
//       bit; ChemParams{} has wg11.
//   [i] wiring through chem_full_step (Nakauchi2019, J_LW21 = 1e3, N_HI = 1e24,
//       N_H2 = 1e21 cm^-2): with wg11 the H2 and HD left after the step are more than
//       with none (and, with N_HD = 0, where k_HD sets y(HD), more than twice), a cast value throws std::invalid_argument, and with J_LW21 = 0
//       the two choices give the same end state bit for bit. Reads
//       data/primordial.h5 (PRIM_CHEM_TABLE).
//   [j] H2 self-shielding against the fit drawn in WG19 Fig. 2 (dash-dotted): relative
//       tolerance 10%. The points at 1000 and 3000 K are read off the arXiv version
//       (1810.10010) at 600 dpi, and the reading agrees with the drawn WG11 fit to 7%; the
//       point at 6000 K is from the curve coordinates in the figure's EPS source, with the
//       axes calibrated on the drawn WG11 fit. It fixes the meaning of dexp in eq. 8: with a
//       power of ten f_sh is 1.3 to 3.1 times the drawn one at these points.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "collapse_driver.h"  // read_lw_spectrum_env
#include "core/state.h"
#include "kinetics/lw_spectrum.h"
#include "models/primordial/traits.h"
#include "solve/chemistry.h"
#include "solve/integrator.h"
#include "thermo/eos.h"

#include <stdexcept>

namespace {

int g_fail = 0;

void check(bool ok, const char* what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", what);
    ++g_fail;
  }
}

bool rel_close(double a, double b, double tol) {
  return std::abs(a - b) <= tol * std::abs(b);
}

// The H2 coefficient, WG19 eqs. 7-8.
double k_H2_reference(double nH, double T_K, const arche::ChemShielding& s) {
  const double b5_H2 = std::sqrt(arche::phys::k_B * T_K / arche::phys::m_p) / 1.0e5;
  const double log10_nH = std::log10(nH > 0.0 ? nH : 1.0);
  const double log10_TK = std::log10(T_K > 0.0 ? std::min(T_K, 8000.0) : 1.0);
  const double A1_H2 = 0.8711 * log10_TK - 1.928;
  const double A2_H2 = -0.9639 * log10_TK + 3.892;
  const double alpha_H2 = A1_H2 * std::exp(-0.2856 * log10_nH) + A2_H2;
  const double x_H2 = s.Nc_H2 / 5.0e14;
  const double fsh_H2 =
      0.965 / std::pow(1.0 + x_H2 / b5_H2, alpha_H2) +
      0.035 / std::sqrt(1.0 + x_H2) * std::exp(-8.5e-4 * std::sqrt(1.0 + x_H2));
  return 1.38e-12 * s.J_LW21 * fsh_H2;
}

void set_env(const char* k, const char* v) {
  if (v)
    setenv(k, v, 1);
  else
    unsetenv(k);
}

}  // namespace

int main() {
  using arche::LwSpectrum;
  const double J = 1.0e3;

  // [a] H2 bit-identical; [c] H- bit-identical at the default factor.
  for (double nH : {1.0e-1, 1.0e2, 1.0e6, 1.0e12})
    for (double T : {50.0, 300.0, 5000.0, 2.0e4})
      for (double N : {0.0, 1.0e14, 1.0e18, 1.0e22}) {
        arche::ChemShielding s;
        s.J_LW21 = J;
        s.Nc_H2 = N;
        s.Nc_HD = 1.0e-4 * N;
        const arche::integ::LwRates k = arche::integ::lw_rates(nH, T, s, arche::LwCrossShield::none);
        check(k.H2 == k_H2_reference(nH, T, s), "[a] k_H2 bit-identical");
        check(k.Hm == 1.1e-10 * J, "[c] k_H- bit-identical at the default");
      }

  // [j] H2 against the fit drawn in WG19 Fig. 2.
  struct H2Point {
    double nH, T, N, fsh;
  };
  const H2Point h2_fig2[] = {
      {1.0e3, 3.0e3, 1.0e17, 0.02435}, {1.0e5, 3.0e3, 1.0e17, 0.05003},
      {1.0e1, 3.0e3, 1.0e17, 0.008277}, {1.0e3, 1.0e3, 1.0e17, 0.006338},
      {1.0e5, 1.0e3, 1.0e16, 0.09521}, {1.0e7, 3.0e3, 1.0e17, 0.0746},
      {1.0e3, 6.0e3, 3.1623e16, 0.1460},
  };
  for (const auto& p : h2_fig2) {
    arche::ChemShielding s;
    s.J_LW21 = J;
    s.Nc_H2 = p.N;
    const arche::integ::LwRates k = arche::integ::lw_rates(p.nH, p.T, s, arche::LwCrossShield::none);
    check(rel_close(k.H2, 1.38e-12 * J * p.fsh, 0.10), "[j] f_sh of H2 = WG19 Fig. 2");
  }

  // [b] HD against 40-digit literals of WG11 eq. 8 (b5 with m_HD = 3 m_p and the
  // code's k_B, m_p).
  struct HdPoint {
    double N, T, fsh;
  };
  const HdPoint hd[] = {
      {0.0, 100.0, 0.97254205566585271841},
      {1.0e13, 100.0, 0.74336695954666435039},
      {1.0e15, 200.0, 0.018811246831707312691},
      {1.0e17, 1000.0, 0.0012180659070435629069},
      {1.0e20, 5000.0, 0.000036243887329362410534},
      {1.0e22, 300.0, 4.3561510873009474592e-7},
  };
  for (const auto& p : hd) {
    arche::ChemShielding s;
    s.J_LW21 = J;
    s.Nc_HD = p.N;
    const arche::integ::LwRates k = arche::integ::lw_rates(1.0e3, p.T, s, arche::LwCrossShield::none);
    check(rel_close(k.HD, 1.5e-12 * J * p.fsh, 1.0e-13), "[b] k_HD = WG11 eq. 8");
  }

  // [c] wiring of the factor.
  {
    arche::ChemShielding s;
    s.J_LW21 = J;
    s.Hm_photodetach = 594.6;
    check(arche::integ::lw_rates(1.0e3, 1.0e3, s, arche::LwCrossShield::wg11).Hm ==
              1.1e-10 * J * 594.6,
          "[c] k_H- = 1.1e-10 J_LW21 Hm_photodetach");
  }

  // [d] the factor against adaptive quadrature.
  check(arche::hminus_photodetach_factor(LwSpectrum::Flat) == 1.0,
        "[d] flat = 1 exactly");
  struct FPoint {
    LwSpectrum s;
    double T, F;
  };
  const FPoint fp[] = {
      {LwSpectrum::PowerLaw, 0.0, 6.759779836787279},
      {LwSpectrum::Blackbody, 1.0e3, 3.497371155237479e+53},
      {LwSpectrum::Blackbody, 1.0e4, 594.6314298136977},
      {LwSpectrum::Blackbody, 2.0e4, 2.608513986000685},
      {LwSpectrum::Blackbody, 1.0e5, 0.11722441112840304},
      {LwSpectrum::Blackbody, 1.0e7, 0.0779373311458471},
  };
  for (const auto& p : fp)
    check(rel_close(arche::hminus_photodetach_factor(p.s, p.T), p.F, 1.0e-7),
          "[d] factor = quadrature");

  // [e] the literature, J_21 at 13.6 eV.
  {
    auto alpha136 = [](LwSpectrum s, double T) {
      const double F = arche::hminus_photodetach_factor(s, T);
      const double r = arche::lw_spectrum_detail::shape_ratio(s, T, 13.6);
      return F * 1.1e-10 / 1.0e-10 / r;
    };
    check(rel_close(alpha136(LwSpectrum::PowerLaw, 0.0), 8.0, 0.2),
          "[e] Omukai 2001 nu^-1: alpha = 8");
    check(rel_close(alpha136(LwSpectrum::Blackbody, 1.0e4), 2.0e3, 0.2),
          "[e] Omukai 2001, Shang+10: alpha = 2e3 at 1e4 K");
    check(rel_close(alpha136(LwSpectrum::Blackbody, 1.0e5), 0.1, 0.2),
          "[e] Shang+10: alpha = 0.1 at 1e5 K");
  }

  // [f] names, parsing, range.
  {
    LwSpectrum s = LwSpectrum::Flat;
    check(arche::parse_lw_spectrum("BlackBody", s) && s == LwSpectrum::Blackbody,
          "[f] parse is case-insensitive");
    s = LwSpectrum::PowerLaw;
    check(!arche::parse_lw_spectrum("nu-1", s) && s == LwSpectrum::PowerLaw,
          "[f] unknown name rejected, out unchanged");
    for (LwSpectrum c :
         {LwSpectrum::Flat, LwSpectrum::PowerLaw, LwSpectrum::Blackbody}) {
      LwSpectrum r = LwSpectrum::Flat;
      check(arche::parse_lw_spectrum(arche::lw_spectrum_name(c), r) && r == c,
            "[f] name round trip");
    }
    check(std::isnan(arche::hminus_photodetach_factor(LwSpectrum::Blackbody,
                                                      999.0)),
          "[f] T_bb below the range is NaN");
    check(std::isnan(arche::hminus_photodetach_factor(LwSpectrum::Blackbody,
                                                      1.1e7)),
          "[f] T_bb above the range is NaN");
    check(std::isnan(arche::hminus_photodetach_factor(
              static_cast<LwSpectrum>(7), 1.0e4)),
          "[f] invalid enumerator is NaN");
  }

  // [g] the run-time reader.
  {
    auto read = [](const char* spec, const char* tbb,
                   collapse_driver::LwSpectrumChoice& c) {
      set_env("PRIM_LW_SPECTRUM", spec);
      set_env("PRIM_LW_TBB", tbb);
      return collapse_driver::read_lw_spectrum_env("PRIM", c);
    };
    collapse_driver::LwSpectrumChoice c;
    check(read(nullptr, nullptr, c) && c.shape == LwSpectrum::Flat &&
              c.Hm_photodetach == 1.0,
          "[g] unset = flat");
    check(read("", "", c) && c.shape == LwSpectrum::Flat, "[g] empty = flat");
    check(read("blackbody", "1e4", c) && c.shape == LwSpectrum::Blackbody &&
              c.T_bb_K == 1.0e4 &&
              rel_close(c.Hm_photodetach, 594.6314298136977, 1.0e-7),
          "[g] blackbody 1e4 K");
    check(read("PowerLaw", nullptr, c) && c.shape == LwSpectrum::PowerLaw,
          "[g] powerlaw");
    std::fprintf(stderr, "(the next five ERROR lines are expected)\n");
    collapse_driver::LwSpectrumChoice d;
    d.Hm_photodetach = -1.0;  // sentinel: a rejected read leaves it
    check(!read("t4", nullptr, d) && d.Hm_photodetach == -1.0,
          "[g] unknown name rejected");
    check(!read("blackbody", nullptr, d), "[g] blackbody without T_bb rejected");
    check(!read("flat", "1e4", d), "[g] T_bb without blackbody rejected");
    check(!read("blackbody", "1e2", d), "[g] T_bb below range rejected");
    check(!read("blackbody", "1e4K", d), "[g] T_bb with trailing text rejected");
    check(d.Hm_photodetach == -1.0, "[g] rejected reads leave the output");
    set_env("PRIM_LW_SPECTRUM", nullptr);
    set_env("PRIM_LW_TBB", nullptr);
  }

  // [h] cross-shielding factors and their wiring into lw_rates.
  {
    using arche::integ::lw_shield_by_H2;
    using arche::integ::lw_shield_by_HI;
    check(arche::ChemParams{}.lw_cross_shield == arche::LwCrossShield::wg11,
          "[h] default wg11");
    check(lw_shield_by_HI(0.0) == 1.0 && lw_shield_by_H2(0.0) == 1.0,
          "[h] N = 0 gives 1 exactly");
    struct FPt { double N, f; };
    const FPt hi[] = {{1.0e20, 0.9993795904789090238768},
                      {1.0e22, 0.9407332304320262770112},
                      {1.0e23, 0.5830382818333358009711},
                      {2.85e23, 0.2802989876435187034366},
                      {1.0e24, 0.05168605716440722399618},
                      {1.0e25, 1.608998671249035001758e-5}};
    const FPt h2[] = {{1.0e17, 0.9989633885198717348991},
                      {1.0e19, 0.9167620268626954443367},
                      {1.0e20, 0.6583993259234713258646},
                      {1.0e21, 0.3258162051014682097202},
                      {1.0e22, 0.02561727560300799246134}};
    for (const auto& p : hi)
      check(rel_close(lw_shield_by_HI(p.N), p.f, 1.0e-13), "[h] f_HI = WG11 eq. 12");
    for (const auto& p : h2)
      check(rel_close(lw_shield_by_H2(p.N), p.f, 1.0e-13), "[h] f_H2 = WG11 eq. 12");
    for (double NHI : {0.0, 1.0e22, 1.0e24})
      for (double NH2 : {0.0, 1.0e18, 1.0e21}) {
        arche::ChemShielding s;
        s.J_LW21 = J;
        s.Nc_H = NHI;
        s.Nc_H2 = NH2;
        s.Nc_HD = 1.0e-4 * NH2;
        const auto kn = arche::integ::lw_rates(1.0e4, 300.0, s, arche::LwCrossShield::none);
        const auto kw = arche::integ::lw_rates(1.0e4, 300.0, s, arche::LwCrossShield::wg11);
        const double fHI = lw_shield_by_HI(NHI), fH2 = lw_shield_by_H2(NH2);
        check(kw.H2 == kn.H2 * fHI && kw.HD == kn.HD * (fHI * fH2) && kw.Hm == kn.Hm,
              "[h] wg11 = none x f_HI (H2), x f_HI f_H2 (HD), bit for bit");
        if (NHI == 0.0 && NH2 == 0.0)
          check(kw.H2 == kn.H2 && kw.HD == kn.HD, "[h] zero columns: wg11 == none");
      }
  }

  // [i] wiring through chem_full_step.
  {
    using M = arche::Nakauchi2019;
    using Sp = M::Sp;
    const auto tbl = arche::make_zero_metal_table(PRIM_CHEM_TABLE);
    auto make = [&]() {
      arche::ChemCell<M> c;
      c.state.y.fill(0.0);
      c.state.y[Sp::H2] = 1.0e-3;
      c.state.y[Sp::HD] = 1.0e-6;
      c.state.y[Sp::e] = 1.0e-4;
      c.state.y[Sp::Hp] = 1.0e-4;
      c.state.y[Sp::H] = 1.0 - 2.0e-3 - 1.0e-4 - 1.0e-6;
      c.state.y[Sp::D] = 2.527e-5 - 1.0e-6;
      c.state.y[Sp::He] = 0.081888;
      c.state.nH = 1.0e3;
      c.state.T_K = 300.0;
      auto ec = arche::thermo::make_eos_composition<M>(c.state.y, arche::kMassPerHConstant);
      c.state.mu = arche::thermo::mean_molecular_weight(ec);
      c.state.gamma = arche::thermo::adiabatic_index(ec, c.state.T_K);
      return c;
    };
    auto run = [&](arche::LwCrossShield x, double Jlw) {
      auto c = make();
      arche::ChemParams p{};
      p.T_rad = 57.0;
      p.lw_cross_shield = x;
      arche::ChemShielding s;
      s.J_LW21 = Jlw;
      s.Nc_H = 1.0e24;
      s.Nc_H2 = 1.0e21;
      s.Nc_HD = 1.0e18;
      (void)arche::chem_full_step<M>(c, 3.0e11, p, s, tbl);
      return c.state.y;
    };
    const auto yn = run(arche::LwCrossShield::none, J);
    const auto yw = run(arche::LwCrossShield::wg11, J);
    std::printf("[i] J = %g: y(H2) none %.6e wg11 %.6e; y(HD) none %.6e wg11 %.6e\n", J,
                yn[Sp::H2], yw[Sp::H2], yn[Sp::HD], yw[Sp::HD]);
    check(yw[Sp::H2] > yn[Sp::H2] && yw[Sp::HD] > yn[Sp::HD],
          "[i] wg11 leaves more H2 and HD than none");
    check(run(arche::LwCrossShield::none, 0.0) == run(arche::LwCrossShield::wg11, 0.0),
          "[i] J_LW21 = 0: the same end state bit for bit");
    bool threw = false;
    try {
      (void)run(static_cast<arche::LwCrossShield>(7), J);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "[i] cast value throws std::invalid_argument");
    // HD photodissociation-limited case: small N_HD, so k_HD (x 1/60 with the cross
    // factors at N_HI = 1e24, N_H2 = 1e21) sets y(HD).
    auto run_thin = [&](arche::LwCrossShield x) {
      auto c = make();
      arche::ChemParams p{};
      p.T_rad = 57.0;
      p.lw_cross_shield = x;
      arche::ChemShielding s;
      s.J_LW21 = J;
      s.Nc_H = 1.0e24;
      s.Nc_H2 = 1.0e21;
      s.Nc_HD = 0.0;
      (void)arche::chem_full_step<M>(c, 3.0e9, p, s, tbl);
      return c.state.y;
    };
    const auto tn = run_thin(arche::LwCrossShield::none);
    const auto tw = run_thin(arche::LwCrossShield::wg11);
    std::printf("[i] N_HD = 0, dt = 3e9 s: y(HD) none %.6e wg11 %.6e\n", tn[Sp::HD],
                tw[Sp::HD]);
    check(tw[Sp::HD] > 2.0 * tn[Sp::HD], "[i] N_HD = 0: wg11 keeps > 2x the HD of none");
  }

  if (g_fail) {
    std::fprintf(stderr, "lw_rates: %d check(s) failed\n", g_fail);
    return 1;
  }
  std::printf("lw_rates: all checks passed\n");
  return 0;
}
