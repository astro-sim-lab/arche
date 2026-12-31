// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#pragma once
// ─────────────────────────────────────────────────────────────────────────────
// gas_opacity.h — Planck and Rosseland mean opacities of primordial gas at the
// cell's abundances (ChemParams::cont_emission = ContEmission::abundances_tau, the
// default of the models without grains; core/state.h).
//
// Method: Matsukoba, Takahashi, Sugimura & Omukai (2019, MNRAS 484, 2605),
// Appendix A2, with the processes of their Table A1:
//   absorption (with stimulated emission, their eq. A5)
//     1 H  bound-free    H + ph -> H+ + e       n(H)      Kramers, ground level
//     2 H- bound-free    H- + ph -> H + e       n(H-)     John (1988) eq. 4
//     3 H- free-free     H + e + ph -> H + e    n(H) n(e) John (1988) eq. 6
//     4 H  free-free     H+ + e + ph -> H+ + e  n(H+) n(e) Kramers
//     5 H2-H2 CIA                               n(H2)^2   HITRAN (Abel et al. 2011)
//     6 H2-He CIA                               n(H2) n(He) HITRAN (Abel et al. 2012)
//   scattering (Rosseland mean only, their eq. A6)
//     7 H  Rayleigh   Kurucz (1970):            5.799e-13/l^4 + 1.422e-6/l^6 + 2.784/l^8
//     8 H2 Rayleigh   Dalgarno & Williams (1962): 8.14e-13/l^4 + 1.28e-6/l^6 + 1.61/l^8
//                     (l in Angstrom, sigma in cm^2; both evaluated at l >= 1300 A)
//     9 Thomson       sigma_T = 6.6524587e-25 cm^2
//   kappa_P = int k_abs B_nu dnu / int B_nu dnu                       (their eq. A7)
//   1/kappa_R = int (k_abs + k_sca)^-1 dB_nu/dT dnu / int dB_nu/dT dnu
//     (their eq. A8 written with the sum over processes inside the inverse, the
//     definition of the Rosseland mean; their Table A4 is reproduced with it)
// Frequency integration: 64-node trapezoid in ln x, x = h nu / kT in [0.01, 100]
// (their range), weights normalised over that range; the H bound-free Planck term in
// closed form (its edge is a step).
//
// Cross sections:
//   H bf: sigma = 2.815e29 / nu^3 cm^2 for h nu >= 13.598 eV (Rybicki & Lightman 1979
//     eq. 10.56, g_bf = 1), from the ground level only. The Planck mean of this term
//     equals the M19 H free-bound emission (Table A2) through Kirchhoff's law within
//     3 % at 2000-20000 K, i.e. the emission counts recombinations to n = 1 only; the
//     absorption of the excited levels (Balmer, Paschen, ...) is not included, as in
//     M19 (with LTE level populations it would raise kappa_R by up to 1.3 dex near
//     1e4 K and rho = 1e-8 g cm^-3).
//   H- bf: John (1988, A&A 193, 189) eq. 4 and Table 1 (lambda_0 = 1.6419 um).
//   H- ff: John (1988) eq. 6 and Table 3a (lambda > 0.3645 um), 3b (0.1823-0.3645 um;
//     the two blended linearly over 0.3445-0.3845 um),
//     per H atom and unit electron pressure, stimulated emission included; below
//     0.1823 um continued as lambda^3 from the 0.1823 um value (an ARCHE choice).
//     Outside the fit's 1400-10080 K: hm_ff_theta_powers.
//   H ff: alpha = 3.692e8 (1 - e^-x) T^-1/2 nu^-3 n(e) n(H+) cm^-1 (Rybicki &
//     Lightman 1979 eq. 5.18b, g_ff = 1).
//   CIA: cooling/gas_opacity_cia.h (tools/python/gen_gas_opacity_cia.py): bin means of
//     the HITRAN binary coefficients on (log10 T, ln nu~), bilinear in alpha (the table's log10 alpha
//     converted once);
//     T clamped to the data (H2-H2 200-2992 K, H2-He 200-9463 K): above the data the
//     spectrum of the top temperature is used at the actual wavenumbers; alpha ~
//     nu~^2 below 20 cm^-1 (the low-frequency limit of a translational band); 0 above
//     the data (H2-H2 10000 cm^-1, H2-He 20000 cm^-1).
// cnt_thin_abund (cooling/cooling.h) emits H- ff and the two CIE terms with these same
// Planck means, without a second stimulated-emission factor.
// Checks (tests/gas_mean_opacity.cc): with LTE abundances the means reproduce M19
// Tables A3, A4 (log T = 2.7-4.3, log rho = -17 to -6) within 0.07 dex in kappa_P
// and 0.05 dex in kappa_R at T >= 2000 K; kappa_R is up to 0.7 dex above Table A4 at
// T <= 1600 K and rho = 1e-15 to 1e-11 g cm^-3 (CIA windows; there tau << 1 on
// collapse tracks). The 64-node quadrature is within 0.017 dex of a 4000-node one.
// ─────────────────────────────────────────────────────────────────────────────
#include <array>
#include <cmath>

#include "cooling/gas_opacity_cia.h"
#include "core/exact_memo.h"
#include "core/finite.h"
#include "core/state.h"  // phys::

namespace arche {

struct GasMeanOpacity {
  double kP = 0.0;  // Planck mean absorption coefficient [cm^2 g^-1]
  double kR = 0.0;  // Rosseland mean (absorption + scattering) [cm^2 g^-1]
  // Planck mean of the emission at the abundances [cm^2 g^-1] by Kirchhoff's law from
  // the same cross sections: kP with the bound-free absorbers replaced by their Saha
  // values from the products' abundances, n(H-) -> n(H) n(e) K_H-(T), n(H) -> n(H+)
  // n(e) K_H(T) (K of the H- and H ground-level Saha relations with z_H- = z_H+ = 1,
  // z_H = z_e = 2, chi_H- = h c / 1.6419 um = 0.7551 eV, chi_H = 13.598 eV). Equal to
  // kP at LTE abundances; kP_em / kP is the grey source function S / B.
  double kP_em = 0.0;
  // sqrt(kP kR): the effective mean whose depth tau = sqrt(tau_P tau_R) the
  // continuum escape and the attenuation factors use (M19 Sect. 2.2; Sadanari et al.
  // 2021, MNRAS 505, 4197, Sect. 2.2).
  double k_eff() const { return std::sqrt(kP * kR); }
};

// The Planck means alone (gas_planck_means) [cm^2 g^-1].
struct GasPlanckMeans {
  double kP = 0.0;     // as GasMeanOpacity::kP
  double kP_em = 0.0;  // as GasMeanOpacity::kP_em
};

namespace gas_opacity_detail {

inline constexpr int kNodes = 64;
inline constexpr double kHcK = 1.438776877;  // h c / k_B [cm K]

// Trapezoid nodes in ln x over [0.01, 100] with the normalised Planck (wP) and
// Rosseland (wR) weights: NN = kNodes for the means, kNodesFine for the tables of
// gas_planck_means.
template <int NN>
struct NodesN {
  std::array<double, NN> x{}, lnx{}, stim{}, wP{}, wR{}, lnwP{};
};

template <int NN>
const NodesN<NN>& nodes_n() {
  static const NodesN<NN> n = [] {
    NodesN<NN> r;
    const double u0 = std::log(0.01), u1 = std::log(100.0);
    const double du = (u1 - u0) / (NN - 1);
    double sP = 0.0, sR = 0.0;
    for (int k = 0; k < NN; ++k) {
      const double x = std::exp(u0 + du * k);
      const double tw = (k == 0 || k == NN - 1) ? 0.5 * du : du;
      const double em1 = std::expm1(x);
      r.x[k] = x;
      r.lnx[k] = u0 + du * k;
      r.stim[k] = -std::expm1(-x);
      r.wP[k] = tw * x * x * x * x / em1;                  // B_nu dnu in ln x
      r.wR[k] = tw * x * x * x * x * x * std::exp(x) / (em1 * em1);  // dB/dT
      sP += r.wP[k];
      sR += r.wR[k];
    }
    for (int k = 0; k < NN; ++k) {
      r.wP[k] /= sP;
      r.wR[k] /= sR;
      r.lnwP[k] = std::log(r.wP[k]);
    }
    return r;
  }();
  return n;
}

using Nodes = NodesN<kNodes>;
inline const Nodes& nodes() { return nodes_n<kNodes>(); }

// H- bound-free cross section [cm^2] at lambda [um] (John 1988, eq. 4, Table 1).
inline double hm_bf(double lam) {
  constexpr double l0 = 1.6419;
  if (lam >= l0) return 0.0;
  const double u = 1.0 / lam - 1.0 / l0;
  const double s = std::sqrt(u);
  const double f =
      152.519 + s * (49.534 + s * (-118.858 + s * (92.536 + s * (-34.194 + s * 4.982))));
  const double v = 1.0e-18 * lam * lam * lam * u * s * f;
  return v > 0.0 ? v : 0.0;
}

// John (1988) eq. 6: Table 3a (red of 0.3645 um) and 3b (blue of it).
inline constexpr double kHmFfRed[6][6] = {
    {0, 0, 0, 0, 0, 0},
    {2483.346, 285.827, -2054.291, 2827.776, -1341.537, 208.952},
    {-3449.889, -1158.382, 8746.523, -11485.632, 5303.609, -812.939},
    {2200.040, 2427.719, -13651.105, 16755.524, -7510.494, 1132.738},
    {-696.271, -1841.400, 8624.970, -10051.530, 4400.067, -655.020},
    {88.283, 444.517, -1863.864, 2095.288, -901.788, 132.985}};
inline constexpr double kHmFfBlue[6][6] = {
    {518.1021, -734.8666, 1021.1775, -479.0721, 93.1373, -6.4285},
    {473.2636, 1443.4137, -1977.3395, 922.3575, -178.9275, 12.3600},
    {-482.2089, -737.1616, 1096.8827, -521.1341, 101.7963, -7.0571},
    {115.5291, 169.6374, -245.6490, 114.2430, -21.9972, 1.5097},
    {0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0}};

// The sum of John's eq. 6 over one table at lambda [um].
inline double hm_ff_sum(const double (&c)[6][6], double lam,
                        const std::array<double, 6>& th_pow) {
  const double il = 1.0 / lam;
  double s = 0.0;
  for (int n = 0; n < 6; ++n)
    s += th_pow[n] *
         (lam * lam * c[n][0] + c[n][1] +
          il * (c[n][2] + il * (c[n][3] + il * (c[n][4] + il * c[n][5]))));
  return s;
}

// The powers th_pow[n] = theta^((n+2)/2), n = 0..5, theta = 5040 K / T, of John's eq. 6
// at T [K]. The fit holds for theta = 0.5-3.6 (1400-10080 K). Outside (ARCHE choices):
//   T < 1400 K: the 1400 K coefficient times (theta / 3.6)^(1/2). At energies where the
//     e-H cross section is constant (s-wave scattering), the emissivity per electron at
//     h nu << kT goes as <v^3> ~ T^(3/2), so the net absorption coefficient
//     j_nu / B_nu goes as T^(1/2) lambda^2 and, per unit electron pressure, as T^(-1/2).
//     The polynomial itself, whose terms alternate in sign, grows as theta^3.5 there.
//   T > 10080 K: the polynomial at the actual theta, positive over the wavelengths of the
//     means up to 1e8 K.
inline std::array<double, 6> hm_ff_theta_powers(double T) {
  constexpr double kThMax = 3.6;
  const double theta = 5040.0 / T;
  const double th = std::fmin(theta, kThMax);
  const double scale = theta > kThMax ? std::sqrt(theta / kThMax) : 1.0;
  const double sq = std::sqrt(th);
  std::array<double, 6> th_pow{};
  double p = th;  // n = 0: th^(2/2)
  for (int n = 0; n < 6; ++n) {
    th_pow[n] = scale * p;
    p *= sq;
  }
  return th_pow;
}

// H- free-free coefficient [cm^4 dyn^-1] per H atom and unit electron pressure at
// lambda [um], with th_pow = hm_ff_theta_powers(T) (John 1988, eq. 6).
inline double hm_ff_tab(double lam, const std::array<double, 6>& th_pow) {
  // The two tables meet at 0.3645 um with a step (below 0.6 % at 1400-10080 K, 5 % at
  // 2e4 K, 11 % at 3e4 K); they are blended linearly over 0.3445-0.3845 um so that the
  // coefficient is continuous in lambda (an ARCHE choice).
  double s;
  if (lam >= 0.3845)
    s = hm_ff_sum(kHmFfRed, lam, th_pow);
  else if (lam <= 0.3445)
    s = hm_ff_sum(kHmFfBlue, lam, th_pow);
  else {
    const double w = (lam - 0.3445) / 0.04;
    s = w * hm_ff_sum(kHmFfRed, lam, th_pow) +
        (1.0 - w) * hm_ff_sum(kHmFfBlue, lam, th_pow);
  }
  return s > 0.0 ? 1.0e-29 * s : 0.0;
}

// The CIA tables of cooling/gas_opacity_cia.h as alpha [cm^5] (10^value; 0 for
// kLog10Zero), converted once.
template <int NT>
struct CiaLinear {
  double a[NT][gas_opacity_cia::kNNu];
};
// ID distinguishes the tables (one static per table).
template <int ID, int NT>
const CiaLinear<NT>& cia_linear(const double (&tab)[NT][gas_opacity_cia::kNNu]) {
  static const CiaLinear<NT> t = [&tab] {
    CiaLinear<NT> r{};
    for (int j = 0; j < NT; ++j)
      for (int k = 0; k < gas_opacity_cia::kNNu; ++k)
        r.a[j][k] = tab[j][k] <= gas_opacity_cia::kLog10Zero
                        ? 0.0
                        : std::pow(10.0, tab[j][k]);
    return r;
  }();
  return t;
}

// Row j and weight wt of log10 T (clamped to the table, top row index lgT_max).
template <int NT>
void cia_row(double lgT, double lgT_max, int& j, double& wt) {
  namespace c = gas_opacity_cia;
  const double lt = std::fmin(std::fmax(lgT, c::kLogT0), lgT_max);
  const double ft = (lt - c::kLogT0) / c::kDLogT;
  j = static_cast<int>(ft);
  if (j > NT - 2) j = NT - 2;
  wt = ft - j;
}

// alpha [cm^5] at column k, weight wn of ln nu~ (bilinear in alpha on the table
// grid of log10 T and ln nu~).
template <int NT>
double cia_at(const CiaLinear<NT>& t, int j, double wt, int k, double wn) {
  return (1.0 - wt) * ((1.0 - wn) * t.a[j][k] + wn * t.a[j][k + 1]) +
         wt * ((1.0 - wn) * t.a[j + 1][k] + wn * t.a[j + 1][k + 1]);
}

// The factors of the 64 nodes of gas_mean_opacity that depend on T alone, as
// kNodeFactors arrays of kNodes values each (offsets below): s_hmbf = hm_bf x stim,
// the H- ff coefficient, nu^-3, the share of the node cell above the H bf edge, the two
// CIA coefficients and their low-frequency factor (all 0 above the CIA data), and
// lambda^-4 with the H and H2 Rayleigh polynomials.
enum NodeFactor : int {
  kSHmbf, kSff, kInu3, kCov, kLowFreq, kCiaHH, kCiaHe, kIl4, kScaH, kScaH2,
  kNodeFactors
};
using NodeFactorArray = std::array<double, kNodeFactors * kNodes>;

inline void eval_node_factors(double T, NodeFactorArray& f) {
  namespace c = gas_opacity_cia;
  const auto& N = nodes();
  const double kT = phys::k_B * T;
  const double lgT = std::log10(T);
  const auto th_pow = hm_ff_theta_powers(T);
  constexpr double kLamCut = 0.1823;  // [um]
  const double ff_cut = hm_ff_tab(kLamCut, th_pow);
  constexpr double kChiH = 13.598434 * phys::eV_to_erg;  // [erg]
  // The share of the node cell [ln x_k - du/2, ln x_k + du/2] above the H bf edge
  // ln x_0 (Rosseland sum).
  const double ln_x0H = std::log(kChiH / kT);
  const double du = N.lnx[1] - N.lnx[0];
  std::array<double, kNodes> lam{};  // [um]
  double* const s_hmbf = &f[kSHmbf * kNodes];
  double* const inu3 = &f[kInu3 * kNodes];
  double* const cov = &f[kCov * kNodes];
  double* const il4 = &f[kIl4 * kNodes];
  double* const sca_H = &f[kScaH * kNodes];
  double* const sca_H2 = &f[kScaH2 * kNodes];
  const double* const x_node = N.x.data();
  const double* const lnx = N.lnx.data();
  for (int k = 0; k < kNodes; ++k) {
    const double x = x_node[k];
    const double nu = x * kT / phys::h_P;  // [Hz]
    lam[k] = 1.0e4 * phys::c_light / nu;
    const double lamA = 1.0e4 * lam[k];  // [Angstrom]
    inu3[k] = 1.0 / (nu * nu * nu);
    // fmin(1, fmax(0, c)) and fmax(lamA, 1300) as selections, which vectorise.
    const double cv = (lnx[k] - ln_x0H) / du + 0.5;
    cov[k] = cv > 0.0 ? (cv < 1.0 ? cv : 1.0) : 0.0;
    const double la = lamA > 1300.0 ? lamA : 1300.0;
    const double il2 = 1.0 / (la * la);
    il4[k] = il2 * il2;
    sca_H[k] = 5.799e-13 + il2 * (1.422e-6 + il2 * 2.784);
    sca_H2[k] = 8.14e-13 + il2 * (1.28e-6 + il2 * 1.61);
  }
  for (int k = 0; k < kNodes; ++k) s_hmbf[k] = hm_bf(lam[k]) * N.stim[k];
  // hm_ff_tab at the nodes.  lambda falls with k, so the nodes of each branch are
  // contiguous: the red table, the blend, the blue table, the lambda^3 continuation.
  double* const sff = &f[kSff * kNodes];
  int k_red = 0;
  while (k_red < kNodes && lam[k_red] >= 0.3845) ++k_red;
  int k_blend = k_red;
  while (k_blend < kNodes && lam[k_blend] > 0.3445) ++k_blend;
  int k_cut = k_blend;
  while (k_cut < kNodes && lam[k_cut] >= kLamCut) ++k_cut;
  for (int k = 0; k < k_red; ++k) sff[k] = hm_ff_sum(kHmFfRed, lam[k], th_pow);
  for (int k = k_red; k < k_blend; ++k) sff[k] = hm_ff_tab(lam[k], th_pow);
  for (int k = k_blend; k < k_cut; ++k) sff[k] = hm_ff_sum(kHmFfBlue, lam[k], th_pow);
  for (int k = 0; k < k_red; ++k) sff[k] = sff[k] > 0.0 ? 1.0e-29 * sff[k] : 0.0;
  for (int k = k_blend; k < k_cut; ++k) sff[k] = sff[k] > 0.0 ? 1.0e-29 * sff[k] : 0.0;
  for (int k = k_cut; k < kNodes; ++k)
    sff[k] = ff_cut * (lam[k] / kLamCut) * (lam[k] / kLamCut) * (lam[k] / kLamCut);
  // CIA: rows in log10 T for both tables, ln nu~ = ln x + ln(T / (hc/k)).
  const auto& cia_hh = cia_linear<0>(c::kH2H2Table);
  const auto& cia_he = cia_linear<1>(c::kH2HeTable);
  int j_hh = 0, j_he = 0;
  double wt_hh = 0.0, wt_he = 0.0;
  cia_row<c::kH2H2NT>(lgT, c::kH2H2LogTMax, j_hh, wt_hh);
  cia_row<c::kH2HeNT>(lgT, c::kH2HeLogTMax, j_he, wt_he);
  const double ln_shift = std::log(T / kHcK);
  const double ln_max = c::kLnNu0 + c::kDLnNu * (c::kNNu - 1);
  double* const low = &f[kLowFreq * kNodes];
  double* const hh = &f[kCiaHH * kNodes];
  double* const he = &f[kCiaHe * kNodes];
  for (int k = 0; k < kNodes; ++k) {
    double ln = N.lnx[k] + ln_shift;  // ln(nu~ / cm^-1)
    if (ln <= ln_max) {
      double lowfreq = 1.0;  // alpha ~ nu~^2 below the first column
      if (ln < c::kLnNu0) {
        lowfreq = std::exp(2.0 * (ln - c::kLnNu0));
        ln = c::kLnNu0;
      }
      const double fn = (ln - c::kLnNu0) / c::kDLnNu;
      int kn = static_cast<int>(fn);
      if (kn > c::kNNu - 2) kn = c::kNNu - 2;
      const double wn = fn - kn;
      low[k] = lowfreq;
      hh[k] = cia_at(cia_hh, j_hh, wt_hh, kn, wn);
      he[k] = cia_at(cia_he, j_he, wt_he, kn, wn);
    } else {
      low[k] = hh[k] = he[k] = 0.0;
    }
  }
}

// eval_node_factors at T, kept per thread for the last temperatures (the Newton
// matrix's species columns and the output opacity repeat them).
inline const NodeFactorArray& node_factors(double T) {
  thread_local ExactMemo<1, kNodeFactors * kNodes, 4> memo;
  bool hit = false;
  NodeFactorArray& f = memo.slot({T}, hit);
  if (!hit) eval_node_factors(T, f);
  return f;
}

}  // namespace gas_opacity_detail

inline GasPlanckMeans gas_planck_means(double T, double rho, double n_H, double n_Hp,
                                       double n_e, double n_Hm, double n_H2,
                                       double n_He, bool include_ground_H = true);

struct GasExtinctionSpectrum {
  struct Node {
    double below_edge, above_edge, edge_fraction;
  };
  std::array<Node, gas_opacity_detail::kNodes> nodes;

  // Grey dust adds true absorption to each gas extinction node [cm^2 g^-1].
  double rosseland(double rho, double k_dust) const {
    const auto& weights = gas_opacity_detail::nodes().wR;
    const double dust = rho * k_dust;
    double inverse = 0.0;
    for (std::size_t k = 0; k < nodes.size(); ++k) {
      const auto& n = nodes[k];
      if (n.edge_fraction < 1.0) {
        const double total = n.below_edge + dust;
        if (!(total > 0.0)) return 0.0;
        inverse += weights[k] * (1.0 - n.edge_fraction) / total;
      }
      if (n.edge_fraction > 0.0)
        inverse += weights[k] * n.edge_fraction / (n.above_edge + dust);
    }
    return inverse > 0.0 ? (1.0 / rho) / inverse : 0.0;
  }
};

// Planck and Rosseland means [cm^2 g^-1] at T [K] and mass density rho [g cm^-3]
// from the number densities [cm^-3] of H, H+, e, H-, H2 and He. All inputs finite;
// negative densities are taken as 0. kR = 0 when the total extinction vanishes at
// some node (no absorber and no scatterer). kR is the 64-node sum below; kP and kP_em
// are gas_planck_means's (converged integrals; the 64-node Planck sum of the H- bf term
// is off by up to 3.5 dex at 100-200 K, see the tables below).
// KeepSpectrum retains the extinction nodes for adding dust before the
// Rosseland average and skips the gas-only means and opaque_all test.
template <bool KeepSpectrum = false>
inline auto gas_mean_opacity(double T, double rho, double n_H, double n_Hp,
                                       double n_e, double n_Hm, double n_H2,
                                       double n_He) {
  namespace d = gas_opacity_detail;
  const auto& N = d::nodes();
  n_H = std::fmax(n_H, 0.0);
  n_Hp = std::fmax(n_Hp, 0.0);
  n_e = std::fmax(n_e, 0.0);
  n_Hm = std::fmax(n_Hm, 0.0);
  n_H2 = std::fmax(n_H2, 0.0);
  n_He = std::fmax(n_He, 0.0);
  const double kT = phys::k_B * T;
  const auto& f = d::node_factors(T);
  const double* const s_hmbf = &f[d::kSHmbf * d::kNodes];
  const double* const sff = &f[d::kSff * d::kNodes];
  const double* const inu3 = &f[d::kInu3 * d::kNodes];
  const double* const cov = &f[d::kCov * d::kNodes];
  const double* const low = &f[d::kLowFreq * d::kNodes];
  const double* const hh = &f[d::kCiaHH * d::kNodes];
  const double* const he = &f[d::kCiaHe * d::kNodes];
  const double* const il4 = &f[d::kIl4 * d::kNodes];
  const double* const sca_H = &f[d::kScaH * d::kNodes];
  const double* const sca_H2 = &f[d::kScaH2 * d::kNodes];
  const double Pe_nH = n_e * kT * n_H;  // electron pressure x n(H)
  const double ff_H = 3.692e8 / std::sqrt(T) * n_e * n_Hp;
  constexpr double kSigmaT = 6.6524587e-25;  // [cm^2]
  const double inv_rho = 1.0 / rho;
  // H bf: in the Rosseland sum only, on the share cov of the node cell above the edge
  // (1/kappa averaged over the cell, so that the edge moves through the nodes
  // continuously in T); its Planck mean is gas_planck_means's closed form.
  std::array<double, d::kNodes> tot{}, ab_Hbf{};
  for (int k = 0; k < d::kNodes; ++k) {
    // In this order the compiler fuses the same product as in node order (an ulp of kR
    // otherwise).
    double ab = Pe_nH * sff[k];
    ab += n_Hm * s_hmbf[k];
    ab += ff_H * N.stim[k] * inu3[k];
    ab += low[k] * n_H2 * (n_H2 * hh[k] + n_He * he[k]);
    const double sca_mol = n_H * il4[k] * sca_H[k] + n_H2 * il4[k] * sca_H2[k];
#ifdef __FP_FAST_FMA
    // The vectoriser takes the invariant n_e sigma_T out of the loop, which would drop
    // the fused multiply-add of the scalar expression and move kR by an ulp.
    const double sca = std::fma(n_e, kSigmaT, sca_mol);
#else
    const double sca = sca_mol + n_e * kSigmaT;
#endif
    tot[k] = ab + sca;
    ab_Hbf[k] = cov[k] > 0.0 ? n_H * 2.815e29 * inu3[k] * N.stim[k] : 0.0;
  }
  double sR = 0.0;
  bool opaque_all = true;
  GasExtinctionSpectrum spectrum;
  if constexpr (KeepSpectrum) {
    for (int k = 0; k < d::kNodes; ++k)
      spectrum.nodes[k] = {tot[k], tot[k] + ab_Hbf[k], cov[k]};
  } else {
    // The terms of the two parts of each node cell (vectorised), summed in node order.
    std::array<double, d::kNodes> below{}, above{};
    for (int k = 0; k < d::kNodes; ++k) {
      below[k] = N.wR[k] * (1.0 - cov[k]) / (tot[k] > 0.0 ? tot[k] : 1.0);
      above[k] = N.wR[k] * cov[k] / (cov[k] > 0.0 ? tot[k] + ab_Hbf[k] : 1.0);
    }
    for (int k = 0; k < d::kNodes; ++k) {
      if (cov[k] < 1.0) {
        if (tot[k] > 0.0)
          sR += below[k];
        else
          opaque_all = false;
      }
      if (cov[k] > 0.0) sR += above[k];
    }
  }
  if constexpr (KeepSpectrum) {
    return spectrum;
  } else {
    const GasPlanckMeans pm = gas_planck_means(T, rho, n_H, n_Hp, n_e, n_Hm, n_H2, n_He);
    GasMeanOpacity r;
    r.kP = pm.kP;
    r.kP_em = pm.kP_em;
    r.kR = (opaque_all && sR > 0.0) ? inv_rho / sR : 0.0;
    return r;
  }
}

// ─────────────────────────────────────────────────────────────────────────────
// Tabulated means (the cost of ContEmission::abundances_tau).
//
// Every term of kappa_P, kappa_P,em and of the bound kappa_A below is a product of
// number densities times a function of T alone. gas_planck_means and
// gas_rosseland_bound take those functions from tables in log10 T (linear in ln of the
// function, 0.002 dex steps, 1-10^8 K; outside, the 64-node sums), so a call costs a few
// table look-ups instead of the 64-node sum.
//
// The Planck functions are converged integrals: the H- bound-free term integrated from
// its edge (hm_bf_planck), the others on 1024 nodes at 10-5e5 K (on 64 below 10 K and
// above 1e6 K, blended in between; see exact_functions). They differ from the 64-node Planck sums by up to
// 0.018 dex at T >= 1000 K. Below, where the H- bf
// edge x0 = 8763 K / T lies far out on the 64 nodes, the 64-node H- bf term is off by up
// to 0.12 dex at 450-1000 K, 0.35 dex at 300-450 K, 0.9 dex at 200-300 K and 3.5 dex
// at 100-200 K.
//
// kappa_A = sum_k w_R,k (alpha_k + sigma_k [+ the H bf share]) / rho is the
// arithmetic mean with the 64-node Rosseland weights; the Rosseland mean is their
// harmonic mean, so kappa_R <= kappa_A (Jensen), and sqrt(kappa_P kappa_A) bounds the
// depth's effective mean from above. lines_at evaluates kappa_R (gas_mean_opacity) only
// where that bound times the column exceeds kTauThin0; below it the depth is 0.
// ─────────────────────────────────────────────────────────────────────────────
namespace gas_opacity_detail {

// Index of the functions of T: n_Hm, n_H n_e, n_e n_H+, n_H2^2, n_H2 n_He absorption
// (Planck weights), the H- bf emission n_H n_e K_H-(T) (Planck), then the same five
// absorption terms with the Rosseland weights, n_H (Rayleigh + H bf share) and n_H2
// (Rayleigh) with the Rosseland weights.
enum Fn : int {
  kPHmbf, kPHmff, kPHff, kPHH, kPHHe, kPHmEm,
  kRHmbf, kRHmff, kRHff, kRHH, kRHHe, kRH, kRH2, kNFn
};

// The functions of T at T [K] (per unit density product, before dividing by rho), from
// the node sums of gas_mean_opacity on NN nodes.
template <int NN>
std::array<double, kNFn> node_functions(double T) {
  namespace c = gas_opacity_cia;
  const auto& N = nodes_n<NN>();
  std::array<double, kNFn> f{};
  const double kT = phys::k_B * T;
  const double lgT = std::log10(T);
  const auto th_pow = hm_ff_theta_powers(T);
  constexpr double kLamCut = 0.1823;  // [um]
  const double ff_cut = hm_ff_tab(kLamCut, th_pow);
  const double ffH = 3.692e8 / std::sqrt(T);
  constexpr double kChiH = 13.598434 * phys::eV_to_erg;
  const auto& cia_hh = cia_linear<0>(c::kH2H2Table);
  const auto& cia_he = cia_linear<1>(c::kH2HeTable);
  int j_hh = 0, j_he = 0;
  double wt_hh = 0.0, wt_he = 0.0;
  cia_row<c::kH2H2NT>(lgT, c::kH2H2LogTMax, j_hh, wt_hh);
  cia_row<c::kH2HeNT>(lgT, c::kH2HeLogTMax, j_he, wt_he);
  const double ln_shift = std::log(T / kHcK);
  const double ln_max = c::kLnNu0 + c::kDLnNu * (c::kNNu - 1);
  constexpr double kChiHm = 0.75513 * phys::eV_to_erg;
  const double lam_th3 =
      std::pow(phys::h_P * phys::h_P / (2.0 * phys::pi * phys::m_e * kT), 1.5);
  constexpr double kMH = phys::m_p + phys::m_e;
  const double lnK_Hm = std::log(0.25 * lam_th3) +
                        1.5 * std::log((kMH + phys::m_e) / kMH) + kChiHm / kT;
  const double ln_x0H = std::log(kChiH / kT);
  const double du = N.lnx[1] - N.lnx[0];
  for (int k = 0; k < NN; ++k) {
    const double x = N.x[k];
    const double nu = x * kT / phys::h_P;
    const double lam = 1.0e4 * phys::c_light / nu;
    const double lamA = 1.0e4 * lam;
    const double inu3 = 1.0 / (nu * nu * nu);
    const double s_hmbf = hm_bf(lam) * N.stim[k];
    const double sff = lam >= kLamCut
                           ? hm_ff_tab(lam, th_pow)
                           : ff_cut * (lam / kLamCut) * (lam / kLamCut) * (lam / kLamCut);
    const double a_ffH = ffH * N.stim[k] * inu3;
    double a_hh = 0.0, a_he = 0.0;
    {
      double ln = N.lnx[k] + ln_shift;
      if (ln <= ln_max) {
        double lowfreq = 1.0;
        if (ln < c::kLnNu0) {
          lowfreq = std::exp(2.0 * (ln - c::kLnNu0));
          ln = c::kLnNu0;
        }
        const double fn = (ln - c::kLnNu0) / c::kDLnNu;
        int kn = static_cast<int>(fn);
        if (kn > c::kNNu - 2) kn = c::kNNu - 2;
        const double wn = fn - kn;
        a_hh = lowfreq * cia_at(cia_hh, j_hh, wt_hh, kn, wn);
        a_he = lowfreq * cia_at(cia_he, j_he, wt_he, kn, wn);
      }
    }
    const double cov = std::fmin(1.0, std::fmax(0.0, (N.lnx[k] - ln_x0H) / du + 0.5));
    const double la = std::fmax(lamA, 1300.0);
    const double il2 = 1.0 / (la * la);
    const double il4 = il2 * il2;
    const double sca_H = il4 * (5.799e-13 + il2 * (1.422e-6 + il2 * 2.784));
    const double sca_H2 = il4 * (8.14e-13 + il2 * (1.28e-6 + il2 * 1.61));
    const double wP = N.wP[k], wR = N.wR[k];
    f[kPHmbf] += wP * s_hmbf;
    f[kPHmff] += wP * kT * sff;
    f[kPHff] += wP * a_ffH;
    f[kPHH] += wP * a_hh;
    f[kPHHe] += wP * a_he;
    if (s_hmbf > 0.0) f[kPHmEm] += s_hmbf * std::exp(N.lnwP[k] + lnK_Hm);
    f[kRHmbf] += wR * s_hmbf;
    f[kRHmff] += wR * kT * sff;
    f[kRHff] += wR * a_ffH;
    f[kRHH] += wR * a_hh;
    f[kRHHe] += wR * a_he;
    f[kRH] += wR * (sca_H + cov * 2.815e29 * inu3 * N.stim[k]);
    f[kRH2] += wR * sca_H2;
  }
  return f;
}

// The H- bound-free Planck functions kPHmbf and kPHmEm as integrals over x from the edge
// x0 = h c / (lambda_0 k T) (lambda_0 = 1.6419 um): x = x0 + t, 16-point Gauss-Legendre
// on the panels t = [0, 1/4], [1/4, 3/4], [3/4, 7/4], ... (each twice as wide as the one
// before) up to x = max(100, x0 + 60),
// normalised by pi^4 / 15. On a fixed grid in ln x the edge would move through the nodes
// and the integral, dominated by x - x0 <~ 1 when x0 >> 1 (T <~ 3000 K), would step in T.
// The emission K_H-(T) e^-x0 is folded into the integrand (K_H- grows as e^x0).
inline void hm_bf_planck(double T, double& f_abs, double& f_em) {
  static constexpr double gx[8] = {0.0950125098376374, 0.2816035507792589,
                                   0.4580167776572274, 0.6178762444026438,
                                   0.7554044083550030, 0.8656312023878318,
                                   0.9445750230732326, 0.9894009349916499};
  static constexpr double gw[8] = {0.1894506104550685, 0.1826034150449236,
                                   0.1691565193950025, 0.1495959888165767,
                                   0.1246289712555339, 0.0951585116824928,
                                   0.0622535239386479, 0.0271524594117541};
  constexpr double kL0 = 1.6419;                          // [um]
  const double kT = phys::k_B * T;
  const double x0 = 1.0e4 * kHcK / (kL0 * T);
  const double x_end = std::fmax(100.0, x0 + 60.0);
  const double lam_th3 =
      std::pow(phys::h_P * phys::h_P / (2.0 * phys::pi * phys::m_e * kT), 1.5);
  constexpr double kMH = phys::m_p + phys::m_e;
  // ln K_H- - x0, with K_H- = 0.25 lam_th^3 ((m_H + m_e) / m_H)^1.5 e^(chi_H- / kT) and
  // chi_H- = 0.75513 eV as in node_functions (the edge h c / lambda_0 with this file's
  // kHcK is 0.755126 eV; the 4e-6 eV difference is kept so that both use the same Saha
  // factor).
  constexpr double kChiHm = 0.75513 * phys::eV_to_erg;
  const double lnKm = std::log(0.25 * lam_th3) +
                      1.5 * std::log((kMH + phys::m_e) / kMH) + (kChiHm / kT - x0);
  double s_abs = 0.0, s_em = 0.0;
  const double span = x_end - x0;
  double a = 0.0, h = 0.25;
  while (a < span) {
    const double b = std::fmin(a + h, span);
    const double c = 0.5 * (a + b), r = 0.5 * (b - a);
    for (int i = 0; i < 16; ++i) {
      const double t = c + (i < 8 ? -r * gx[i] : r * gx[i - 8]);
      const double w = r * gw[i < 8 ? i : i - 8];
      const double x = x0 + t;
      if (x < 0.01) continue;
      const double lam = 1.0e4 * kHcK / (x * T);  // [um]
      const double sig = hm_bf(lam) * -std::expm1(-x);
      // x^3 / (e^x - 1), and its value times e^x0 (= x^3 e^-t / (1 - e^-x))
      const double em1 = -std::expm1(-x);
      const double pl_t = x * x * x * std::exp(-t) / em1;
      s_abs += w * sig * pl_t * std::exp(-x0);
      s_em += w * sig * pl_t;
    }
    a = b;
    h *= 2.0;
  }
  constexpr double kPi4Over15 = 6.493939402266829;
  f_abs = s_abs / kPi4Over15;
  f_em = s_em * std::exp(lnKm) / kPi4Over15;
}

// Planck functions (kP*) from kNodesFine nodes (10-5e5 K) and the H- bf integrals above,
// smooth in T; Rosseland functions (kR*) from the 64 nodes of the kR they bound.
inline constexpr int kNodesFine = 1024;

// Below 10 K and above 1e6 K (the table's extension, where the gas the means serve is
// not found) the Planck functions other than the H- bf terms stay on the 64 nodes, so
// that the extension adds no 1024-node sums to the table's one-time build. Between 5e5
// and 1e6 K their logarithms are blended linearly in ln T from the 1024-node to the
// 64-node values (the H2 CIA terms differ by 7 % at 1e6 K), so that the functions stay
// continuous; at 10 K the two differ by <= 5e-5 dex.
inline std::array<double, kNFn> exact_functions(double T) {
  auto f = node_functions<kNodes>(T);
  if (T >= 10.0 && T < 1.0e6) {
    const auto fine = node_functions<kNodesFine>(T);
    const double w = T <= 5.0e5 ? 0.0 : std::log(T / 5.0e5) / std::log(2.0);
    for (int j = kPHmbf; j <= kPHmEm; ++j)
      f[j] = (w > 0.0 && fine[j] > 0.0 && f[j] > 0.0)
                 ? std::exp((1.0 - w) * std::log(fine[j]) + w * std::log(f[j]))
                 : fine[j];
  }
  hm_bf_planck(T, f[kPHmbf], f[kPHmEm]);
  return f;
}

inline constexpr double kTabLgT0 = 0.0, kTabLgT1 = 8.0, kTabDLgT = 0.002;
inline constexpr int kTabN = 4001;  // (kTabLgT1 - kTabLgT0) / kTabDLgT + 1

// ln of each function on the grid (-inf where it is 0 or below 1e-300, where the
// direct value is subnormal or near it and has lost its relative precision).
struct FnTable {
  std::array<std::array<double, kNFn>, kTabN> ln{};
};

inline const FnTable& fn_table() {
  static const FnTable t = [] {
    FnTable r;
    for (int i = 0; i < kTabN; ++i) {
      const auto f = exact_functions(std::pow(10.0, kTabLgT0 + kTabDLgT * i));
      for (int j = 0; j < kNFn; ++j)
        r.ln[i][j] = f[j] > 1.0e-300 ? std::log(f[j]) : -HUGE_VAL;
    }
    return r;
  }();
  return t;
}

// The functions of T outside the table (T < 1 K, T >= 1e8 K): the 64-node sums, about
// one gas_mean_opacity in cost. At 1e8 K they meet the table within 4e-5 dex, at 1 K
// within 0.02 dex except the H- bf Planck terms: the absorption is 0 on both sides
// (e^-8763), the emission kPHmEm drops from 6e-27 to 0 (tests/gas_mean_opacity.cc [g]).
inline std::array<double, kNFn> outside_functions(double T) {
  return node_functions<kNodes>(T);
}

// The functions j0 <= j < j1 of T (the others are not set): inside the table linear in
// ln f in log10 T. In a cell where the function is 0 at a node (a term that switches on
// or off inside the cell: the 64-node H- bf Rosseland term near 88 K, the CIA terms where
// their frequency range leaves the nodes above 1e6 K, or one that underflows), linear in
// f for the Planck functions and the larger of the two node values for the Rosseland
// ones, which then bound a term that rises or falls monotonically through the cell from
// above (kappa_A must not fall below kappa_R). Outside the table, outside_functions.
inline std::array<double, kNFn> eval_functions_of_T(double T, int j0, int j1) {
  const double lgT = std::log10(T);
  if (!(lgT >= kTabLgT0 && lgT < kTabLgT1)) return outside_functions(T);
  const auto& t = fn_table();
  const double u = (lgT - kTabLgT0) / kTabDLgT;
  int i = static_cast<int>(u);
  if (i > kTabN - 2) i = kTabN - 2;
  const double w = u - i;
  std::array<double, kNFn> f{};
  for (int j = j0; j < j1; ++j) {
    const double a = t.ln[i][j], b = t.ln[i + 1][j];
    if (arche::is_inf(a) || arche::is_inf(b))
      f[j] = j >= kRHmbf ? std::exp(std::fmax(a, b))
                         : (1.0 - w) * std::exp(a) + w * std::exp(b);
    else
      f[j] = std::exp(a + w * (b - a));
  }
  return f;
}

// eval_functions_of_T, kept per thread for the last temperatures and ranges.
inline std::array<double, kNFn> functions_of_T(double T, int j0 = 0, int j1 = kNFn) {
  thread_local ExactMemo<3, kNFn, 8> memo;
  bool hit = false;
  auto& f = memo.slot({T, static_cast<double>(j0), static_cast<double>(j1)}, hit);
  if (!hit) f = eval_functions_of_T(T, j0, j1);
  return f;
}

// The factors of the closed-form H bound-free Planck terms that depend on T alone: the
// Planck absorption a0, e^-x0 and lam_th^3 (see gas_planck_means).
struct GroundHFactors {
  double x0, a0, exp_x0, lam_th3;
};
inline GroundHFactors ground_H_factors(double T) {
  thread_local ExactMemo<1, 4, 4> memo;
  bool hit = false;
  auto& v = memo.slot({T}, hit);
  if (!hit) {
    const double kT = phys::k_B * T;
    constexpr double kChiH = 13.598434 * phys::eV_to_erg;
    const double x0 = kChiH / kT;
    const double nu0 = kChiH / phys::h_P;
    const double sig0 = 2.815e29 / (nu0 * nu0 * nu0);
    constexpr double kPi4Over15 = 6.493939402266829;
    v = {x0, sig0 * x0 * x0 * x0 / kPi4Over15, std::exp(-x0),
         std::pow(phys::h_P * phys::h_P / (2.0 * phys::pi * phys::m_e * kT), 1.5)};
  }
  return {v[0], v[1], v[2], v[3]};
}

}  // namespace gas_opacity_detail

// kappa_P and kappa_P,em [cm^2 g^-1] from the tabulated functions of T. Same inputs as
// gas_mean_opacity; the tables give kappa_P and kappa_P,em within 2e-3 of the functions
// evaluated directly (tests/gas_mean_opacity.cc [g]).
inline GasPlanckMeans gas_planck_means(double T, double rho, double n_H, double n_Hp,
                                       double n_e, double n_Hm, double n_H2,
                                       double n_He, bool include_ground_H) {
  namespace d = gas_opacity_detail;
  n_H = std::fmax(n_H, 0.0);
  n_Hp = std::fmax(n_Hp, 0.0);
  n_e = std::fmax(n_e, 0.0);
  n_Hm = std::fmax(n_Hm, 0.0);
  n_H2 = std::fmax(n_H2, 0.0);
  n_He = std::fmax(n_He, 0.0);
  const auto f = d::functions_of_T(T, d::kPHmbf, d::kPHmEm + 1);
  const double nHne = n_H * n_e;
  const double common = nHne * f[d::kPHmff] + n_e * n_Hp * f[d::kPHff] +
                        n_H2 * (n_H2 * f[d::kPHH] + n_He * f[d::kPHHe]);
  double sP = n_Hm * f[d::kPHmbf] + common;
  double sP_em = nHne * f[d::kPHmEm] + common;
  // Planck mean of the H bound-free term in closed form: with sigma = sigma_0 (x_0/x)^3
  // above x_0 = chi_H / kT, int sigma (1 - e^-x) x^3 / (e^x - 1) dx = sigma_0 x_0^3
  // e^-x_0, over int x^3 / (e^x - 1) dx = pi^4 / 15. Its emission (kP_em) is n(H+) n(e)
  // K_H times the same with K_H e^-x_0 = lam_th^3 (m_H / m_p)^3/2 (z_H / (z_H+ z_e) =
  // 1), free of the large exponentials.
  if (include_ground_H) {
    const d::GroundHFactors g = d::ground_H_factors(T);
    constexpr double kMH = phys::m_p + phys::m_e;
    if (g.x0 < 700.0) sP += n_H * g.a0 * g.exp_x0;
    sP_em += n_Hp * n_e * g.a0 * g.lam_th3 * std::pow(kMH / phys::m_p, 1.5);
  }
  GasPlanckMeans r;
  r.kP = sP / rho;
  r.kP_em = sP_em / rho;
  return r;
}

// Equivalent depth for the reverse-rate dilution and the gas and dust
// Planck emission coefficients [cm^2 g^-1] of the two grey sources
// (source function eta / alpha, Rybicki & Lightman 1979, Sect. 1.2).
struct ContinuumPhotons {
  double tau = 0.0;
  double gas = 0.0, dust = 0.0;
};

// (1 - exp(-tau_P)) / kappa_P [g cm^-2], including the transparent limit.
inline double continuum_emission_column(double kP, double column) {
  const double tP = kP * column;
  return tP > 1.0e-8 ? -std::expm1(-tP) / kP : column * (1.0 - 0.5 * tP);
}

inline double continuum_photon_tau(double dilution) {
  // The cap changes the physical dilution by at most one double-precision ulp.
  constexpr double cap = 0x1.fffffffffffffp-1;
  return -std::log1p(-std::min(dilution, cap));
}

// kappa_A [cm^2 g^-1], the upper bound of gas_mean_opacity's kR above, tabulated and
// multiplied by kBoundMargin = 1.25 so that the table error cannot take it below kR. Each
// tabulated Rosseland function is at least 0.905 of its direct value (H2-H2 CIA at
// 1.48e6 K; the n_H term 0.919 at 5481 K, where the H bf share sets in;
// tests/gas_mean_opacity.cc [g]), so 1.25 x 0.905 = 1.13 > 1, except the 64-node H- bf term below 200 K (down to 0.02 near 100 K, where
// the edge steps through the nodes). That term does not need the bound there: it is
// non-zero only at x > x0 = 8763 K / T > 44, where the Rosseland weights sum to ~1e-14,
// so kR (the harmonic mean) is at most (1 + 1e-14) times the arithmetic mean of the
// other terms, which their tables bound with the factor 1.13 (and with no other
// extinction kR = 0).
inline double gas_rosseland_bound(double T, double rho, double n_H, double n_Hp,
                                  double n_e, double n_Hm, double n_H2, double n_He) {
  namespace d = gas_opacity_detail;
  n_H = std::fmax(n_H, 0.0);
  n_Hp = std::fmax(n_Hp, 0.0);
  n_e = std::fmax(n_e, 0.0);
  n_Hm = std::fmax(n_Hm, 0.0);
  n_H2 = std::fmax(n_H2, 0.0);
  n_He = std::fmax(n_He, 0.0);
  constexpr double kSigmaT = 6.6524587e-25;
  const auto f = d::functions_of_T(T, d::kRHmbf, d::kNFn);
  const double s = n_Hm * f[d::kRHmbf] + n_H * n_e * f[d::kRHmff] +
                   n_e * n_Hp * f[d::kRHff] +
                   n_H2 * (n_H2 * f[d::kRHH] + n_He * f[d::kRHHe]) + n_H * f[d::kRH] +
                   n_H2 * f[d::kRH2] + n_e * kSigmaT;
  constexpr double kBoundMargin = 1.25;
  return kBoundMargin * s / rho;
}

// The thin side of lines_at's depth. With tau_A = sqrt(kappa_P kappa_A) x column >= tau
// (the bound): tau_A <= kTauThin0, tau = 0 and kappa_R is not evaluated; tau_A >=
// kTauThin1, the depth itself; between, the depth times a smooth step in ln tau_A
// (cont_thin_weight), so tau is continuous in T and y. The depth dropped is below
// kTauThin1 = 1e-4 (below 1e-5 outside the band).
inline constexpr double kTauThin0 = 1.0e-5, kTauThin1 = 1.0e-4;

// The smooth step of the band: 0 at tau_A <= kTauThin0, 1 at tau_A >= kTauThin1,
// u^2 (3 - 2 u) in between with u = ln(tau_A / kTauThin0) / ln(kTauThin1 / kTauThin0).
inline double cont_thin_weight(double tau_A) {
  if (!(tau_A > kTauThin0)) return 0.0;
  if (tau_A >= kTauThin1) return 1.0;
  const double u = std::log(tau_A / kTauThin0) / std::log(kTauThin1 / kTauThin0);
  return u * u * (3.0 - 2.0 * u);
}

// gas_mean_opacity at the abundances y (per H nucleus) of a primordial or metal species
// set Sp, n_H [cm^-3], T [K]; rho = n_H mH m_p.
template <class Sp, int N_sp>
GasMeanOpacity gas_mean_opacity_abund(const std::array<double, N_sp>& y, double nH,
                                      double T, double mH) {
  const double rho = nH * (mH * phys::m_p);
  return gas_mean_opacity(T, rho, y[Sp::H] * nH, y[Sp::Hp] * nH, y[Sp::e] * nH,
                          y[Sp::Hm] * nH, y[Sp::H2] * nH, y[Sp::He] * nH);
}

}  // namespace arche
