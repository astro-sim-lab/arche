#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""Level-resolved radiative recombination coefficients of hydrogen.

Computes alpha_nl(T), the direct (no cascade) radiative recombination
coefficient H+ + e -> H(n, l) + photon, from exact non-relativistic hydrogenic
photoionization cross sections and the Milne relation, and prints the table of
f_n = alpha_n / alpha_B used by src/include/kinetics/hydrogen_excitation.h
(photo-reverse weights, n = 2s, 2p, 3, 4, 5).

Method (atomic units, infinite nuclear mass, Z = 1):
  * bound radial functions u_nl = r R_nl from the associated Laguerre
    polynomials, normalized numerically;
  * energy-normalized continuum functions u_El' (E = k^2/2 Hartree) by Numerov
    integration of u'' = [l'(l'+1)/r^2 - 2/r - 2E] u from the Frobenius series
    at r = 0, normalized to the local WKB amplitude sqrt(2/(pi p(r))) averaged
    over r in [0.6, 1] r_max (this is the delta(E - E') normalization);
  * sigma_nl(E) = (4 pi^2 alpha a0^2 / 3) (E + 1/(2n^2))
                  sum_{l'=l+-1} max(l, l') |<El'|r|nl>|^2 / (2l + 1)
    (Bethe & Salpeter 1957, Sect. 69-71; the length form);
  * Milne relation through detailed balance in a Planck field, with
    [n_nl / (n_e n_p)]_Saha = (g_nl / (g_e g_p)) (h^2 / 2 pi m_e k T)^(3/2)
    exp(chi_n / kT), g_nl = 2(2l+1), g_e = 2, g_p = 1:
      alpha_nl(T) = (2l+1) (h^2 / 2 pi m_e k T)^(3/2) (8 pi / c^2)
                    int nu^2 sigma_nl(nu) exp(-(h nu - chi_n) / kT) d nu.

Checks printed: sigma_1s at threshold (exact 6.304e-18 cm^2), alpha_nl at
10^4 K against Osterbrock & Ferland (2006) Table 2.1 (from Burgess 1965),
and sum_{n>=2} alpha_n (exact up to n = N_EXACT, Kramers tail scaled to the
exact n = N_EXACT value above) against the case-B fit of ARCHE row 2
(Hui & Gnedin 1997, rate_laws.h r1_Hp_rec_caseB).

Usage:  python3 tools/python/gen_h_level_recombination.py [--nexact 12]
Takes about ten minutes on one core (numpy >= 2.0 only, for np.trapezoid).
Convergence: h = 0.01 a0 or r_max = 3000 a0 change f_n by <= 3.4e-4 (relative).
"""
from __future__ import annotations

import argparse
import math

import numpy as np
from numpy.typing import NDArray

F64 = NDArray[np.float64]

# CODATA 2018 (cgs)
ALPHA_FS = 7.2973525693e-3
A0 = 5.29177210903e-9  # cm
HARTREE_ERG = 4.3597447222071e-11
K_B = 1.380649e-16
H_P = 6.62607015e-27
C_LIGHT = 2.99792458e10
M_E = 9.1093837015e-28

SIGMA0 = 4.0 * math.pi**2 * ALPHA_FS * A0 * A0 / 3.0  # cm^2


def laguerre(k: int, a: float, x: F64) -> F64:
    """Generalized Laguerre polynomial L_k^(a)(x) by the three-term recurrence."""
    l0 = np.ones_like(x)
    if k == 0:
        return l0
    l1 = 1.0 + a - x
    for j in range(1, k):
        l0, l1 = l1, ((2 * j + 1 + a - x) * l1 - (j + a) * l0) / (j + 1)
    return l1


def bound_u(n: int, l: int, r: F64, h: float) -> F64:
    x = 2.0 * r / n
    u = r * x**l * np.exp(-r / n) * laguerre(n - l - 1, 2 * l + 1, x)
    norm = math.sqrt(float(np.sum(u * u)) * h)
    return u / norm


def matrix_elements(lp: int, eps: F64, r: F64, h: float,
                    bounds: dict[tuple[int, int], F64]) -> dict[tuple[int, int], F64]:
    """<E lp | r | n l> for every bound (n, l) in `bounds`, all energies at once."""
    nr = r.size
    g = lp * (lp + 1) / r[1:] ** 2 - 2.0 / r[1:]  # without -2E (added per E)
    keys = list(bounds)
    bmat = np.array([bounds[k_] * r for k_ in keys])  # u_nl(r) r
    ne = eps.size
    a1 = -1.0 / (lp + 1)
    a2 = (2.0 / (lp + 1) - 2.0 * eps) / (4 * lp + 6)

    def series(rr: float) -> F64:
        return rr ** (lp + 1) * (1.0 + a1 * rr + a2 * rr * rr)

    u_prev = series(r[1])
    u_cur = series(r[2])
    acc = np.zeros((len(keys), ne))
    acc += np.outer(bmat[:, 1], u_prev) + np.outer(bmat[:, 2], u_cur)
    c = h * h / 12.0
    i_avg = int(0.6 * nr)
    amp2 = np.zeros(ne)
    navg = 0
    for i in range(2, nr - 1):
        gm = g[i - 2] - 2.0 * eps
        g0 = g[i - 1] - 2.0 * eps
        gp = g[i] - 2.0 * eps
        u_next = (2.0 * u_cur * (1.0 + 5.0 * c * g0) - u_prev * (1.0 - c * gm)) / (1.0 - c * gp)
        acc += np.outer(bmat[:, i + 1], u_next)
        if i >= i_avg:
            ri = r[i]
            p2 = 2.0 * eps + 2.0 / ri - lp * (lp + 1) / ri**2
            p = np.sqrt(p2)
            du = (u_next - u_prev) / (2.0 * h)
            # |amplitude|^2 relative to the WKB amplitude of the normalized function
            amp2 += (u_cur * u_cur + du * du / p2) * p * math.pi / 2.0
            navg += 1
        u_prev, u_cur = u_cur, u_next
        # Rescale to keep the numbers in range (the normalization is at the end).
        if i % 2000 == 0:
            s = np.maximum(np.abs(u_cur), np.abs(u_prev))
            s = np.where(s > 1e100, s, 1.0)
            u_cur /= s
            u_prev /= s
            acc /= s
            amp2 /= s * s
    scale = np.sqrt(amp2 / navg)  # ratio actual / normalized amplitude
    out = {}
    for j, k_ in enumerate(keys):
        out[k_] = acc[j] * h / scale
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nexact", type=int, default=12)
    ap.add_argument("--h", type=float, default=0.005)
    ap.add_argument("--rmax", type=float, default=1500.0)
    args = ap.parse_args()
    nmax = args.nexact
    h = args.h
    r = np.arange(0.0, args.rmax + 0.5 * h, h)
    r[0] = 1e-300
    # Continuum energies (Hartree): 0 is represented by the smallest grid value.
    eps = np.concatenate([np.geomspace(1e-7, 30.0, 420)])
    bounds = {(n, l): bound_u(n, l, r, h) for n in range(1, nmax + 1) for l in range(n)}
    for ub in bounds.values():
        ub[0] = 0.0  # u_nl(0) = 0 (r[0] holds 1e-300 only to avoid 0/0 in g)
    bounds_r0 = bounds
    sigma: dict[tuple[int, int], F64] = {k_: np.zeros(eps.size) for k_ in bounds}
    for lp in range(0, nmax + 1):
        need = {k_: v for k_, v in bounds_r0.items() if abs(k_[1] - lp) == 1}
        if not need:
            continue
        me = matrix_elements(lp, eps, r, h, need)
        for (n, l), m in me.items():
            ephot = eps + 0.5 / n**2
            sigma[(n, l)] += SIGMA0 * ephot * max(l, lp) * m * m / (2 * l + 1)
    import platform
    print(f"# gen_h_level_recombination.py: numpy {np.__version__}, python {platform.python_version()}; "
          f"h = {h} a0, r_max = {args.rmax} a0, n exact <= {nmax}, {eps.size} energies 1e-7-30 Hartree")
    print(f"# sigma_1s(threshold) = {sigma[(1, 0)][0]:.4e} cm^2 (exact 6.304e-18)")
    # Milne relation
    logT = np.round(np.arange(1.0, 6.0001, 0.1), 10)
    eps_full = np.concatenate([[0.0], eps])

    def alpha_nl(n: int, l: int, T: float) -> float:
        s = np.concatenate([[sigma[(n, l)][0]], sigma[(n, l)]])
        e_erg = eps_full * HARTREE_ERG
        nu = (e_erg + 0.5 / n**2 * HARTREE_ERG) / H_P
        kT = K_B * T
        integ = nu * nu * s * np.exp(-e_erg / kT)
        integral = float(np.trapezoid(integ, e_erg)) / H_P  # d nu = dE / h
        lam = (H_P * H_P / (2.0 * math.pi * M_E * kT)) ** 1.5
        return float((2 * l + 1) * lam * 8.0 * math.pi / C_LIGHT**2 * integral)

    def alpha_B_fit(T: float) -> float:
        return float(2.753e-14 * (315614.0 / T) ** 1.5
                     * (1.0 + (115188.0 / T) ** 0.407) ** -2.242)

    print("# alpha_nl(10^4 K) [cm^3 s^-1]; Osterbrock & Ferland 2006 Table 2.1 in ()")
    ref = {(1, 0): 1.58e-13, (2, 0): 2.34e-14, (2, 1): 5.35e-14, (3, 0): 7.81e-15,
           (3, 1): 2.04e-14, (3, 2): 1.73e-14, (4, 0): 3.59e-15, (4, 1): 9.66e-15,
           (4, 2): 1.08e-14, (4, 3): 5.54e-15}
    for k_, a_ref in ref.items():
        a_calc = alpha_nl(*k_, 1.0e4)
        print(f"#   n={k_[0]} l={k_[1]}: {a_calc:.4e} ({a_ref:.3e}) ratio {a_calc / a_ref:.4f}")

    def kramers_alpha(n: int, T: float) -> float:
        # Kramers sigma_n(nu) = 64 pi alpha a0^2 n (nu_n/nu)^3 / (3 sqrt 3), g = 1
        chi = 0.5 / n**2 * HARTREE_ERG
        e_erg = eps_full * HARTREE_ERG
        ephot = e_erg + chi
        sk = 64.0 * math.pi * ALPHA_FS * A0**2 * n / (3.0 * math.sqrt(3.0)) * (chi / ephot) ** 3
        nu = ephot / H_P
        kT = K_B * T
        integral = float(np.trapezoid(nu * nu * sk * np.exp(-e_erg / kT), e_erg)) / H_P
        lam = (H_P * H_P / (2.0 * math.pi * M_E * kT)) ** 1.5
        return float(n * n * lam * 8.0 * math.pi / C_LIGHT**2 * integral)

    print("# check: sum_{n>=2} alpha_n / alpha_B(fit); f_{>5} = 1 - sum_{2..5} f_n")
    print("# logT  f_2s  f_2p  f_3  f_4  f_5  f_gt5  sum_exact_tail/alphaB")
    rows: list[tuple[float, ...]] = []
    for lt in logT:
        T = 10.0**lt
        an = {n: sum(alpha_nl(n, l, T) for l in range(n)) for n in range(2, nmax + 1)}
        g_tail = an[nmax] / kramers_alpha(nmax, T)
        tail = sum(kramers_alpha(n, T) for n in range(nmax + 1, 2001)) * g_tail
        # n > 2000: alpha_n ~ n^-3 at fixed T for large n (Kramers), integral estimate
        tail += kramers_alpha(2000, T) * g_tail * 2000.0 / 2.0
        aB = alpha_B_fit(T)
        f2s = alpha_nl(2, 0, T) / aB
        f2p = alpha_nl(2, 1, T) / aB
        f3, f4, f5 = an[3] / aB, an[4] / aB, an[5] / aB
        tot = (sum(an.values()) + tail) / aB
        rows.append((lt, f2s, f2p, f3, f4, f5, 1 - f2s - f2p - f3 - f4 - f5, tot))
        print(f"{lt:4.1f} {f2s:.5f} {f2p:.5f} {f3:.5f} {f4:.5f} {f5:.5f} "
              f"{1 - f2s - f2p - f3 - f4 - f5:.5f} {tot:.5f}")
    print("# C++ table of hydrogen_excitation.h: f_2s, f_2p, f_3, f_4, f_5 at log10 T")
    for row in rows:
        print("{" + ", ".join(f"{v:.5f}" for v in row[1:6]) + "},  // " + f"{row[0]:.1f}")

if __name__ == "__main__":
    main()
