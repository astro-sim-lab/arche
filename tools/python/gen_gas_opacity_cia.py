#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""Collision-induced absorption tables of H2-H2 and H2-He for the gas mean opacities.

Writes src/include/cooling/gas_opacity_cia.h, the table that
src/include/cooling/gas_opacity.h (gas_mean_opacity) interpolates for the H2-H2 and
H2-He collision-induced absorption in the Planck and Rosseland means at the cell's
abundances (ChemParams::cont_emission = ContEmission::abundances_tau), and for the thin
collision-induced emission (cnt_thin_abund, also ContEmission::abundances).

Input: the HITRAN CIA files (Karman et al. 2019, Icarus 328, 160; Richard et al.
2012, JQSRT 113, 1276) H2-H2_2011.cia (Abel, Frommhold, Li & Hunt 2011, J. Phys.
Chem. A 115, 6805; 200-3000 K, 20-10000 cm^-1) and H2-He_2011.cia (Abel,
Frommhold, Li & Hunt 2012, J. Chem. Phys. 136, 044319; 200-9900 K, 20-20000
cm^-1), from https://hitran.org/cia/ . Each block holds the binary absorption
coefficient alpha(nu~, T) [cm^5 molecule^-2] (absorption coefficient per unit
length = alpha n(H2) n(X); stimulated emission included) on a 1 cm^-1 grid.

Table: log10 alpha on a grid uniform in log10 T (step DLT = 0.025 from log10 200)
and in ln nu~ (step DLN = 0.05 from ln 20 cm^-1 to ln 20000 cm^-1). A grid value is
the mean of alpha over the HITRAN points within +-DLN/2 in ln nu~ (the bin), linearly
interpolated in T between the two HITRAN temperatures that bracket the node; a bin
with no positive value is stored as LOG10_ZERO (taken as 0 by the C++ side, which
converts the table to alpha once and interpolates alpha bilinearly).

Check printed: for the H2 pair at fixed number densities, the Planck mean of the
table (as the C++ side evaluates it: 64-node trapezoid in ln x, x = h nu / kT in
[0.01, 100]) against the same mean of the full-resolution HITRAN data, and against
the thin emissivity fits of Matsukoba et al. (2019, MNRAS 484, 2605, Table A2;
Borysow, Jorgensen & Zheng 1997 data, not used for the emission) through Kirchhoff's law.

Usage:  python3 tools/python/gen_gas_opacity_cia.py H2-H2_2011.cia H2-He_2011.cia \
            > src/include/cooling/gas_opacity_cia.h
(numpy only; about one minute.)  The check goes to stderr.
"""
from __future__ import annotations

import argparse
import math
import sys

import numpy as np
from numpy.typing import NDArray

F64 = NDArray[np.float64]

HC_K = 1.438776877  # h c / k_B [cm K]
LT0 = math.log10(200.0)
DLT = 0.025
LN0 = math.log(20.0)
DLN = 0.05
LN1 = math.log(20000.0)
LOG10_ZERO = -99.0
NX = 64  # frequency nodes of the C++ quadrature (gas_opacity.h kNodes)


def read_cia(path: str) -> list[tuple[float, F64, F64]]:
    """Blocks (T [K], nu~ [cm^-1], alpha [cm^5]) of a HITRAN CIA file."""
    with open(path) as f:
        lines = f.readlines()
    out: list[tuple[float, F64, F64]] = []
    i = 0
    while i < len(lines):
        head = lines[i]
        if not head.strip():
            i += 1
            continue
        n = int(head[40:47])
        t = float(head[47:54])
        d = np.loadtxt(lines[i + 1 : i + 1 + n], dtype=np.float64)
        out.append((t, d[:, 0].copy(), d[:, 1].copy()))
        i += 1 + n
    return out


def to_grid(blocks: list[tuple[float, F64, F64]]) -> tuple[F64, F64, F64]:
    """(T nodes, ln nu~ nodes, log10 alpha [n_T, n_nu]) on the table grid."""
    temps = sorted({b[0] for b in blocks})
    spec = {b[0]: (b[1], b[2]) for b in blocks}  # one block per T in these files
    nu = spec[temps[0]][0]
    for t in temps:
        if not np.array_equal(spec[t][0], nu):
            raise SystemExit("blocks with different wavenumber grids are not handled")
    n_ln = int(round((LN1 - LN0) / DLN)) + 1
    ln_nodes = LN0 + DLN * np.arange(n_ln)
    lnu = np.log(nu)
    binned = np.empty((len(temps), n_ln))
    for j, t in enumerate(temps):
        a = np.maximum(spec[t][1], 0.0)
        for k, c in enumerate(ln_nodes):
            m = np.abs(lnu - c) <= 0.5 * DLN + 1e-12
            binned[j, k] = a[m].mean() if m.any() else 0.0
    lt_max = math.log10(temps[-1])
    n_t = int(math.floor((lt_max - LT0) / DLT + 1e-9)) + 1
    lt_nodes = LT0 + DLT * np.arange(n_t)
    tab = np.empty((n_t, n_ln))
    tarr = np.array(temps)
    for j, lt in enumerate(lt_nodes):
        t = 10.0**lt
        i1 = int(np.searchsorted(tarr, t))
        i1 = min(max(i1, 1), len(tarr) - 1)
        w = (t - tarr[i1 - 1]) / (tarr[i1] - tarr[i1 - 1])
        a = (1.0 - w) * binned[i1 - 1] + w * binned[i1]
        tab[j] = np.where(a > 0.0, np.log10(np.maximum(a, 1e-300)), LOG10_ZERO)
    return lt_nodes, ln_nodes, tab


def x_nodes() -> tuple[F64, F64, F64]:
    """Nodes x_k, Planck and Rosseland trapezoid weights (normalised) of gas_opacity.h."""
    u = np.linspace(math.log(0.01), math.log(100.0), NX)
    x = np.exp(u)
    tw = np.full(NX, u[1] - u[0])
    tw[0] *= 0.5
    tw[-1] *= 0.5
    wp = tw * x**4 / np.expm1(x)
    wr = tw * x**5 * np.exp(x) / np.expm1(x) ** 2
    return x, wp / wp.sum(), wr / wr.sum()


def table_alpha(lt_nodes: F64, tab: F64, t: float, nut: F64) -> F64:
    """alpha at (T, nu~) as gas_opacity.h interpolates it (bilinear in log10 T, ln nu~
    of alpha, the stored log10 alpha converted first, LOG10_ZERO as 0; T clamped to the
    grid; alpha ~ nu~^2 below the first node; 0 above the last)."""
    lt = min(max(math.log10(t), lt_nodes[0]), lt_nodes[-1])
    ft = (lt - LT0) / DLT
    j = min(int(ft), len(lt_nodes) - 2)
    wt = ft - j
    out = np.zeros_like(nut)
    n_ln = tab.shape[1]
    for i, nv in enumerate(nut):
        ln = math.log(nv)
        if ln > LN0 + DLN * (n_ln - 1):
            continue
        scale = 1.0
        if ln < LN0:
            scale = math.exp(2.0 * (ln - LN0))
            ln = LN0
        fn = (ln - LN0) / DLN
        k = min(int(fn), n_ln - 2)
        wn = fn - k
        def lin(v: float) -> float:
            return 0.0 if v <= LOG10_ZERO else 10.0**v
        a = ((1 - wt) * ((1 - wn) * lin(tab[j, k]) + wn * lin(tab[j, k + 1]))
             + wt * ((1 - wn) * lin(tab[j + 1, k]) + wn * lin(tab[j + 1, k + 1])))
        out[i] = scale * a
    return out


def full_alpha(blocks: list[tuple[float, F64, F64]], t: float, nut: F64) -> F64:
    """alpha at full HITRAN resolution, linear in T between blocks (clamped)."""
    temps = np.array(sorted({b[0] for b in blocks}))
    spec = {b[0]: (b[1], b[2]) for b in blocks}
    tc = min(max(t, temps[0]), temps[-1])
    i1 = min(max(int(np.searchsorted(temps, tc)), 1), len(temps) - 1)
    w = (tc - temps[i1 - 1]) / (temps[i1] - temps[i1 - 1])
    nu, a0 = spec[temps[i1 - 1]]
    a = (1 - w) * a0 + w * spec[temps[i1]][1]
    out = np.interp(nut, nu, np.maximum(a, 0.0), left=0.0, right=0.0)
    lo = nut < nu[0]
    out[lo] = a[0] * (nut[lo] / nu[0]) ** 2
    return out


def m19_f(a: list[float], t: float) -> float:
    lg = math.log10(t)
    return 10.0 ** (a[0] + lg * (a[1] + lg * (a[2] + lg * (a[3] + lg * a[4]))))


def check(name: str, blocks: list[tuple[float, F64, F64]], lt_nodes: F64, tab: F64,
          m19: list[float]) -> None:
    """Planck mean per pair density^2 [cm^5]: table/full and full/M19-Kirchhoff."""
    x, wp, _ = x_nodes()
    sigma_sb = 5.670374419e-5
    print(f"# {name}: T [K], Planck mean table/full (64 nodes), full (2000 nodes)/M19", file=sys.stderr)
    xf = np.exp(np.linspace(math.log(0.01), math.log(100.0), 2000))
    wf = xf**4 / np.expm1(xf)
    for t in [200.0, 500.0, 1000.0, 1500.0, 2000.0, 3000.0, 5000.0, 8000.0]:
        nut = x * t / HC_K
        p_tab = float((wp * table_alpha(lt_nodes, tab, t, nut)).sum())
        p_full64 = float((wp * full_alpha(blocks, t, nut)).sum())
        pf = float(np.trapezoid(wf * full_alpha(blocks, t, xf * t / HC_K), np.log(xf))
                   / np.trapezoid(wf, np.log(xf)))
        # Kirchhoff: 4 sigma T^4 kappa_P = 4 pi f n n (per unit volume, pair density 1)
        k19 = 4.0 * math.pi * m19_f(m19, t) / (4.0 * sigma_sb * t**4)
        print(f"#   {t:6.0f}  {p_tab / p_full64:7.4f}  {pf / k19:7.4f}", file=sys.stderr)


def emit(name: str, lt_nodes: F64, ln_nodes: F64, tab: F64) -> str:
    rows = []
    for j in range(tab.shape[0]):
        vals = ", ".join(f"{v:.4f}" for v in tab[j])
        rows.append(f"    {{{vals}}},  // log10 T = {lt_nodes[j]:.5f}")
    body = "\n".join(rows)
    return (f"inline constexpr int k{name}NT = {tab.shape[0]};\n"
            f"inline constexpr double k{name}LogTMax = {lt_nodes[-1]:.5f};\n"
            f"inline constexpr double k{name}Table[{tab.shape[0]}][{tab.shape[1]}] = {{\n"
            f"{body}\n}};\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("h2h2")
    ap.add_argument("h2he")
    a = ap.parse_args()
    b_hh = read_cia(a.h2h2)
    b_he = read_cia(a.h2he)
    lt_hh, ln_nodes, t_hh = to_grid(b_hh)
    lt_he, _, t_he = to_grid(b_he)
    check("H2-H2", b_hh, lt_hh, t_hh, [75.232, -1.4487e2, 65.126, -12.304, 0.84166])
    check("H2-He", b_he, lt_he, t_he, [87.458, -1.6412e2, 75.157, -14.482, 1.0120])
    print(f"""// Copyright (C) 2026 Shingo Hirano and Sho Higashi
// Licensed under the MIT found in the
// https://github.com/astro-sim-lab/arche/blob/main/LICENSE
//
// Generated by tools/python/gen_gas_opacity_cia.py from the HITRAN CIA files
// H2-H2_2011.cia (Abel et al. 2011) and H2-He_2011.cia (Abel et al. 2012); do not
// edit. log10 of the binary absorption coefficient alpha [cm^5] (stimulated emission
// included), bin means over +-{DLN / 2} in ln nu~, on log10 T = {LT0:.5f} + {DLT} j and
// ln(nu~ / cm^-1) = ln 20 + {DLN} k (k = 0..{len(ln_nodes) - 1}, 20-20000 cm^-1).
// {LOG10_ZERO} = no absorption in the bin.  See cooling/gas_opacity.h.
#pragma once

#include "../core/fast_math.h"

namespace arche::gas_opacity_cia {{
inline constexpr double kLogT0 = {LT0:.10f};
inline constexpr double kDLogT = {DLT};
inline constexpr double kLnNu0 = {LN0:.10f};
inline constexpr double kDLnNu = {DLN};
inline constexpr int kNNu = {len(ln_nodes)};
inline constexpr double kLog10Zero = {LOG10_ZERO};
{emit("H2H2", lt_hh, ln_nodes, t_hh)}{emit("H2He", lt_he, ln_nodes, t_he)}}}  // namespace arche::gas_opacity_cia""")


if __name__ == "__main__":
    main()
