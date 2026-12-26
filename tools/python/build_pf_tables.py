#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""Rebuild the H3+ and CH3 partition-function tables in data/*.h5.

H3+ (group partition_functions/sp5 of data/primordial.h5 and
data/metal_grain.h5): the ExoMol MiZATeP states put the energy zero at J = 0,
a level with no allowed nuclear-spin state (g = 0).  The lowest allowed level
is (J, G) = (1, 1) at E0 = 64.121 cm^-1 (g = 6), and the reaction energies of
the networks are measured from it.  The table is re-referenced to that level:

    Q'(T) = sum_i g_i exp(-c2 (E_i - E0) / T)          T <= T_SWITCH_H3P
    Q'(T) = Q_old(T) exp(c2 E0 / T)                    T >  T_SWITCH_H3P

The first line sums the MiZATeP states on a 1 K grid; above T_SWITCH_H3P the
existing table (2-9000 K) is kept, re-referenced.  Q' -> 6 as T -> 0, so
z = Q'/8 -> 0.75.

CH3 (group sp20 of data/metal_grain.h5): the ExoMol AYYJ partition function
(1-2000 K, 1 K steps), whose states include the N = 0 ground level (g = 8).

Usage:
    tools/python/build_pf_tables.py --download-dir DIR [--data-dir data]

The ExoMol files are downloaded into DIR (outside the repository is fine) if
they are not there; their SHA-256 sums are printed so a rebuild can be checked.
"""
from __future__ import annotations

import argparse
import bz2
import hashlib
import os
import urllib.request

import h5py
import numpy as np
from numpy.typing import NDArray

C2_CM_K = 1.438776877  # second radiation constant hc/k_B [cm K] (CODATA 2022)
E0_H3P_CM = 64.121  # lowest allowed H3+ level (J, G) = (1, 1) [cm^-1]
T_SWITCH_H3P = 1000.0  # [K] level sum below, re-referenced old table above

URLS = {
    "h3p_states": "https://www.exomol.com/db/H3_p/1H3_p/MiZATeP/1H3_p__MiZATeP.states.bz2",
    "ch3_pf": "https://www.exomol.com/db/CH3/12C-1H3/AYYJ/12C-1H3__AYYJ.pf",
}


def fetch(key: str, ddir: str) -> str:
    """Download URLS[key] into ddir unless present; print its SHA-256."""
    path = os.path.join(ddir, os.path.basename(URLS[key]))
    if not os.path.exists(path):
        req = urllib.request.Request(URLS[key], headers={"User-Agent": "arche-build-pf-tables"})
        with urllib.request.urlopen(req, timeout=300) as r, open(path, "wb") as f:
            f.write(r.read())
    with open(path, "rb") as f:
        print(f"{os.path.basename(path)}  sha256={hashlib.sha256(f.read()).hexdigest()}")
    return path


def read_states(path: str) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Energies [cm^-1] and total degeneracies of an ExoMol .states(.bz2) file."""
    opener = bz2.open if path.endswith(".bz2") else open
    E: list[float] = []
    g: list[float] = []
    with opener(path, "rt") as f:
        for line in f:
            p = line.split()
            E.append(float(p[1]))
            g.append(float(p[2]))
    return np.asarray(E, dtype=np.float64), np.asarray(g, dtype=np.float64)


def level_sum(E: NDArray[np.float64], g: NDArray[np.float64], E0: float,
              T: NDArray[np.float64]) -> NDArray[np.float64]:
    """sum_i g_i exp(-c2 (E_i - E0) / T) over the allowed levels (g > 0)."""
    m = g > 0
    dE = (E[m] - E0) * C2_CM_K  # [K]
    gm = g[m]
    return np.array([np.sum(gm * np.exp(-dE / t)) for t in T], dtype=np.float64)


def h3p_table(states: str, T_old: NDArray[np.float64],
              Q_old: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    E, g = read_states(states)
    m = g > 0
    E0 = float(E[m].min())
    assert abs(E0 - E0_H3P_CM) < 1e-6, E0
    assert np.all(g[E < E0] == 0.0)
    T_lo = np.arange(1.0, T_SWITCH_H3P + 0.5, 1.0)
    Q_lo = level_sum(E, g, E0, T_lo)
    hi = T_old > T_SWITCH_H3P
    T_hi = T_old[hi]
    Q_hi = Q_old[hi] * np.exp(C2_CM_K * E0 / T_hi)
    # continuity check at the switch
    q_old_sw = float(np.interp(T_SWITCH_H3P, T_old, Q_old)) * np.exp(C2_CM_K * E0 / T_SWITCH_H3P)
    print(f"H3+: E0 = {E0} cm^-1; at {T_SWITCH_H3P:g} K level sum / re-referenced table - 1 = "
          f"{Q_lo[-1] / q_old_sw - 1:+.2e}; Q'(1 K) = {Q_lo[0]:.6f}")
    return np.concatenate([T_lo, T_hi]), np.concatenate([Q_lo, Q_hi])


def ch3_table(pf: str) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    d = np.loadtxt(pf, dtype=np.float64)
    print(f"CH3: {len(d)} points, {d[0, 0]:g}-{d[-1, 0]:g} K; Q(1 K) = {d[0, 1]:.4f}")
    return d[:, 0].copy(), d[:, 1].copy()


def write(h5: str, sp: str, name: str, T: NDArray[np.float64], Q: NDArray[np.float64],
          source: str) -> None:
    with h5py.File(h5, "r+") as f:
        g = f["partition_functions"][sp]
        for k in ("T", "pf"):
            del g[k]
        g.create_dataset("T", data=T)
        g.create_dataset("pf", data=Q)
        g.attrs["n_points"] = np.int32(len(T))
        g.attrs["name"] = name
        g.attrs["source"] = source
    print(f"wrote {h5}:{sp} ({len(T)} points)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--download-dir", required=True)
    ap.add_argument("--data-dir", default="data")
    a = ap.parse_args()
    os.makedirs(a.download_dir, exist_ok=True)
    prim = os.path.join(a.data_dir, "primordial.h5")
    metal = os.path.join(a.data_dir, "metal_grain.h5")

    with h5py.File(prim, "r") as f:
        g = f["partition_functions/sp5"]
        T_old = g["T"][:].astype(np.float64)
        Q_old = g["pf"][:].astype(np.float64)
    if "source" in h5py.File(prim, "r")["partition_functions/sp5"].attrs:
        raise SystemExit("sp5 is already rebuilt; restore the original table first")
    T_h, Q_h = h3p_table(fetch("h3p_states", a.download_dir), T_old, Q_old)
    src_h = (f"ExoMol MiZATeP states summed from (J,G)=(1,1) at {E0_H3P_CM} cm-1 for T<={T_SWITCH_H3P:g} K; "
             "above, the previous ExoMol table times exp(c2*E0/T)")
    write(prim, "sp5", "H3p", T_h, Q_h, src_h)
    write(metal, "sp5", "H3p", T_h, Q_h, src_h)

    T_c, Q_c = ch3_table(fetch("ch3_pf", a.download_dir))
    write(metal, "sp20", "CH3", T_c, Q_c, "ExoMol AYYJ (Adam et al. 2019) partition function")


if __name__ == "__main__":
    main()
