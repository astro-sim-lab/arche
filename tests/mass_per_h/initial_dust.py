#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""initial_dust.py — the initial dust of the metal collapse application per H nucleus.

Z_metal fixes the dust and the locked metals per H nucleus with either mass per
H nucleus choice (docs/parameters.md, Mass per H nucleus), so a run with
METAL_MASS_PER_H=composition and METAL_YHE = 0.0789 has the same y of the grains
(the sum of the charge states Gr, Gr+, Gr2+, Gr-, Gr2-; the charge reactions
move the states but conserve the sum), C(s) and O(s) in its first output row as
the default run (constant, He/H = 8.33e-2) at the same Z_metal.  The grains are
built from the per-gram MRN normalisation and the constant m_H; building them
from the cell's m_H changes y_Gr by m_H / m_H,const - 1 = -1.3 %.

usage: initial_dust.py REFERENCE.h5 TEST.h5
Exit status 0 when every compared y agrees to 1e-14 relative, 1 otherwise,
77 (skipped) without h5py or numpy.
"""

from __future__ import annotations

import sys

try:
    import h5py  # type: ignore[import-untyped]
    import numpy as np
    from numpy.typing import NDArray
except ImportError:  # the CTest marks exit status 77 as skipped
    print("initial_dust: h5py or numpy not available, skipped")
    sys.exit(77)

GRAIN: tuple[str, ...] = ("Gr", "Gr+", "Gr2+", "Gr-", "Gr2-")
SPECIES: tuple[str, ...] = ("grains", "C(s)", "O(s)")
TOL: float = 1.0e-14


def first_row(path: str) -> tuple[dict[str, float], float]:
    """y of SPECIES in the first output row ("grains": every charge state), and Z_metal."""
    with h5py.File(path, "r") as f:
        raw = f["y"].attrs["species"]
        names = (raw.decode() if isinstance(raw, bytes) else str(raw)).split(",")
        y0: NDArray[np.float64] = np.asarray(f["y"][0], dtype=np.float64)
        z = float(f.attrs["Z_metal"])
    idx = {n: i for i, n in enumerate(names)}
    out = {s: float(y0[idx[s]]) for s in SPECIES if s in idx}
    out["grains"] = float(sum(y0[idx[g]] for g in GRAIN if g in idx))
    return out, z


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__)
        return 1
    ref, z_ref = first_row(argv[1])
    got, z_got = first_row(argv[2])
    ok = z_ref == z_got
    if not ok:
        print(f"initial_dust: FAIL: Z_metal differs ({z_ref:g}, {z_got:g})")
    for s in SPECIES:
        d = abs(got[s] / ref[s] - 1.0) if ref[s] > 0.0 else float("inf")
        print(f"initial_dust: y_{s} reference {ref[s]:.15e}, test {got[s]:.15e}, rel {d:.3e}")
        if not d <= TOL:
            print(f"initial_dust: FAIL: y_{s} depends on the mass per H nucleus choice")
            ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
