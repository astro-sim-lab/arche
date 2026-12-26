#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""ff_gamma_app_check — app-level test of PRIM_FF_GAMMA.

Runs prim_collapse three times to nH = 1e3 cm^-3 with every step written
(PRIM_OUTPUT_STRIDE = 1): with PRIM_FF_GAMMA = 1 and
PRIM_FF_GAMMA_SOURCE = effective, with PRIM_FF_GAMMA = 1 and the default
source (adiabatic), and without the flag.  For the effective run the expected
values are computed here, independently of the C++ header:

  * gamma_eff: a Python transcription of the estimator (decimation 0.1 ln10 /
    20 in ln rho, window 0.1 dex, >= 5 points, Theil-Sen median, value kept
    once formed), fed with the states the loop recorded.  Row k holds the
    start state of step k, i.e. the state recorded after step k - 1; p is
    rebuilt as Gamma_cmp * rho * t_eff.  Agreement to 1e-9.
  * f_gamma: 0 until the first gamma_eff < 1, then the published fit
    (Omukai et al. 2005 eq. 9) with f <= 0.95 and f = 0.95 for gamma >= 4/3.
  * t_eff = t_ff / sqrt(1 - f_gamma).
  * the ff_gamma_* attributes from those rows (ff_gamma_source =
    "effective"); the INFO / WARNING lines.
  * adiabatic (default) source: the datasets of the run without the flag
    (none of t, t_eff, gamma_eff, f_gamma), the attributes of that run plus
    ff_collapse_mode = "gamma" and ff_gamma_source = "adiabatic", no ff_gamma
    log line; an explicit PRIM_FF_GAMMA_SOURCE = ADIABATIC gives the same
    datasets bit for bit.
  * ff_gamma = false: no extra dataset, attribute or log line.
  * refusals before the first step (exit 1, no output file, one ERROR line
    naming the variable), for prim_collapse and metal_collapse: an unknown
    source name with the flag, and effective without the flag.
  * the time-step limit: metal_collapse (Z = 1e-4) with the effective source
    and METAL_DT_FACTOR = 0.05, every step written, to nH = 1e8 cm^-3: the
    limit binds, dt <= 0.011513 t_eff of the same step on every step, and the
    run includes a one-step fall of f >= 0.3.

Needs Python 3 with h5py and numpy.  Exit status: 0 pass, 1 fail.
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Final

import h5py  # type: ignore[import-untyped]  # h5py ships no type stubs
import numpy as np
from numpy.typing import NDArray

F1 = NDArray[np.float64]
LN10: Final = math.log(10.0)
WINDOW: Final = 0.1 * LN10
SPACING: Final = WINDOW / 20.0
MAX_DLNRHO: Final = SPACING  # dt / t_eff limit of the effective source (kGammaEffMaxDlnRhoPerStep)
MIN_SAMPLES: Final = 5
EXTRA_DATASETS: Final = {"t", "t_eff", "gamma_eff", "f_gamma"}

failures: list[str] = []


def check(ok: bool, what: str) -> None:
    print(("ok   " if ok else "FAIL ") + what)
    if not ok:
        failures.append(what)


def launch(binary: Path, prefix: str, outdir: Path, extra: dict[str, str]) -> subprocess.CompletedProcess[str]:
    """Run `binary` with every <prefix>_* variable of the caller removed."""
    env = dict(os.environ)
    for k in list(env):
        if k.startswith(prefix + "_"):
            del env[k]
    env.update(extra)
    env[prefix + "_OUTDIR"] = str(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    return subprocess.run([str(binary)], env=env, capture_output=True, text=True, check=False)


def run(binary: Path, outdir: Path, ff_gamma: bool, source: str | None = None) -> tuple[Path, str, str]:
    extra = dict(PRIM_ZETA0="0", PRIM_XNH0="0.1", PRIM_XNH_STOP="1e3", PRIM_OUTPUT_STRIDE="1")
    if ff_gamma:
        extra["PRIM_FF_GAMMA"] = "1"
    if source is not None:
        extra["PRIM_FF_GAMMA_SOURCE"] = source
    proc = launch(binary, "PRIM", outdir, extra)
    if proc.returncode != 0:
        print(proc.stdout[-2000:], proc.stderr[-2000:])
        raise SystemExit(f"prim_collapse exited with {proc.returncode}")
    name = "collapse_CR0_fret-gamma.h5" if ff_gamma else "collapse_CR0.h5"
    return outdir / name, proc.stdout, proc.stderr


def attr_text(v: object) -> str:
    return v.decode() if isinstance(v, bytes) else str(v)


def check_refusals(binary: Path, prefix: str, outdir: Path, base: dict[str, str]) -> None:
    """Refused before the first step: exit 1, no .h5 written, one ERROR line."""
    var = prefix + "_FF_GAMMA_SOURCE"
    cases = (
        (
            "unknown name with the flag",
            {prefix + "_FF_GAMMA": "1", var: "gamma_eff"},
            f"ERROR: {var}='gamma_eff' is not one of adiabatic, effective",
        ),
        ("effective without the flag", {var: "Effective"}, f"ERROR: {var}='Effective' needs {prefix}_FF_GAMMA=1"),
    )
    for k, (label, extra, want) in enumerate(cases):
        d = outdir / f"refuse{k}"
        proc = launch(binary, prefix, d, base | extra)
        written = sorted(d.glob("*.h5"))
        n_err = proc.stderr.count("ERROR:")
        check(
            proc.returncode == 1 and not written and n_err == 1 and want in proc.stderr,
            f"{binary.name}: {label}: exit 1 before the first step, no output, one ERROR line "
            f"(exit {proc.returncode}, {len(written)} file(s), {n_err} ERROR line(s))",
        )


def estimator(ln_rho: F1, ln_p: F1) -> F1:
    """gamma_eff used at each row (NaN before the first valid window)."""
    n = len(ln_rho)
    out = np.full(n, np.nan)
    xs: list[float] = []
    ys: list[float] = []
    current = math.nan
    for k in range(n):
        # row k uses the records of rows 1 .. k-1 (states after steps 1 .. k-1)
        out[k] = current
        if k + 1 >= n:
            break
        x, y = float(ln_rho[k + 1]), float(ln_p[k + 1])
        if xs and x - xs[-1] < SPACING:
            continue
        xs.append(x)
        ys.append(y)
        while len(xs) >= 2 and xs[1] <= xs[-1] - WINDOW:
            xs.pop(0)
            ys.pop(0)
        if len(xs) >= MIN_SAMPLES and xs[-1] - xs[0] >= WINDOW:
            ax, ay = np.asarray(xs), np.asarray(ys)
            i, j = np.triu_indices(len(ax), 1)
            current = float(np.median((ay[j] - ay[i]) / (ax[j] - ax[i])))
    return out


def fit(g: float) -> float:
    if g >= 4.0 / 3.0:
        return 0.95
    if g < 0.83:
        f = 0.0
    elif g < 1.0:
        f = 0.6 + 2.5 * (g - 1.0) - 6.0 * (g - 1.0) ** 2
    else:
        f = 1.0 + 0.2 * (g - 4.0 / 3.0) - 2.9 * (g - 4.0 / 3.0) ** 2
    return min(f, 0.95)


def stretches(mask: NDArray[np.bool_]) -> list[int]:
    """step counts of the contiguous True stretches."""
    out: list[int] = []
    prev = False
    for m in mask:
        if m:
            if not prev:
                out.append(0)
            out[-1] += 1
        prev = bool(m)
    return out


def check_dt_cap(binary: Path, outdir: Path) -> None:
    """dt <= 0.011513 t_eff with the t_eff of the same step, where it binds.

    metal_collapse, Z = 1e-4 Zsun, effective, METAL_DT_FACTOR = 0.05 (the limit binds on almost every
    step), every step written, to nH = 1e8 cm^-3: past the stretch with gamma_eff >= 4/3 near
    5e7 cm^-3, where f falls from 0.95 within a few steps.  dt of step k is t[k+1] - t[k].
    """
    extra = dict(
        METAL_ZETA0="0",
        METAL_Z_METAL="1e-4",
        METAL_XNH_STOP="1e8",
        METAL_OUTPUT_STRIDE="1",
        METAL_DT_FACTOR="0.05",
        METAL_FF_GAMMA="1",
        METAL_FF_GAMMA_SOURCE="effective",
    )
    proc = launch(binary, "METAL", outdir, extra)
    files = sorted(outdir.glob("*.h5"))
    check(proc.returncode == 0 and len(files) == 1, f"dt limit run: exit 0, one output (exit {proc.returncode})")
    if proc.returncode != 0 or len(files) != 1:
        return
    with h5py.File(files[0], "r") as f:
        t = np.asarray(f["t"][...], dtype=np.float64)
        t_eff = np.asarray(f["t_eff"][...], dtype=np.float64)
        f_g = np.asarray(f["f_gamma"][...], dtype=np.float64)
        step = np.asarray(f["step"][...])
    check(bool(np.array_equal(step, np.arange(1, step.size + 1))), "dt limit run: rows are steps 1..N")
    ratio = np.diff(t) / t_eff[:-1]
    drop = f_g[:-1] - f_g[1:]
    # The limit must be reached (else the run does not test it) and never exceeded.
    check(bool(ratio.max() > MAX_DLNRHO * 0.999), f"dt limit run: the limit binds (max dt/t_eff {ratio.max():.6f})")
    check(
        # 1e-8: t is a running sum (~1e15 s), so t[k+1] - t[k] carries rounding up to ~1e-9 of dt.
        bool(ratio.max() <= MAX_DLNRHO * (1.0 + 1e-8)),
        f"dt limit run: dt <= 0.011513 t_eff of the same step on every step (max {ratio.max():.6f})",
    )
    # The case the limit is for: f falling between consecutive steps (t_eff shorter than the step before).
    check(bool(drop.max() >= 0.3), f"dt limit run: a one-step fall of f >= 0.3 is covered (max {drop.max():.3f})")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prim", type=Path, required=True)
    ap.add_argument("--metal", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()

    h5g, out_g, err_g = run(a.prim, a.out / "gamma", True, "effective")
    h5a, out_a, err_a = run(a.prim, a.out / "adiabatic", True)
    h5x, _, _ = run(a.prim, a.out / "adiabatic_explicit", True, "ADIABATIC")
    h5o, out_o, err_o = run(a.prim, a.out / "off", False)

    with h5py.File(h5g, "r") as f:
        dsets_g = set(f.keys())
        attrs_g = {k: f.attrs[k] for k in f.attrs}
        d = {
            k: np.asarray(f[k][...], dtype=np.float64)
            for k in ("nH", "rho", "t_ff", "Gamma_cmp", "t", "t_eff", "gamma_eff", "f_gamma")
        }
        step = np.asarray(f["step"][...])
    with h5py.File(h5o, "r") as f:
        dsets_o = set(f.keys())
        attrs_o = set(f.attrs.keys())
        t_ff_o = np.ascontiguousarray(f["t_ff"][...]).tobytes()

    n = len(d["nH"])
    check(EXTRA_DATASETS <= dsets_g, "ff_gamma datasets present")
    check(all(len(d[k]) == n for k in EXTRA_DATASETS), "ff_gamma datasets have one row per step")
    check(bool(np.array_equal(step, np.arange(1, n + 1))), "stride 1: rows are steps 1..N")

    # gamma_eff
    ln_rho = np.log(d["rho"])
    ln_p = np.log(d["Gamma_cmp"] * d["rho"] * d["t_eff"])
    g_ref = estimator(ln_rho, ln_p)
    g = d["gamma_eff"]
    same_nan = bool(np.array_equal(np.isnan(g), np.isnan(g_ref)))
    fin = ~np.isnan(g)
    dmax = float(np.max(np.abs(g[fin] - g_ref[fin]))) if fin.any() else math.inf
    check(same_nan and dmax <= 1e-9, f"gamma_eff = independent estimator (max |d| = {dmax:.2e})")

    # f_gamma and t_eff
    below = np.flatnonzero(fin & (g < 1.0))
    k_sw = int(below[0]) if below.size else n
    f_ref = np.array([0.0 if k < k_sw else fit(float(g[k])) for k in range(n)])
    check(bool(np.all(np.abs(d["f_gamma"] - f_ref) <= 1e-15)), "f_gamma = free fall, then fit with cap and hold")
    rel = np.abs(d["t_eff"] / (d["t_ff"] / np.sqrt(1.0 - d["f_gamma"])) - 1.0)
    check(float(rel.max()) <= 1e-14, "t_eff = t_ff / sqrt(1 - f_gamma)")
    check(bool(np.all(np.diff(d["t"]) > 0.0)), "t increases")

    # attributes
    after = np.arange(n) >= k_sw
    above = fin & (g >= 4.0 / 3.0)
    exp_attrs: dict[str, float] = {
        "ff_gamma_window_dex": 0.1,
        "ff_gamma_samples_per_window": 20,
        "ff_gamma_f_max": 0.95,
        "ff_gamma_n_steps": n,
        "ff_gamma_n_unfilled": int(np.isnan(g).sum()),
        "ff_gamma_n_free_fall": k_sw,
        "ff_gamma_free_fall_end_nH": float(d["nH"][k_sw]) if k_sw < n else math.nan,
        "ff_gamma_n_capped": int((after & (d["f_gamma"] == 0.95)).sum()),
        "ff_gamma_n_above_4_3": int((after & above).sum()),
        "ff_gamma_n_ranges_above_4_3": len(stretches(after & above)),
        "ff_gamma_n_above_4_3_free_fall": int((~after & above).sum()),
        "ff_gamma_n_nonfinite_skipped": 0,
    }
    names_g = {k for k in attrs_g if k.startswith("ff_gamma_")}
    exp_names = set(exp_attrs) | {"ff_gamma_ranges_above_4_3", "ff_gamma_ranges_above_4_3_free_fall", "ff_gamma_source"}
    check(attr_text(attrs_g.get("ff_gamma_source")) == "effective", "ff_gamma_source = effective")
    check(names_g == exp_names, f"ff_gamma_* attribute names ({sorted(names_g ^ exp_names)} differ)")
    for k, v in exp_attrs.items():
        got = float(attrs_g[k]) if k in attrs_g else math.nan
        ok = (math.isnan(v) and math.isnan(got)) or got == v
        check(ok, f"attribute {k} = {v} (got {got})")
    for key, mask in (
        ("ff_gamma_ranges_above_4_3", after & above),
        ("ff_gamma_ranges_above_4_3_free_fall", ~after & above),
    ):
        text = attrs_g[key].decode() if isinstance(attrs_g[key], bytes) else str(attrs_g[key])
        counts = stretches(mask)
        parsed = [int(s.split("(")[1].split()[0]) for s in text.split("; ")] if text != "none" else []
        check(parsed == counts, f"{key} stretch steps {counts} (got {parsed})")

    # log lines
    n_ff, n_after = exp_attrs["ff_gamma_n_above_4_3_free_fall"], exp_attrs["ff_gamma_n_above_4_3"]
    check(
        out_g.count("INFO: ff_gamma:") == (2 if n_ff > 0 else 0), "INFO lines: onset + summary iff inside-phase stretch"
    )
    check(
        err_g.count("WARNING: ff_gamma:") == (2 if n_after > 0 else 0),
        "WARNING lines: onset + summary iff stretch after the phase",
    )
    check("INFO" not in err_g and "WARNING: ff_gamma" not in out_g, "INFO on stdout, WARNING on stderr")
    check(out_g.count("\nff_gamma: ") + out_g.startswith("ff_gamma: ") == 1, "one summary line")
    print(
        f"note: free-fall phase ends at row {k_sw}, nH = {exp_attrs['ff_gamma_free_fall_end_nH']:.4e} cm^-3; "
        f"{n_ff:.0f} inside-phase and {n_after:.0f} later steps with gamma_eff >= 4/3"
    )

    # ff_gamma = false adds nothing
    check(dsets_o == dsets_g - EXTRA_DATASETS, "ff_gamma = false: no extra dataset")
    check(
        attrs_o == {k for k in attrs_g if not k.startswith("ff_gamma_") and k != "ff_collapse_mode"},
        "ff_gamma = false: no extra attribute",
    )
    check("ff_gamma:" not in out_o and "ff_gamma:" not in err_o, "ff_gamma = false: no ff_gamma log line")

    # adiabatic (default) source: none of the effective-source records
    with h5py.File(h5a, "r") as f:
        dsets_a = set(f.keys())
        attrs_a = {k: f.attrs[k] for k in f.attrs}
        bytes_a = {k: np.ascontiguousarray(f[k][...]).tobytes() for k in f.keys()}
    with h5py.File(h5x, "r") as f:
        bytes_x = {k: np.ascontiguousarray(f[k][...]).tobytes() for k in f.keys()}
    check(dsets_a == dsets_o, "adiabatic: datasets of the run without the flag (no t, t_eff, gamma_eff, f_gamma)")
    check(
        set(attrs_a) == attrs_o | {"ff_collapse_mode", "ff_gamma_source"},
        f"adiabatic: attributes = no-flag set + ff_collapse_mode, ff_gamma_source "
        f"({sorted(set(attrs_a) ^ (attrs_o | {'ff_collapse_mode', 'ff_gamma_source'}))} differ)",
    )
    check(
        attr_text(attrs_a.get("ff_gamma_source")) == "adiabatic"
        and attr_text(attrs_a.get("ff_collapse_mode")) == "gamma",
        "adiabatic: ff_gamma_source = adiabatic, ff_collapse_mode = gamma",
    )
    check(
        "ff_gamma:" not in out_a and "ff_gamma:" not in err_a and "WARNING" not in err_a,
        "adiabatic: no ff_gamma INFO / WARNING / summary line",
    )
    check("=== ff_gamma source: adiabatic (PRIM_FF_GAMMA_SOURCE) ===" in out_a, "adiabatic: source line on stdout")
    check(bytes_a == bytes_x, "explicit PRIM_FF_GAMMA_SOURCE=ADIABATIC = default, datasets bit for bit")
    check(bytes_a["t_ff"] != t_ff_o, "adiabatic: the collapse differs from the run without the flag (t_ff rows)")

    # refusals before the first step
    check_refusals(a.prim, "PRIM", a.out / "prim", dict(PRIM_ZETA0="0", PRIM_XNH_STOP="1e3"))
    check_refusals(a.metal, "METAL", a.out / "metal", dict(METAL_ZETA0="0", METAL_Z_METAL="1e-4", METAL_XNH_STOP="1e3"))
    check_dt_cap(a.metal, a.out / "metal_dt")

    print(f"ff_gamma_app_check: {len(failures)} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
