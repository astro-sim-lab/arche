#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""invalid_settings_app_check — app-level CTest: a collapse app refuses an invalid setting.

Every setting of REFUSED must end the app with exit status 1 before the first step: an
ERROR line on stderr that holds the expected text (the variable's name, or what the
library or the file system says), and no HDF5 file.  Every setting of ACCEPTED must run
(to its step limit, exit status 0, one HDF5 file): the control, infinity where it means "no
limit", and an integer in exponent notation.

Apps: --prim and --metal, any number of each (the full and the minimal network).
--xray adds the variables of the ARCHE_XRAY build.

Exit status: 0 pass, 1 fail.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

TIMEOUT_S = 60.0
BASE = {
    "PRIM": {"ZETA0": "0", "MAX_ITER": "3"},
    "METAL": {"ZETA0": "0", "Z_METAL": "1e-3", "MAX_ITER": "3"},
}

# Not a number, trailing text, outside the range of a double.
NOT_NUMBERS = ("abc", "1e-4xyz", "1e-400", "1e400")
# Per range: the values refused (each range refuses NaN).
POSITIVE = ("0", "-1", "nan", "inf")
NON_NEGATIVE = ("-1", "nan", "inf")
POSITIVE_OR_INF = ("0", "-1", "nan")
NON_NEGATIVE_OR_INF = ("-1", "nan")
BELOW_ONE = ("-1", "1", "nan", "inf")
BELOW_HALF = ("-1", "0.5", "nan", "inf")
FRACTION = ("-0.1", "1.1", "nan", "inf")

NUMBERS: dict[str, dict[str, tuple[str, ...]]] = {
    "BOTH": {
        "ZETA0": NON_NEGATIVE,
        "REDSHIFT": NON_NEGATIVE,
        "FF_RET": POSITIVE,
        "JLW21": NON_NEGATIVE,
        "XNH0": POSITIVE,
        "TK0": POSITIVE,
        "YE0": BELOW_ONE,
        "YH2": BELOW_HALF,
        "YHD": NON_NEGATIVE,
        "YHE": NON_NEGATIVE,
        "CR_ATTEN_COL_DENS": POSITIVE_OR_INF,
        "DT_FACTOR": POSITIVE,
        "DT_FACTOR_CHEM": POSITIVE,
        "DT_FACTOR_INIT": POSITIVE,
        "XNH_STOP": POSITIVE,
        "RTOL": POSITIVE,
        "ATOL": POSITIVE,
        "RTOL_T": POSITIVE,
        "SAHA_NH": POSITIVE,
        "SAHA_NT_TOL": NON_NEGATIVE_OR_INF,
    },
    "PRIM": {
        "YD": NON_NEGATIVE,
        "SUBSTEP_EPS": POSITIVE,
        "SUBSTEP_MAX_NNUC": POSITIVE_OR_INF,
        "CHECK_DLOG_Y": POSITIVE,
        "CHECK_DLOG_T": POSITIVE,
        "CHECK_T_MIN": NON_NEGATIVE,
        "CHECK_DLOG_T_COLD": POSITIVE,
        "CHECK_DLOG_Y_HD": POSITIVE,
    },
    "METAL": {
        "Z_METAL": NON_NEGATIVE,
        "T_CR_DES": POSITIVE,
        "C_GAS_FRAC": FRACTION,
        "O_GAS_FRAC": FRACTION,
        "MG_GAS_FRAC": FRACTION,
        "CR_ATTEN_SECOND_FRAC": NON_NEGATIVE,
        "CR_METAL_BKGND": NON_NEGATIVE,
        "SRA_RATE": NON_NEGATIVE,
        "LRA_RATE": NON_NEGATIVE,
    },
    "XRAY": {"ZETA_X": NON_NEGATIVE, "E_X_EV": ("13.6", "-1", "nan", "inf")},
}
INTEGERS = {"OUTPUT_STRIDE": "0", "MAX_ITER": "0", "N_INIT_STEPS": "-1"}  # and a refused value
NOT_INTEGERS = ("abc", "1e2x", "2.5", "99999999999", "nan", "inf")

# f_ret tables: file name -> content.  Every one is refused except "good".
TABLES = {
    "good": "# nH f_ret\n\n0.1 3 # comment\n1e5 1\n",
    "nan": "0.1 nan\n0.2 2\n",
    "zero": "0.1 0\n",
    "negative": "0.1 1\n1 -1\n",
    "descending": "1e3 3\n0.1 1\n",
    "short": "0.1 1\n1e3\n",
    "empty": "# nothing\n",
}


@dataclass(frozen=True)
class Case:
    settings: dict[str, str]  # without the PRIM_ / METAL_ prefix
    error: str | None  # text of the ERROR line; None = the run must be accepted
    steps: int = 3  # steps an accepted run takes

    def label(self, model: str) -> str:
        return " ".join(f"{model}_{k}={v}" for k, v in self.settings.items()) or "(control)"


def cases(model: str, xray: bool, tables: Path) -> Iterator[Case]:
    groups = ["BOTH", model] + (["XRAY"] if xray else [])
    for group in groups:
        for var, refused in NUMBERS[group].items():
            for value in NOT_NUMBERS + refused:
                yield Case({var: value}, f"{model}_{var}")
    for var, refused_int in INTEGERS.items():
        for value in NOT_INTEGERS + (refused_int,):
            yield Case({var: value}, f"{model}_{var}")
    for name in TABLES:
        yield Case({"FRET_TABLE": str(tables / name)}, None if name == "good" else f"{model}_FRET_TABLE")
    yield Case({"FRET_TABLE": str(tables / "missing")}, f"{model}_FRET_TABLE")
    yield Case({"CHEM_TABLE": str(tables / "missing")}, "Cannot open HDF5 chem table")
    yield Case({"OUTDIR": str(tables / "good" / "sub")}, "cannot create directories")

    yield Case({}, None)
    yield Case({"CR_ATTEN_COL_DENS": "inf"}, None)
    yield Case({"SAHA_NT_TOL": "inf"}, None)
    yield Case({"OUTPUT_STRIDE": "1e1", "MAX_ITER": "2e1", "N_INIT_STEPS": "1.0e1"}, None, steps=20)
    if model == "PRIM":
        substep = {"SOLVER": "per_species_substep"}
        yield Case(substep | {"JLW21": "10"}, "PRIM_SOLVER=per_species_substep needs PRIM_JLW21=0")
        yield Case(substep | {"SUBSTEP_MAX_NNUC": "inf"}, None)
        yield Case({"SOLVER": "rosenbrock_rodas3", "INTEGRATOR": "bdf2"}, "PRIM_INTEGRATOR=bdf2 needs")
        yield Case({"SOLVER": "backward_euler_one_step_checked", "CHECK_T_MIN": "0"}, None)
    else:
        tau = {"CONT_EMISSION": "abundances_tau"}
        yield Case(tau, None)
        yield Case(tau | {"GRAIN_BALANCE": "tgas_field"}, "METAL_CONT_EMISSION=abundances_tau needs")
        yield Case(tau | {"PHOTO_REVERSE_FIELD": "tgas"}, "METAL_CONT_EMISSION=abundances_tau needs")


def run_case(binary: Path, model: str, work: Path, case: Case) -> str | None:
    """None when the app did what the case asks, else what it did."""
    env = {k: v for k, v in os.environ.items() if not k.startswith(("PRIM_", "METAL_"))}
    settings = BASE[model] | {"OUTDIR": str(work)} | case.settings
    env |= {f"{model}_{k}": v for k, v in settings.items()}
    try:
        proc = subprocess.run([str(binary)], env=env, capture_output=True, text=True, check=False, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        return f"still running after {TIMEOUT_S:g} s"
    files = list(work.glob("*.h5")) if work.is_dir() else []
    if case.error is None:
        ok = proc.returncode == 0 and len(files) == 1 and f": last step {case.steps}: " in proc.stderr
    else:
        errors = [line for line in proc.stderr.splitlines() if line.startswith("ERROR: ")]
        ok = proc.returncode == 1 and not files and any(case.error in line for line in errors)
    return None if ok else f"exit {proc.returncode}, {len(files)} file(s), stderr: {proc.stderr[-300:]!r}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prim", type=Path, nargs="*", default=[])
    ap.add_argument("--metal", type=Path, nargs="*", default=[])
    ap.add_argument("--xray", action="store_true")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()

    out: Path = a.out / "runs"
    if out.exists():
        shutil.rmtree(out)
    tables = out / "tables"
    tables.mkdir(parents=True)
    for name, content in TABLES.items():
        (tables / name).write_text(content)

    jobs = [
        (binary, model, case)
        for model, binaries in (("PRIM", a.prim), ("METAL", a.metal))
        for binary in binaries
        for case in cases(model, a.xray, tables)
    ]
    with ThreadPoolExecutor(a.jobs) as pool:
        results = list(
            pool.map(lambda k: run_case(jobs[k][0], jobs[k][1], out / f"r{k:04d}", jobs[k][2]), range(len(jobs)))
        )
    failed = 0
    for (binary, model, case), result in zip(jobs, results):
        if result is not None:
            failed += 1
            print(f"FAIL {binary.name} {case.label(model)}: {result}")
    print(f"{len(jobs)} settings, {failed} failure(s)")
    return 1 if failed or not jobs else 0


if __name__ == "__main__":
    sys.exit(main())
