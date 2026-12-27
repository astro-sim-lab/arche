#!/usr/bin/env python3
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
"""metal_option_app_check — app-level CTest for METAL_WATER_CHAIN_RATES and the O I /
C I fine-structure collision coefficients (METAL_OI_H_COEF, METAL_CI_H_COEF,
METAL_FS_H2_COEF, METAL_FS_ELECTRON_COEF, METAL_FS_HE).

Runs the metal collapse apps to nH = 1 cm^-3 (about a second each) and checks, against
the run without the variables:

  * a non-default value writes its root attribute (water_chain_rates,
    fs_collision_coef), changes the output datasets (it reaches the kernel) and keeps
    every other attribute with its value;
  * the upper-case name (the names are case-insensitive) gives the datasets of the
    lower-case one, bit for bit;
  * the explicit default value gives the datasets of the run without the variable,
    bit for bit, and no attribute;
  * a value the app does not know stops it before the first step (exit 1, no output
    file, an ERROR line naming the variable);
  * run_collapse.sh refuses such a value (no binary started) and passes a valid one
    to the metal binary unchanged (a stub binary records it).

Models: metal_collapse (--metal) and arche_collapse_metal_minimal (--minimal).

Exit status: 0 pass, 1 fail, 77 skipped (h5py missing).
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

try:
    import h5py  # type: ignore[import-untyped]
    import numpy as np
except ImportError:  # pragma: no cover
    print("metal_option_app_check: h5py/numpy not available, skipping")
    sys.exit(77)

BASE = dict(METAL_ZETA0="0", METAL_Z_METAL="1e-3", METAL_XNH0="0.1", METAL_XNH_STOP="1", METAL_OUTPUT_STRIDE="10")


@dataclass(frozen=True)
class Choice:
    var: str
    value: str  # a non-default value (lower case)
    attr: str  # root attribute the value writes
    text: str  # text the attribute holds
    default: str  # the explicit default value
    rejected: tuple[str, ...] = ("unknown",)  # values the app refuses


CHOICES: tuple[Choice, ...] = (
    Choice("METAL_WATER_CHAIN_RATES", "rate22", "water_chain_rates", "rate22 (", "default", ("rate12", "unknown")),
    Choice("METAL_OI_H_COEF", "lique2018", "fs_collision_coef", "oi_h=lique2018 (", "abrahamsson2007"),
    Choice("METAL_OI_H_COEF", "lique2018_lamda", "fs_collision_coef", "oi_h=lique2018_lamda (", "abrahamsson2007", ()),
    Choice("METAL_OI_H_COEF", "vieira2017", "fs_collision_coef", "oi_h=vieira2017 (", "abrahamsson2007", ()),
    Choice("METAL_CI_H_COEF", "yan2023", "fs_collision_coef", "ci_h=yan2023 (", "abrahamsson2007"),
    Choice("METAL_FS_H2_COEF", "quantum", "fs_collision_coef", "h2=quantum (", "rule"),
    Choice("METAL_FS_ELECTRON_COEF", "quantum", "fs_collision_coef", "electron=quantum (", "proton"),
    Choice("METAL_FS_HE", "on", "fs_collision_coef", "he=on (", "off"),
)

failures: list[str] = []


def check(ok: bool, what: str) -> None:
    print(("ok   " if ok else "FAIL ") + what)
    if not ok:
        failures.append(what)


def clean_env() -> dict[str, str]:
    return {k: v for k, v in os.environ.items() if not k.startswith("METAL_")}


def run(binary: Path, outdir: Path, extra: dict[str, str]) -> tuple[subprocess.CompletedProcess[str], list[Path]]:
    env = clean_env()
    env.update(BASE)
    env.update(extra)
    env["METAL_OUTDIR"] = str(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run([str(binary)], env=env, capture_output=True, text=True, check=False)
    return proc, sorted(outdir.glob("*.h5"))


def attr_text(v: object) -> str:
    return v.decode() if isinstance(v, bytes) else str(v)


def attrs_of(path: Path) -> dict[str, str]:
    with h5py.File(path, "r") as f:
        return {k: attr_text(f.attrs[k]) for k in f.attrs}


def same_datasets(a: Path, b: Path) -> bool:
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        if set(fa.keys()) != set(fb.keys()):
            return False
        return all(np.array_equal(fa[k][()], fb[k][()], equal_nan=fa[k].dtype.kind == "f") for k in fa.keys())


def one_file(files: list[Path], label: str) -> Path:
    if len(files) != 1:
        raise SystemExit(f"{label}: expected one output file, found {files}")
    return files[0]


def completed(binary: Path, work: Path, var: str, value: str, label: str) -> Path | None:
    proc, files = run(binary, work, {var: value})
    check(proc.returncode == 0, f"{label}: completes (exit {proc.returncode})")
    return one_file(files, label) if proc.returncode == 0 else None


def check_choice(binary: Path, tag: str, work: Path, c: Choice, base: Path, base_attrs: dict[str, str]) -> None:
    label = f"{tag} {c.var}={c.value}"
    on = completed(binary, work / "on", c.var, c.value, label)
    if on is not None:
        got = attrs_of(on)
        check(c.text in got.get(c.attr, ""), f"{label}: attribute {c.attr} holds '{c.text}...'")
        rest = {k: v for k, v in got.items() if k != c.attr}
        check(rest == base_attrs, f"{label}: every other attribute and its value as in the base run")
        check(not same_datasets(base, on), f"{label}: the datasets differ from the run without it")
        upper = completed(binary, work / "upper", c.var, c.value.upper(), f"{tag} {c.var}={c.value.upper()}")
        if upper is not None:
            check(same_datasets(on, upper), f"{tag} {c.var}={c.value.upper()}: datasets bit-identical to {c.value}")

    dflt = completed(binary, work / "default", c.var, c.default, f"{tag} {c.var}={c.default}")
    if dflt is not None:
        check(same_datasets(base, dflt), f"{tag} {c.var}={c.default}: datasets bit-identical to the run without it")
        check(c.attr not in attrs_of(dflt), f"{tag} {c.var}={c.default}: no attribute {c.attr}")

    for k, value in enumerate(c.rejected):
        proc, files = run(binary, work / f"r{k}", {c.var: value})
        check(
            proc.returncode == 1 and not files and c.var in proc.stderr,
            f"{tag} {c.var}={value}: exit 1 before the first step, no output, names the "
            f"variable (exit {proc.returncode}, {len(files)} file(s))",
        )


def check_model(binary: Path, tag: str, work: Path) -> None:
    proc, files = run(binary, work / tag / "base", {})
    if proc.returncode != 0:
        raise SystemExit(f"{binary.name}: {proc.stderr[-800:]}")
    base = one_file(files, f"{tag} base")
    base_attrs = attrs_of(base)
    check(base_attrs.get("exit_code") == "0", f"{tag}: run without the variables: exit_code 0")
    check(base_attrs.get("schema_version") == "3", f"{tag}: schema version 3")
    check(
        "sra_rate" not in base_attrs and "lra_rate" not in base_attrs, f"{tag}: legacy radionuclide attributes absent"
    )
    check(float(base_attrs.get("zeta_sra_cgs", "nan")) == 0.0, f"{tag}: zero SRA rate with CR off")
    check(
        float(base_attrs.get("zeta_lra_cgs", "nan")) == 1.4e-22 * 1e-3, f"{tag}: LRA rate in s^-1 includes metallicity"
    )
    for k, c in enumerate(CHOICES):
        check_choice(binary, tag, work / tag / f"c{k}", c, base, base_attrs)

    # Two choices at once: one attribute that names both, the others at their defaults.
    label = f"{tag} METAL_OI_H_COEF=lique2018 METAL_FS_HE=on"
    proc, files = run(binary, work / tag / "pair", {"METAL_OI_H_COEF": "lique2018", "METAL_FS_HE": "on"})
    check(proc.returncode == 0, f"{label}: completes (exit {proc.returncode})")
    if proc.returncode == 0:
        text = attrs_of(one_file(files, label)).get("fs_collision_coef", "")
        want = ("oi_h=lique2018 (", "ci_h=abrahamsson2007 (", "h2=rule (", "electron=proton (", "he=on (")
        check(all(w in text for w in want), f"{label}: fs_collision_coef names all five choices")


@dataclass(frozen=True)
class Cli:
    flag: str  # run_collapse.sh option
    var: str  # the variable the metal binary reads
    bad: str  # a value the script refuses
    names: str  # the accepted names, as the error message lists them
    good: str  # a valid value, passed on unchanged


CLI: tuple[Cli, ...] = (
    Cli("--metal-water-chain-rates", "METAL_WATER_CHAIN_RATES", "rate12", "default, rate22", "RATE22"),
    Cli(
        "--metal-oi-h-coef",
        "METAL_OI_H_COEF",
        "unknown",
        "abrahamsson2007, lique2018, lique2018_lamda, vieira2017",
        "Lique2018_Lamda",
    ),
    Cli("--metal-ci-h-coef", "METAL_CI_H_COEF", "unknown", "abrahamsson2007, yan2023", "YAN2023"),
    Cli("--metal-fs-h2-coef", "METAL_FS_H2_COEF", "unknown", "rule, quantum", "quantum"),
    Cli("--metal-fs-electron-coef", "METAL_FS_ELECTRON_COEF", "unknown", "proton, quantum", "quantum"),
    Cli("--metal-fs-he", "METAL_FS_HE", "unknown", "off, on", "On"),
)


def run_script(script: Path, build_dir: Path, out_dir: Path, flag: str, value: str) -> subprocess.CompletedProcess[str]:
    args = ["bash", str(script), "--no-build", "--no-config", "--no-prim", "--no-plot", "--no-resample"]
    args += ["--build-dir", str(build_dir), "--out-dir", str(out_dir)]
    args += ["--metal-zeta0", "0", "--metal-z-metal", "1e-3", flag, value]
    return subprocess.run(args, env=clean_env(), capture_output=True, text=True, check=False, cwd=script.parent)


def check_cli(script: Path, work: Path) -> None:
    # A stub in place of the metal binary records the value it receives.
    for k, c in enumerate(CLI):
        stub_build = work / "cli" / f"o{k}" / "stub_build"
        app_dir = stub_build / "src" / "apps" / "collapse_metal_grain"
        app_dir.mkdir(parents=True, exist_ok=True)
        record = work / "cli" / f"o{k}" / "received.txt"
        record.unlink(missing_ok=True)
        stub = app_dir / "metal_collapse"
        stub.write_text(f'#!/bin/sh\nprintf "%s" "${c.var}" > "{record}"\n')
        stub.chmod(0o755)

        proc = run_script(script, stub_build, work / "cli" / f"o{k}" / "out_bad", c.flag, c.bad)
        check(
            proc.returncode != 0 and f"must be one of: {c.names}" in proc.stderr and not record.exists(),
            f"run_collapse.sh {c.flag} {c.bad}: refused before the binary (exit {proc.returncode})",
        )
        run_script(script, stub_build, work / "cli" / f"o{k}" / "out_ok", c.flag, c.good)
        got = record.read_text() if record.exists() else None
        check(got == c.good, f"run_collapse.sh {c.flag} {c.good}: the binary receives {got!r}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metal", type=Path, required=True)
    ap.add_argument("--minimal", type=Path, required=True)
    ap.add_argument("--script", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    check_model(a.metal, "metal", a.out)
    check_model(a.minimal, "minimal", a.out)
    check_cli(a.script, a.out)
    print(f"{'FAIL' if failures else 'PASS'} ({len(failures)} failure(s))")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
