#!/usr/bin/env bash
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# no_metal_water_chain.sh — CTest gate for the METAL_WATER_CHAIN_RATES note of
# docs/parameters.md: run_collapse.sh checks the value only when it runs the metal
# network.  With --no-metal an invalid value (from the environment, from the option
# --metal-water-chain-rates) is neither read nor checked and the script exits 0; with
# the metal run on, the same value exits 1 and names the variable.  No binary is
# started (--no-build, --no-prim; the metal run stops at the check before any build
# directory is used), so the test is data-free.
#
# Usage: no_metal_water_chain.sh <source dir> <work dir>
set -u
SRC="$1"
WORK="$2"
mkdir -p "$WORK"
fail=0
# run_ <label> <expected exit code> <expected text or -> <env assignments and options...>
run_() {
    local label="$1" want="$2" text="$3"
    shift 3
    local log
    log="$(mktemp "$WORK/$label.XXXXXX")"
    (cd "$SRC" && env -u METAL_WATER_CHAIN_RATES "$@") > "$log" 2>&1
    local rc=$?
    local ok=1
    [[ $rc -eq $want ]] || ok=0
    if [[ "$text" != "-" ]] && ! grep -qF -- "$text" "$log"; then ok=0; fi
    if [[ $ok -eq 1 ]]; then
        echo "    [PASS] $label: exit $rc"
    else
        echo "    [FAIL] $label: exit $rc (want $want), log $log"
        fail=1
    fi
}
BASE=(bash run_collapse.sh --no-build --build-dir "$WORK/nobuild" --no-plot --no-resample
      --out-dir "$WORK/out" --save-dir "$WORK/out")
# --no-metal: neither read nor checked.
run_ no-metal-env-bogus 0 - env METAL_WATER_CHAIN_RATES=bogus "${BASE[@]}" --no-prim --no-metal
run_ no-metal-option-bogus 0 - "${BASE[@]}" --no-prim --no-metal --metal-water-chain-rates bogus
run_ no-metal-env-rate22 0 - env METAL_WATER_CHAIN_RATES=rate22 "${BASE[@]}" --no-prim --no-metal
# Metal run on: the same invalid value stops the script before any binary is started.
run_ metal-env-bogus 1 "METAL_WATER_CHAIN_RATES" env METAL_WATER_CHAIN_RATES=bogus "${BASE[@]}" \
    --no-prim --metal-zeta0 0 --metal-z-metal 1e-4
run_ metal-option-bogus 1 "METAL_WATER_CHAIN_RATES" "${BASE[@]}" --no-prim \
    --metal-zeta0 0 --metal-z-metal 1e-4 --metal-water-chain-rates bogus
if [[ $fail -eq 0 ]]; then echo "PASS"; else echo "FAIL"; fi
exit $fail
