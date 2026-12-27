#!/usr/bin/env bash
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# Build and run the tests of the ff_gamma collapse mode (tests/ff_gamma/), as
# the CI does, on this machine.
#
#   tools/ci/run_ff_gamma.sh [--compiler gcc|icx] [--march VALUE] [--jobs N]
#                            [--build-dir DIR] [--out-dir DIR] [--no-build]
#
# Defaults: --compiler gcc --march x86-64-v3 --jobs $(nproc)
#           --build-dir build_test_<compiler>_<march> --out-dir results/tests/ff_gamma_<compiler>_<march>
# --no-build uses the targets already built in --build-dir.  Run from
# anywhere; paths are relative to the repository root.  Each test writes its
# output to <out-dir>/<test>.log.  Exit status 1 if any test fails.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

COMPILER=gcc
MARCH=x86-64-v3
JOBS="$(nproc)"
BUILD_DIR=""
OUT_DIR=""
NO_BUILD=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --compiler) COMPILER="$2"; shift 2 ;;
    --march) MARCH="$2"; shift 2 ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --build-dir) BUILD_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --no-build) NO_BUILD=1; shift ;;
    -h|--help) sed -n '5,16p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

case "$COMPILER" in
  gcc) CXX=g++; CC=gcc ;;
  icx) CXX=icpx; CC=icx ;;
  *) echo "--compiler must be gcc or icx" >&2; exit 2 ;;
esac
TAG="${COMPILER}_${MARCH:-nomarch}"
BUILD_DIR="${BUILD_DIR:-build_test_${TAG}}"
OUT_DIR="${OUT_DIR:-results/tests/ff_gamma_${TAG}}"

if [[ "$NO_BUILD" -eq 0 ]]; then
  cmake -S . -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_C_COMPILER="$CC" -DARCHE_MARCH="$MARCH"
  cmake --build "$BUILD_DIR" -j "$JOBS" --target ff_gamma_estimator ff_gamma_source \
    prim_collapse metal_collapse
fi

mkdir -p "$OUT_DIR"
FAILED=()
run_test() {  # name command...
  local name="$1"; shift
  if "$@" > "$OUT_DIR/$name.log" 2>&1; then
    echo "PASS $name"
  else
    echo "FAIL $name (exit $?; see $OUT_DIR/$name.log)"
    FAILED+=("$name")
  fi
}
run_test ff_gamma_estimator "$BUILD_DIR/tests/ff_gamma/ff_gamma_estimator"
run_test ff_gamma_source "$BUILD_DIR/tests/ff_gamma/ff_gamma_source"
run_test ff_gamma_app_check python3 tests/ff_gamma/ff_gamma_app_check.py \
  --prim "$BUILD_DIR/src/apps/collapse_primordial/prim_collapse" \
  --metal "$BUILD_DIR/src/apps/collapse_metal_grain/metal_collapse" \
  --out "$OUT_DIR/app_check"

if [[ ${#FAILED[@]} -gt 0 ]]; then
  echo "ff_gamma tests: ${#FAILED[@]} of 3 failed: ${FAILED[*]}"
  exit 1
fi
echo "ff_gamma tests: 3 of 3 passed"
