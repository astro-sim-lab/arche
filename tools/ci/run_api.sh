#!/usr/bin/env bash
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# Build and run the tests of the public API of libarche (tests/api/), as the CI
# does, on this machine.
#
#   tools/ci/run_api.sh [--compiler gcc|icx] [--march VALUE] [--xray] [--jobs N]
#                       [--build-dir DIR] [--out-dir DIR] [--no-build]
#
# Defaults: --compiler gcc --march x86-64-v3 --jobs $(nproc)
#           --build-dir build_test_<compiler>_<march>[_xray]
#           --out-dir results/tests/api_<compiler>_<march>[_xray]
# --xray configures with -DARCHE_XRAY=ON.  --no-build uses the targets already
# built in --build-dir.  For icx, source /opt/intel/oneapi/setvars.sh first.
# Run from anywhere; paths are relative to the repository root.  Each test
# writes its output to <out-dir>/<test>.log.  Exit status 1 if any test fails.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

COMPILER=gcc
MARCH=x86-64-v3
XRAY=OFF
JOBS="$(nproc)"
BUILD_DIR=""
OUT_DIR=""
NO_BUILD=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --compiler) COMPILER="$2"; shift 2 ;;
    --march) MARCH="$2"; shift 2 ;;
    --xray) XRAY=ON; shift ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --build-dir) BUILD_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --no-build) NO_BUILD=1; shift ;;
    -h|--help) sed -n '5,18p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

case "$COMPILER" in
  gcc) CXX=g++; CC=gcc ;;
  icx) CXX=icpx; CC=icx ;;
  *) echo "--compiler must be gcc or icx" >&2; exit 2 ;;
esac
TAG="${COMPILER}_${MARCH:-nomarch}"
if [[ "$XRAY" == ON ]]; then TAG="${TAG}_xray"; fi
BUILD_DIR="${BUILD_DIR:-build_test_${TAG}}"
OUT_DIR="${OUT_DIR:-results/tests/api_${TAG}}"

if [[ "$NO_BUILD" -eq 0 ]]; then
  cmake -S . -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_C_COMPILER="$CC" -DARCHE_MARCH="$MARCH" \
    -DARCHE_XRAY="$XRAY"
  cmake --build "$BUILD_DIR" -j "$JOBS" --target api_facade api_capi api_capi_model_choices api_thread_order \
    api_float_io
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
run_test api_facade "$BUILD_DIR/tests/api/api_facade"
run_test api_capi "$BUILD_DIR/tests/api/api_capi"
run_test api_capi_model_choices "$BUILD_DIR/tests/api/api_capi_model_choices"
run_test api_thread_order "$BUILD_DIR/tests/api/api_thread_order"
run_test api_float_io "$BUILD_DIR/tests/api/api_float_io"

if [[ ${#FAILED[@]} -gt 0 ]]; then
  echo "API tests: ${#FAILED[@]} of 5 failed: ${FAILED[*]}"
  exit 1
fi
echo "API tests: 5 of 5 passed"
