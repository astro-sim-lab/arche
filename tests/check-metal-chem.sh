#!/usr/bin/env bash
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
set -eu

exe=$1

# Drop inherited METAL_* settings so that each run sees only the values
# given below. Keep the rest of the environment: an icpx build finds its
# runtime libraries (libimf.so, libsvml.so) through LD_LIBRARY_PATH, and
# some file systems need HDF5_USE_FILE_LOCKING to open the chemistry table.
for name in $(compgen -e); do
  case $name in METAL_*) unset "$name" ;; esac
done

run_chem() {
  env OMP_NUM_THREADS=1 METAL_ZETA0=0 METAL_Z_METAL=1 METAL_NSTEPS=1 \
    "$@" "$exe"
}

output=$(run_chem)
if [[ $output != *'zeta_lra=1.4e-22 s^-1'* ]]; then
  printf 'Expected the solar LRA rate with CR off. Output:\n%s\n' "$output" >&2
  exit 1
fi

off_output=$(run_chem METAL_LRA_RATE=0)
for mode in enabled disabled; do
  if [[ $mode == enabled ]]; then
    row=${output##*$'\n'}
  else
    row=${off_output##*$'\n'}
  fi
  if ! awk -v mode="$mode" '
    { exit !(NF == 10 && $1 == 1 && (mode == "enabled" ? $10 > 0 : $10 == 0)) }
  ' <<< "$row"; then
    printf 'Unexpected Gam_CR with LRA %s. Row:\n%s\n' "$mode" "$row" >&2
    exit 1
  fi
done

for option in METAL_SRA_RATE METAL_LRA_RATE; do
  for value in nan inf -1; do
    status=0
    output=$(run_chem "$option=$value" 2>&1) || status=$?
    expected="ERROR: $option must be finite and >= 0, got $value"
    if [[ $status != 1 || $output != "$expected" ]]; then
      printf 'Expected %s and status 1. Got status %s. Output:\n%s\n' \
        "$expected" "$status" "$output" >&2
      exit 1
    fi
  done
done

# A scale and the coefficient of the same term are rejected together.
for pair in METAL_SRA_RATE:METAL_CR_ATTEN_SECOND_FRAC:short-lived \
            METAL_LRA_RATE:METAL_CR_METAL_BKGND:long-lived; do
  IFS=: read -r scale coefficient term <<< "$pair"
  status=0
  output=$(run_chem "$scale=1" "$coefficient=0" 2>&1) || status=$?
  expected="ERROR: $scale and $coefficient both set the $term radionuclide term; set only one"
  if [[ $status != 1 || $output != "$expected" ]]; then
    printf 'Expected %s and status 1. Got status %s. Output:\n%s\n' \
      "$expected" "$status" "$output" >&2
    exit 1
  fi
done
