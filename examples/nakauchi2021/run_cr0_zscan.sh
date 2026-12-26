#!/usr/bin/env bash
# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
# run_cr0_zscan.sh
#
# Run metal_grain collapse for CR=0 across 7 metallicities, without any
# ionization source as in Nakauchi et al. (2021), Sect. 3.1: the long-lived
# radionuclide term is switched off with --metal-lra-rate 0.
# Results go to results/cr0_zscan/metal_grain/collapse_CR0_Z<z>.h5
#
# Usage (from project root):
#   bash examples/nakauchi2021/run_cr0_zscan.sh
#   bash examples/nakauchi2021/run_cr0_zscan.sh --no-build

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
cd "${ROOT_DIR}"

NO_BUILD=""
[[ "${1-}" == "--no-build" ]] && NO_BUILD="--no-build"

OUT="results/cr0_zscan"

# The model choices are the defaults (docs/parameters.md).  For the choices of
# 2.0.1 (the grain energy balance is that of the paper, eq. 10), uncomment:
MODEL=()
# MODEL=(--metal-h2heat-ncr omukai2000 --metal-grain-balance tgas_field
#        --metal-photo-reverse-field tgas)

Z_VALUES=(1e-6 1e-5 1e-4 1e-3 1e-2 1e-1 1e+0)

for Z in "${Z_VALUES[@]}"; do
    echo ">>> Z_metal = ${Z}"
    bash run_collapse.sh \
        ${NO_BUILD} \
        --no-prim \
        --metal-zeta0 0 \
        --metal-lra-rate 0 \
        --metal-z-metal "${Z}" \
        ${MODEL[@]+"${MODEL[@]}"} \
        --no-plot \
        --no-resample \
        --out-dir  "${OUT}" \
        --save-dir "${OUT}"
    NO_BUILD="--no-build"
done

echo ""
echo "Done. HDF5 files:"
ls "${OUT}/metal_grain/"collapse_CR0_Z*.h5
