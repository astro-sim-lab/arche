# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# Unit tests of the ff_gamma collapse mode (src/apps/common/collapse_dynamics.h).
# Header-only and data-free.  Not part of the default build (EXCLUDE_FROM_ALL);
# tools/ci/run_ff_gamma.sh builds and runs them (see README.md).

# ff_gamma_estimator — the causal Theil–Sen estimator of the effective
# gamma = dlnP/dlnrho (exact for polytropes, spike rejection with a
# backward-difference negative control, window fill), f(gamma) with its
# [0, 0.95] limits (Omukai et al. 2005 p. 629), the free-fall phase and the
# INFO / WARNING lines.
add_executable(ff_gamma_estimator EXCLUDE_FROM_ALL ff_gamma_estimator.cc)
target_link_libraries(ff_gamma_estimator PRIVATE collapse_common)

# ff_gamma_source — PRIM_FF_GAMMA_SOURCE / METAL_FF_GAMMA_SOURCE.  The adiabatic
# source (the default) gives the t_eff of earlier versions (f(gamma_ad)
# unlimited, floor 1e-10 on 1 - f), checked against the formula written out in
# the test; name parsing and the refusals (unknown name, effective without the
# flag).
add_executable(ff_gamma_source EXCLUDE_FROM_ALL ff_gamma_source.cc)
target_link_libraries(ff_gamma_source PRIVATE collapse_common)

# Same CPU and floating-point flags as the applications (src/CMakeLists.txt).
target_compile_options(ff_gamma_estimator PRIVATE ${ARCHE_CXX_CPU_FLAGS})
target_compile_options(ff_gamma_source PRIVATE ${ARCHE_CXX_CPU_FLAGS})
