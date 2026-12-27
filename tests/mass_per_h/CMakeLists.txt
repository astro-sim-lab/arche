# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# mass_per_h — CTest gate for the mass per H nucleus choice (ChemParams::
# mass_per_h, core/state.h): hand values of m_H, the Constant/Composition switch
# of the facade thermo queries, T -> e -> T with He/H = 0.0789, 0.0822, 0.0833,
# rejection of invalid choices, that one step gives the same chemistry in both
# modes (every part of the kernel reads the same m_H), the continuum depth, and
# the Saha regime with Lyman-Werner radiation.  Links only arche::arche and
# includes api/arche_api.h (and kinetics/rates.h for the opacity).  See
# mass_per_h.cc.
add_executable(mass_per_h mass_per_h.cc)
target_link_libraries(mass_per_h PRIVATE arche::arche)
target_compile_definitions(mass_per_h PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5"
)
target_compile_options(mass_per_h PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME mass_per_h COMMAND mass_per_h)

# mass_per_h_kernel — the parts of the kernel the one-step checks above cannot
# reach (optically thick rates, the integrator's mean molecular weight, the dust
# per H nucleus of the grain-surface rates, the grain opacity and the continuum
# depths, the grain release and temperature, the energy rows of the residual and
# the Jacobian, the HD line slope).  Uses the
# internal headers (solve/chemistry.h).  See mass_per_h_kernel.cc.
add_executable(mass_per_h_kernel mass_per_h_kernel.cc)
target_link_libraries(mass_per_h_kernel PRIVATE arche::arche)
target_compile_definitions(mass_per_h_kernel PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5"
)
target_compile_options(mass_per_h_kernel PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME mass_per_h_kernel COMMAND mass_per_h_kernel)
