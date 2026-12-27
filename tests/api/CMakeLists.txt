# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# Tests of the public API of libarche: the C++ facade (api/arche_api.h) and the
# C ABI (api/arche_capi.h).  Each links only arche::arche, as an application
# does.  Not part of the default build (EXCLUDE_FROM_ALL); tools/ci/run_api.sh
# builds and runs them (see tests/api/README.md).  The default table paths are
# those of the source tree, so the tests run from any directory.

# api_facade — per-model, runtime-dispatch and registry entry points; mu and
# gamma against the EOS written out in the test; T -> e -> T; cell reset; input
# neutralisation and rejection; stiff start.
add_executable(api_facade EXCLUDE_FROM_ALL api_facade.cc)
target_link_libraries(api_facade PRIVATE arche::arche)

# api_capi — the same entry points through the C ABI, from a C source.  The link
# language is CXX so that the C++ runtime that libarche needs is linked.
add_executable(api_capi EXCLUDE_FROM_ALL api_capi.c)
target_link_libraries(api_capi PRIVATE arche::arche)
set_target_properties(api_capi PROPERTIES LINKER_LANGUAGE CXX)

# api_capi_model_choices — the three model choices of the C ABI (grain_balance,
# photo_reverse_field, h2heat_ncr): its defaults and the other values give the
# results of the C++ facade with the same ChemParams, bit for bit.  C++,
# includes the two public headers.
add_executable(api_capi_model_choices EXCLUDE_FROM_ALL api_capi_model_choices.cc)
target_link_libraries(api_capi_model_choices PRIVATE arche::arche)

# api_thread_order — a step does not depend on the steps before it on the same
# thread (the per-thread memos of the kernel) nor on other threads: steps in
# order, in reverse, by parameter set and on two threads equal steps taken alone
# on a new thread, bit for bit.  C++, includes only api/arche_api.h.
find_package(Threads REQUIRED)
add_executable(api_thread_order EXCLUDE_FROM_ALL api_thread_order.cc)
target_link_libraries(api_thread_order PRIVATE arche::arche Threads::Threads)

# api_float_io — the single-precision abundance I/O of the registry cells
# (model_cell_element_totals, model_cell_set_y_float, model_cell_get_y_float) and
# of the C ABI: totals, restoration onto them and zero charge, the grains scaled
# with the rounding of Gr_v, rejections, 4000 primordial and 300 + 500 metal
# steps of a cell stored in float, two threads, and the host cells
# (HostCell<float|double>, model_step; the C ABI _f/_d): double bit for bit with
# the registry calls, float through set/get_y_float.  C++, includes the two
# public headers.
add_executable(api_float_io EXCLUDE_FROM_ALL api_float_io.cc)
target_link_libraries(api_float_io PRIVATE arche::arche Threads::Threads)

foreach(test IN ITEMS api_facade api_capi api_capi_model_choices api_thread_order api_float_io)
    target_compile_definitions(${test} PRIVATE
        PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
        METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5"
    )
endforeach()

# Same CPU and floating-point flags as libarche and the applications
# (src/CMakeLists.txt).  C sources are not affected (C++-only generator
# expressions).
target_compile_options(api_facade PRIVATE ${ARCHE_CXX_CPU_FLAGS})
target_compile_options(api_capi PRIVATE ${ARCHE_CXX_CPU_FLAGS})
target_compile_options(api_capi_model_choices PRIVATE ${ARCHE_CXX_CPU_FLAGS})
target_compile_options(api_thread_order PRIVATE ${ARCHE_CXX_CPU_FLAGS})
target_compile_options(api_float_io PRIVATE ${ARCHE_CXX_CPU_FLAGS})
