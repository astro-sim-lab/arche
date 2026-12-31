# Copyright (C) 2026 Shingo Hirano and Sho Higashi
# Licensed under the MIT found in the
# https://github.com/astro-sim-lab/arche/blob/main/LICENSE
#
# CTest regression tests, built with -DARCHE_BUILD_TESTS=ON (see the top-level
# CMakeLists.txt) and run with ctest.

# icpx: the test targets instantiate the kernel templates in their own translation
# units and compare them bit for bit with libarche (and with the previous
# expression), so they need the floating-point model of libarche (-fp-model=precise,
# see ARCHE_CPU_FLAGS in the top-level CMakeLists.txt).  Only that flag, not
# -march: with g++ and -march=native (or x86-64-v3) the contraction to FMA differs
# between the two sides of those comparisons, and h2heat_ncr_option fails.  The flags
# of the tests with g++ and clang stay as they were.
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-fp-model=precise>)
endif()

# fesc_bound — CTest gate for the line escape fractions of cooling/cooling.h:
# fesc_H2 and fesc_HD lie in (0, 1] (the H2 fit of alpha(T) turns negative above
# about 1.54e4 K), fesc_HD is its stated fit (alpha > 0 on 10-1e4 K, held at the
# edges) and at 10 K matches the escape fraction of the single HD J = 1-0 line,
# hd_cooling is finite where exp(-tau) underflows, and h2_cooling is finite and >= 0
# below the lower edges of its fits down to 1e-3 K (0 where every coefficient underflows).
# Header-only and data-free.  See fesc_bound.cc.
add_executable(fesc_bound fesc_bound.cc)
target_link_libraries(fesc_bound PRIVATE arche::arche)
add_test(NAME fesc_bound COMMAND fesc_bound)

# exit_classification_gate — CTest gate for collapse_driver::check_exit.  Locks
# the order of the exit tests: every test that marks a broken state comes before
# the expected end (Normal), for which report_exit does not warn.  Because
# IEEE-754 makes `+Inf > x` true, testing the nH ceiling before isfinite()
# reported a diverged run as a NORMAL end; `e` leaked too, since `NaN <= 0.0` and
# `+Inf <= 0.0` are both false.  A finite but broken state (T_K moving by many
# decades in one step) leaked the same way until the one-step jump test
# (NonPhysical) was put before the ceiling.  Covers 3 state variables x {NaN,
# +Inf, -Inf} plus nH_stop, the jump threshold boundary, T_K <= 0, the same-step
# combinations, and the healthy-path classifications.  Header-only and data-free
# (links arche::arche only for the include path; the driver header lives under
# src/apps/common).  See exit_classification_gate.cc.
add_executable(exit_classification_gate exit_classification_gate.cc)
target_link_libraries(exit_classification_gate PRIVATE arche::arche)
target_include_directories(exit_classification_gate
                           PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
add_test(NAME exit_classification_gate COMMAND exit_classification_gate)

# eos_adiabatic — CTest gate for the specific internal energy of the EOS and the
# temperature update of the collapse applications: with no cooling and a fixed
# composition the update follows the adiabat d ln T / d ln rho = gamma_ad - 1
# (de/dT is the heat capacity of gamma_ad; e = c_V T is not), e -> 0 as T -> 0, and
# e_H2 is continuous at 1000 K and 1e6 K.  Data-free (the driver header lives
# under src/apps/common).  See eos_adiabatic.cc.
add_executable(eos_adiabatic eos_adiabatic.cc)
target_link_libraries(eos_adiabatic PRIVATE arche::arche)
target_include_directories(eos_adiabatic
                           PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
add_test(NAME eos_adiabatic COMMAND eos_adiabatic)

# output_create_failure_{prim,metal} — the collapse applications exit with status 1
# when the HDF5 output file cannot be created (here: a directory of the same name
# is in the way).  A short run (nH_stop = 1 cm^-3) from the source root, which the
# applications need to read data/*.h5.  The status must be exactly 1, so that a
# crash (134) or a silent 0 fails the test.
set(_ocf_dir ${CMAKE_CURRENT_BINARY_DIR}/output_create_failure)
add_test(NAME output_create_failure_prim
         COMMAND sh -c "mkdir -p '${_ocf_dir}/prim/collapse_CR0.h5' && PRIM_ZETA0=0 PRIM_XNH_STOP=1 PRIM_OUTDIR='${_ocf_dir}/prim' '$<TARGET_FILE:prim_collapse>' > /dev/null 2>&1; test $? -eq 1"
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
add_test(NAME output_create_failure_metal
         COMMAND sh -c "mkdir -p '${_ocf_dir}/metal/collapse_CR0_Z1e-3.h5' && METAL_ZETA0=0 METAL_Z_METAL=1e-3 METAL_XNH_STOP=1 METAL_OUTDIR='${_ocf_dir}/metal' '$<TARGET_FILE:metal_collapse>' > /dev/null 2>&1; test $? -eq 1"
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# grain_temperature_bound — CTest gate for the upper bound of the grain temperature
# of cooling/grain.h, T_gr <= max(T_gas, T_rad): for T_gas < T_rad (T_rad = 57.2 K)
# grtemp and grtemp_consistent (each GrainBalance) return a root in (T_gas, T_rad] at
# small tau and the bound T_rad where the root lies above it; for T_gas > T_rad a root
# <= T_gas.  Header-only and data-free.  See grain_temperature_bound.cc.
add_executable(grain_temperature_bound grain_temperature_bound.cc)
target_link_libraries(grain_temperature_bound PRIVATE arche::arche)
add_test(NAME grain_temperature_bound
         COMMAND grain_temperature_bound
                 --out ${CMAKE_CURRENT_BINARY_DIR}/grain_temperature_bound_out)

# grain_release_amount — CTest gate for the amount the grain release moves from a
# locked metal X_s to its gas species X over a width h (apply_grain_release_amount,
# solve/grain_evaporation.h): min(h r, X_s), so that X_s cannot round below 0 at
# complete evaporation, and X_s + X is conserved; Gr_v is bounded below by the
# call's V_end, not by 0.  Header-only and data-free.  See grain_release_amount.cc.
add_executable(grain_release_amount grain_release_amount.cc)
target_link_libraries(grain_release_amount PRIVATE arche::arche)
add_test(NAME grain_release_amount COMMAND grain_release_amount)

# grain_release_start — CTest gate for the start of the grain evaporation
# (plan_grain_release, solve/grain_evaporation.h): Gr_v = 0 is set to the volume at
# T_gr below 0.975 T_pyr and to that at 0.975 T_pyr from there on, so that a cell that
# starts hot releases its grains and locked metals; positive grains that evaporate with
# less neutral K than their charge give the rest to the electrons.  Reads
# data/metal_grain.h5.  See grain_release_start.cc.
add_executable(grain_release_start grain_release_start.cc)
target_link_libraries(grain_release_start PRIVATE arche::arche)
target_compile_definitions(grain_release_start PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
add_test(NAME grain_release_start COMMAND grain_release_start)

# grain_gas_heating — CTest gate for the grain term of the gas energy equation
# (cooling/cooling_grain.h, grain_term): where T_gas < T_rad and the grain temperature
# is at its upper bound T_rad, the gas receives the collisional gas-grain transfer
# (negative Lambda_gr: it heats the gas); elsewhere the radiative form
# 4 sigma_SB (T_gr^4 - T_rad^4) k_gr beta is kept; with MassPerH::Composition the
# transfer per gram of the cell's gas carries dust_per_gram_factor.  Header-only and
# data-free.  See grain_gas_heating.cc.
add_executable(grain_gas_heating grain_gas_heating.cc)
target_link_libraries(grain_gas_heating PRIVATE arche::arche)
add_test(NAME grain_gas_heating
         COMMAND grain_gas_heating
                 --out ${CMAKE_CURRENT_BINARY_DIR}/grain_gas_heating_out)

# energy_trad_crossing — CTest gate for the radiative term of the energy equation
# across T_rad (solve/integrator.h): from two metal_grain collapse states at z = 20,
# Z = 1 (n_H = 7.3e5 cm^-3, tau_cnt = 1.02 and n_H = 6.3e8 cm^-3, tau_cnt = 30), one
# chemistry call that starts above T_rad does not end below it, and one that starts
# below does not end above it; the same rule in the Saha step on a primordial state.
# Reads data/metal_grain.h5 and data/primordial.h5.  See energy_trad_crossing.cc.
add_executable(energy_trad_crossing energy_trad_crossing.cc)
target_link_libraries(energy_trad_crossing PRIVATE arche::arche)
target_compile_definitions(energy_trad_crossing PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5"
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME energy_trad_crossing
         COMMAND energy_trad_crossing
                 --out ${CMAKE_CURRENT_BINARY_DIR}/energy_trad_crossing_out)

# fixed_t_step_root — CTest gate for the fixed-temperature fallback of the
# backward-Euler step (integ::fixed_T_step, solve/integrator.h): every step it
# reports as solved is a backward-Euler root (one more Newton correction of the
# species at its end temperature has weighted RMS <= 1), from a metal_grain
# collapse state just below the evaporation of the water ice (n_H = 6.0e13
# cm^-3), with the ice evaporating within the step.  Reads data/metal_grain.h5.
# See fixed_t_step_root.cc.
add_executable(fixed_t_step_root fixed_t_step_root.cc)
target_link_libraries(fixed_t_step_root PRIVATE arche::arche)
target_compile_definitions(fixed_t_step_root PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
add_test(NAME fixed_t_step_root
         COMMAND fixed_t_step_root
                 --out ${CMAKE_CURRENT_BINARY_DIR}/fixed_t_step_root_out)

# coupled_step_stall — CTest gate for the coupled backward-Euler Newton
# (integ::coupled_step, solve/integrator.h) at the last monolayer of the water ice
# (n_H = 6.0e13 cm^-3, T0 = 163.3 K): three states where its line search stalls with a
# full correction kNewtonKappa < full_w <= 1 and two where a correction within the
# tolerance crosses the kink of the coverage are not accepted as the step's root, and
# be_step returns fixed_T_step's outcome; two neighbours converge.  Reads data/metal_grain.h5.  See coupled_step_stall.cc.
add_executable(coupled_step_stall coupled_step_stall.cc)
target_link_libraries(coupled_step_stall PRIVATE arche::arche)
target_compile_definitions(coupled_step_stall PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
add_test(NAME coupled_step_stall
         COMMAND coupled_step_stall
                 --out ${CMAKE_CURRENT_BINARY_DIR}/coupled_step_stall_out)

# coverage_kink_root — CTest gate for backward-Euler steps whose root lies just below one
# monolayer of water ice (n_H = 8.4e4 cm^-3, T = 49 K), closer to the kink of the
# coverage than the difference step of the Jacobian.  Reads data/metal_grain.h5.  See
# coverage_kink_root.cc.
add_executable(coverage_kink_root coverage_kink_root.cc)
target_link_libraries(coverage_kink_root PRIVATE arche::arche)
target_compile_definitions(coverage_kink_root PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
add_test(NAME coverage_kink_root COMMAND coverage_kink_root)

# yhe_constant_reject_{prim,metal} — a He/H off the abundance set's together with
# the constant mass per H nucleus (PRIM_YHE / METAL_YHE = 0.0789 and
# *_MASS_PER_H = constant, the default) stops the collapse application before the
# first step with exit status 1 and the error naming the pair
# (collapse_driver::check_yhe_mass_per_h).
set(_yhe_dir ${CMAKE_CURRENT_BINARY_DIR}/yhe_constant_reject)
add_test(NAME yhe_constant_reject_prim
         COMMAND sh -c "mkdir -p '${_yhe_dir}/prim' && PRIM_ZETA0=0 PRIM_XNH_STOP=1 PRIM_YHE=0.0789 PRIM_OUTDIR='${_yhe_dir}/prim' '$<TARGET_FILE:prim_collapse>' > /dev/null 2> '${_yhe_dir}/prim.err'; s=$?; test $s -eq 1 && grep -q 'differs from the abundance set' '${_yhe_dir}/prim.err'"
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
add_test(NAME yhe_constant_reject_metal
         COMMAND sh -c "mkdir -p '${_yhe_dir}/metal' && METAL_ZETA0=0 METAL_Z_METAL=1e-3 METAL_XNH_STOP=1 METAL_YHE=0.0789 METAL_OUTDIR='${_yhe_dir}/metal' '$<TARGET_FILE:metal_collapse>' > /dev/null 2> '${_yhe_dir}/metal.err'; s=$?; test $s -eq 1 && grep -q 'differs from the abundance set' '${_yhe_dir}/metal.err'"
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# yd_initial_{zero,reject}_prim — PRIM_YD (initial D/H): PRIM_YD=0 with PRIM_YHD=0 runs
# without deuterium to n_H = 1e4 cm^-3 (exit 0); PRIM_YD=1e-10 below the default
# y(HD) = 4e-10 leaves y(D) < 0 and stops before the first step (exit 1, "Invalid IC").
set(_yd_dir ${CMAKE_CURRENT_BINARY_DIR}/yd_initial)
add_test(NAME yd_initial_zero_prim
         COMMAND sh -c "mkdir -p '${_yd_dir}/zero' && PRIM_ZETA0=0 PRIM_XNH_STOP=1e4 PRIM_YD=0 PRIM_YHD=0 PRIM_OUTDIR='${_yd_dir}/zero' '$<TARGET_FILE:prim_collapse>' > /dev/null 2> '${_yd_dir}/zero.err'"
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
add_test(NAME yd_initial_reject_prim
         COMMAND sh -c "mkdir -p '${_yd_dir}/reject' && PRIM_ZETA0=0 PRIM_XNH_STOP=1 PRIM_YD=1e-10 PRIM_OUTDIR='${_yd_dir}/reject' '$<TARGET_FILE:prim_collapse>' > /dev/null 2> '${_yd_dir}/reject.err'; s=$?; test $s -eq 1 && grep -q 'Invalid IC: y_D' '${_yd_dir}/reject.err'"
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# initial_dust_per_h_{metal,metal_min} — the initial grains and locked metals of
# the metal collapse applications are per H nucleus: a run with
# METAL_MASS_PER_H=composition and METAL_YHE=0.0789 starts with the same y of the
# grains (all charge states), C(s) and O(s) as the default run (1e-14 relative), although its m_H is 1.3 %
# lower.  Short runs (nH_stop = 1 cm^-3) from the source root; the comparison is
# tests/mass_per_h/initial_dust.py (h5py, numpy; skipped with status 77 without
# them).
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  set(_idp_dir ${CMAKE_CURRENT_BINARY_DIR}/initial_dust_per_h)
  foreach(_idp_app metal_collapse arche_collapse_metal_minimal)
    if(_idp_app STREQUAL "metal_collapse")
      set(_idp_name initial_dust_per_h_metal)
      set(_idp_h5 collapse_CR0_Z1e-3.h5)
    else()
      set(_idp_name initial_dust_per_h_metal_min)
      set(_idp_h5 collapse_CR0_Z1e-3_min.h5)
    endif()
    set(_d ${_idp_dir}/${_idp_name})
    add_test(NAME ${_idp_name}
             COMMAND sh -c "mkdir -p '${_d}/ref' '${_d}/comp' && METAL_ZETA0=0 METAL_Z_METAL=1e-3 METAL_XNH_STOP=1 METAL_OUTDIR='${_d}/ref' '$<TARGET_FILE:${_idp_app}>' > '${_d}/ref.log' 2>&1 && METAL_ZETA0=0 METAL_Z_METAL=1e-3 METAL_XNH_STOP=1 METAL_YHE=0.0789 METAL_MASS_PER_H=composition METAL_OUTDIR='${_d}/comp' '$<TARGET_FILE:${_idp_app}>' > '${_d}/comp.log' 2>&1 && '${Python3_EXECUTABLE}' '${CMAKE_CURRENT_SOURCE_DIR}/mass_per_h/initial_dust.py' '${_d}/ref/${_idp_h5}' '${_d}/comp/${_idp_h5}'"
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(${_idp_name} PROPERTIES SKIP_RETURN_CODE 77)
  endforeach()
endif()

# mass_per_h, mass_per_h_kernel — the mass per H nucleus choice
# (ChemParams::mass_per_h): hand values, the Constant/Composition switch,
# T -> e -> T, rejection, the same chemistry in both modes, the Saha regime with
# Lyman-Werner radiation, and the kernel parts that act only where the gas is
# optically thick, in the Jacobian or near the grain sublimation temperatures.
# See tests/mass_per_h/CMakeLists.txt.
add_subdirectory(mass_per_h)

add_executable(recombination_heat recombination_heat.cc)
target_link_libraries(recombination_heat PRIVATE arche::arche)
add_test(NAME recombination_heat COMMAND recombination_heat)

# hminus_binding_credit — CTest gate for the H- binding credit of the chemistry heat
# (ContEmission::abundances, abundances_tau; n_H < 1e13 cm^-3): -0.754 eV per H2 formed through H-,
# zero at and above 1e13 cm^-3 and without the flag.  Reads data/primordial.h5.
# See hminus_binding_credit.cc.
add_executable(hminus_binding_credit hminus_binding_credit.cc)
target_link_libraries(hminus_binding_credit PRIVATE arche::arche)
target_compile_definitions(hminus_binding_credit PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME hminus_binding_credit COMMAND hminus_binding_credit)

# gas_mean_opacity — CTest gate for the Planck and Rosseland means at the cell's
# abundances (cooling/gas_opacity.h) and ContEmission::abundances_tau: per-process
# Planck means against the emission fits of Matsukoba et al. (2019, Table A2), the LTE
# means against their Tables A3/A4, kappa_P at ARCHE's LTE abundances against the LTE
# table, limits, and the wiring (default, tau_cnt, grain models).
# Reads data/primordial.h5 and data/metal_grain.h5, hence WORKING_DIRECTORY.
add_executable(gas_mean_opacity gas_mean_opacity.cc)
target_link_libraries(gas_mean_opacity PRIVATE arche::arche)
add_test(NAME gas_mean_opacity
         COMMAND gas_mean_opacity
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_executable(cont_emission_kirchhoff cont_emission_kirchhoff.cc)
target_link_libraries(cont_emission_kirchhoff PRIVATE arche::arche)
add_test(NAME cont_emission_kirchhoff COMMAND cont_emission_kirchhoff
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# cont_escape_option — CTest gate for ChemParams::cont_escape (solve/integrator.h
# cont_escape_fraction, continuum_at): the step law bit-identical to the expression
# before the option, the default model_default equal to smooth (primordial) and to step
# (grain model) bit for bit, the smooth law 1/[(1 + tau)(1 + tau/10)] of Hirano &
# Yoshida (2013, eq. 6) against literals and its limits, the wiring through
# continuum_at and chem_full_step, and the rejection of a cast value and of smooth
# for the grain models.  Reads data/primordial.h5 and data/metal_grain.h5, hence
# WORKING_DIRECTORY.  See cont_escape_option.cc.
add_executable(cont_escape_option cont_escape_option.cc)
target_link_libraries(cont_escape_option PRIVATE arche::arche)
add_test(NAME cont_escape_option
         COMMAND cont_escape_option
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# hd_cooling_option — CTest gate for ChemParams::hd_cooling (cooling/cooling.h
# hd_cooling_coeff): lipovka2005 bit-identical to the expression before the option;
# the pieces of the default ncr form (Coppola et al. 2011 LTE, Lipovka et al. 2005
# eq. 5, Galli & Palla 1998 eq. A.8) against hand values; never above L_LTE,
# increasing in n_H, both density limits; continuity at the joins; the wiring through
# lines_at and chem_full_step, the rejection of a cast value, and the reader of the
# collapse applications.  Reads data/primordial.h5 and data/metal_grain.h5, hence
# WORKING_DIRECTORY.  See hd_cooling_option.cc.
add_executable(hd_cooling_option hd_cooling_option.cc)
target_link_libraries(hd_cooling_option PRIVATE arche::arche)
target_include_directories(hd_cooling_option PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
add_test(NAME hd_cooling_option
         COMMAND hd_cooling_option
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# dplus_h2_option — CTest gate for ChemParams::dplus_h2_rate (models/primordial/rate_laws.h
# r56_Dp_H2_to_Hp_HD, row 57, D+ + H2 -> H+ + HD) in the four networks that have the row:
# ga08 (the default) is the Glover & Abel (2008) No. 39 fit, constant, langevin and
# faure2024 are 1.6e-9, 2.1e-9 and 1.5e-9 cm^3 s^-1; the reverse follows from detailed
# balance with the forward row for every choice; the cast-value rejection and the reader
# of the collapse applications.  Reads data/primordial.h5 and data/metal_grain.h5.  See
# dplus_h2_option.cc.
add_executable(dplus_h2_option dplus_h2_option.cc)
target_link_libraries(dplus_h2_option PRIVATE arche::arche)
target_include_directories(dplus_h2_option PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
target_compile_definitions(dplus_h2_option PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5"
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME dplus_h2_option COMMAND dplus_h2_option)

# finite_math_checks{,_fast_math,_finite_math_only} — CTest gate for core/finite.h, the NaN and
# Inf tests of the headers.  The same source is built with the default flags, with
# -ffast-math and with -ffinite-math-only (g++, clang, icx): in each the bit-pattern tests classify
# NaN, Inf and finite values correctly, and chem_full_step, instantiated in the test with those
# flags, still refuses an unset T_rad, a NaN or Inf abundance and a NaN or Inf saha_threshold_nH.
# Reads data/primordial.h5.  See finite_math_checks.cc.
add_executable(finite_math_checks finite_math_checks.cc)
target_link_libraries(finite_math_checks PRIVATE arche::arche)
target_compile_definitions(finite_math_checks PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME finite_math_checks COMMAND finite_math_checks)
if(CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang|IntelLLVM)$")
  foreach(_fm IN ITEMS fast_math:-ffast-math finite_math_only:-ffinite-math-only)
    string(REPLACE ":" ";" _fmp "${_fm}")
    list(GET _fmp 0 _fm_name)
    list(GET _fmp 1 _fm_flag)
    add_executable(finite_math_checks_${_fm_name} finite_math_checks.cc)
    target_link_libraries(finite_math_checks_${_fm_name} PRIVATE arche::arche)
    target_compile_definitions(finite_math_checks_${_fm_name} PRIVATE
        PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
        ARCHE_TEST_FINITE_MATH_ONLY)
    # icx: undo the -fp-model=precise of the directory option above.  This has to come before
    # ${_fm_flag}: a later -fp-model=fast cancels it (icx 2025.0).
    target_compile_options(finite_math_checks_${_fm_name} PRIVATE
        $<$<CXX_COMPILER_ID:IntelLLVM>:-fp-model=fast> ${_fm_flag})
    add_test(NAME finite_math_checks_${_fm_name} COMMAND finite_math_checks_${_fm_name})
  endforeach()
endif()

# per_species_substep_gate — CTest gate for ChemSolver::per_species_substep
# (solve/per_species_substep.h): at two free-fall states (n_H = 1e3 and 3e12 cm^-3) one
# host step with eps = 5e-4 agrees with backward_euler_adaptive (y(e) 1e-3, y(H2) 1e-4, y(HD)
# 5e-3), the y(HD) difference shrinks with eps, and the nuclei are conserved.  Reads data/primordial.h5.  See per_species_substep_gate.cc.
add_executable(per_species_substep_gate per_species_substep_gate.cc)
target_link_libraries(per_species_substep_gate PRIVATE arche::arche)
target_compile_definitions(per_species_substep_gate PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME per_species_substep_gate COMMAND per_species_substep_gate)

# backward_euler_one_step_checked_gate — CTest gate for ChemSolver::backward_euler_one_step_checked
# (solve/chemistry.h): where y(H2), y(e), y(HD) and T change little the result is
# the one step's bit for bit with no fallback counted; at a hot H2-destruction state
# (n_H = 1e10 cm^-3, T = 2600 K) it is backward_euler_adaptive's bit for bit with one fallback;
# the thresholds act; invalid thresholds are refused.  Reads data/primordial.h5.
# See backward_euler_one_step_checked_gate.cc.
add_executable(backward_euler_one_step_checked_gate backward_euler_one_step_checked_gate.cc)
target_link_libraries(backward_euler_one_step_checked_gate PRIVATE arche::arche)
target_compile_definitions(backward_euler_one_step_checked_gate PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME backward_euler_one_step_checked_gate COMMAND backward_euler_one_step_checked_gate)

# conservation_zero — charge neutralisation where the only charge carriers are traces:
# the projection removes ions entirely, whatever the rounding, and keeps y >= 0; first
# calls on a gas without ions, all four models.
add_executable(conservation_zero conservation_zero.cc)
target_link_libraries(conservation_zero PRIVATE arche::arche)
target_compile_definitions(conservation_zero PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
add_test(NAME conservation_zero COMMAND conservation_zero)

# rosenbrock_step — CTest gate for the Rosenbrock step kernel (solve/rosenbrock.h):
# observed order 3 of the end value and order 2 of the embedded value (local errors
# O(h^4), O(h^3)) on y' = -2y, L-stability, and convergence plus conservation of
# y1 + y2 + y3 on Robertson's problem against a scipy Radau reference.  Header-only
# and data-free.  See rosenbrock_step.cc.
add_executable(rosenbrock_step rosenbrock_step.cc)
target_link_libraries(rosenbrock_step PRIVATE arche::arche)
add_test(NAME rosenbrock_step
         COMMAND rosenbrock_step --out ${CMAKE_CURRENT_BINARY_DIR})

# rosenbrock_gate — CTest gate for ChemSolver::rosenbrock_rodas3 (solve/rosenbrock.h,
# rosenbrock_attempt): at two free-fall states (n_H = 1e3 and 3e12 cm^-3) one host step
# agrees with backward_euler_adaptive at rtol = 1e-6 (y(e), y(H2), y(HD)), conserves the nuclei and the
# charge, converges with the tolerance; with J_LW21 > 0 (H- photodetachment of a 1e4 K black body)
# y(e), y(H2), y(HD), y(H-), Lambda_net and the nuclei, rosenbrock at rtol = 1e-6 against
# backward_euler_adaptive at 1e-8, and above n_H = 1e13 cm^-3 (where the chemistry heat reads the
# change of y(H2)) Lambda_net and y(H2).  Reads data/primordial.h5.
# See rosenbrock_gate.cc.
add_executable(rosenbrock_gate rosenbrock_gate.cc)
target_link_libraries(rosenbrock_gate PRIVATE arche::arche)
target_compile_definitions(rosenbrock_gate PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME rosenbrock_gate COMMAND rosenbrock_gate)

# rosenbrock_jump_stall — CTest regression for ChemSolver::rosenbrock_rodas3 at a jump of the rate
# function (the gas opacity at log10 R = -5): the input of the call at which the one-zone
# t0p1 track failed (n_H = 5.05e11 cm^-3) completes, falls back to backward_euler_adaptive's pair, and
# agrees with backward_euler_adaptive at rtol = 1e-6.  Reads data/primordial.h5.  See rosenbrock_jump_stall.cc.
add_executable(rosenbrock_jump_stall rosenbrock_jump_stall.cc)
target_link_libraries(rosenbrock_jump_stall PRIVATE arche::arche)
target_compile_definitions(rosenbrock_jump_stall PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME rosenbrock_jump_stall COMMAND rosenbrock_jump_stall)

# rosenbrock_order — CTest gate for the convergence order of ChemSolver::rosenbrock_rodas3 at
# n_H = 3e17 cm^-3 (energy row of the Jacobian): ln T and ln y(H2) over 2e-2 t_ff with
# 2, 4, 8, 16 single steps, against 128, converge with a fitted order >= 2.5.  Reads data/primordial.h5.
# See rosenbrock_order.cc.
add_executable(rosenbrock_order rosenbrock_order.cc)
target_link_libraries(rosenbrock_order PRIVATE arche::arche)
target_compile_definitions(rosenbrock_order PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME rosenbrock_order COMMAND rosenbrock_order)

# grain_balance_option — CTest gate for ChemParams::grain_balance, the choice
# of the energy balance of the grain temperature (cooling/cooling_grain.h):
# the energy identity between each balance and the grain cooling Lambda_gr at
# points with T_gr < T_gas (relative max(1e-9, 10 x the bisection bound),
# built independently of the kernel's balance; tau up to 5, T_rad up to
# 57 K), Lambda_gr where tgas_field clamps T_gr at T_gas, tgas_field (the
# default before emitter_field) bit-identical to the solve without the choice,
# the wiring through continuum_at
# and chem_full_step for both metal models and both integrators (backward Euler
# and the BDF2 hand-over), and the rejection of invalid values.  Reads
# data/metal_grain.h5, hence WORKING_DIRECTORY.  See grain_balance_option.cc.
add_executable(grain_balance_option grain_balance_option.cc)
target_link_libraries(grain_balance_option PRIVATE arche::arche)
add_test(NAME grain_balance_option
         COMMAND grain_balance_option
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# grain_opacity_low_t — CTest gate for the grain Planck mean opacity kp_gr
# (cooling/grain.h) below 5 K: kp_gr(5 K) (T / 5 K)^2, positive, continuous at 5 K.
# Needs no data files.  See grain_opacity_low_t.cc.
add_executable(grain_opacity_low_t grain_opacity_low_t.cc)
target_link_libraries(grain_opacity_low_t PRIVATE arche::arche)
add_test(NAME grain_opacity_low_t COMMAND grain_opacity_low_t)

# radiation_field_options — CTest gate for the radiation field made by what
# emits in the model: the grain energy balance emitter_field (energy
# identities at T_gr < T_gas within max(1e-9, 10 x the bisection bound),
# conservation of the absorbed gas emission, the limits tau = 0 and
# kappa_gas = 0) and the photon reverse field mix (non-photon coefficients
# bit-identical, the photon reverses against an independent call at
# T = T_gr for T_gr below and above T_gas, finiteness and the monotone bound
# on a grid, compact model), the wiring through continuum_at and chem_full_step
# for both metal models and both integrators, and the rejection of invalid
# values.  Reads data/metal_grain.h5, hence WORKING_DIRECTORY.  See
# radiation_field_options.cc.
add_executable(radiation_field_options radiation_field_options.cc)
target_link_libraries(radiation_field_options PRIVATE arche::arche)
add_test(NAME radiation_field_options
         COMMAND radiation_field_options
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# water_chain_rates — CTest gate for ChemParams::water_chain_rate22 (reactions
# 348, 377, 410 from UMIST RATE22): the three forward coefficients against the
# formulas written out, the reverses following, every other slot bit-identical,
# and the compact model.  Reads data/metal_grain.h5, hence WORKING_DIRECTORY.
# See water_chain_rates.cc.
add_executable(water_chain_rates water_chain_rates.cc)
target_link_libraries(water_chain_rates PRIVATE arche::arche)
add_test(NAME water_chain_rates
         COMMAND water_chain_rates
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# metal_fit_ranges — CTest gate for the metal rows held at an end of the temperature
# range of their fit, and for rows 616 and 643: values, collision limits, continuity
# and the compact model.  Reads data/metal_grain.h5, hence WORKING_DIRECTORY.  See
# metal_fit_ranges.cc.
add_executable(metal_fit_ranges metal_fit_ranges.cc)
target_link_libraries(metal_fit_ranges PRIVATE arche::arche)
add_test(NAME metal_fit_ranges
         COMMAND metal_fit_ranges
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# metal_grain_rate_slots — CTest gate for the rate slot each grain-surface reaction row
# reads.  Reads data/metal_grain.h5, hence WORKING_DIRECTORY.  See
# metal_grain_rate_slots.cc.
add_executable(metal_grain_rate_slots metal_grain_rate_slots.cc)
target_link_libraries(metal_grain_rate_slots PRIVATE arche::arche)
add_test(NAME metal_grain_rate_slots
         COMMAND metal_grain_rate_slots
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_executable(metal_endothermic_rates metal_endothermic_rates.cc)
target_link_libraries(metal_endothermic_rates PRIVATE arche::arche)
add_test(NAME metal_endothermic_rates
         COMMAND metal_endothermic_rates
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# molecular_collider_density — CTest gate for the collider density: the CO, OH and H2O
# cooling stays finite for y_H2 > 1 (collider fraction 1 - y_H2 cut at 0) and is unchanged
# for y_H2 <= 1.  See molecular_collider_density.cc.
add_executable(molecular_collider_density molecular_collider_density.cc)
target_link_libraries(molecular_collider_density PRIVATE arche::arche)
add_test(NAME molecular_collider_density COMMAND molecular_collider_density)

# lte_blend_overflow — CTest gate for the critical-density ratio: build_prim_context of the GA08 blend
# caps crit_ratio = nH / n_cr at DBL_MAX when it overflows (T ~ 4.7e6 K), and
# finite ratios are untouched.  See lte_blend_overflow.cc.
add_executable(lte_blend_overflow lte_blend_overflow.cc)
target_link_libraries(lte_blend_overflow PRIVATE arche::arche)
add_test(NAME lte_blend_overflow COMMAND lte_blend_overflow)

# fs_collision_coef — CTest gate for ChemParams::fs_coef, the collision
# coefficients of the O I and C I fine-structure cooling
# (cooling/fs_collision_coef.h): names and invalid values; every table
# against a second number printed in the same paper or another one; the
# treatment below and above each table; detailed balance (LTE populations at
# high density) and the low-density limit for each collision partner; the
# defaults bit-identical; the wiring through chem_full_step with either
# integrator.  Reads data/metal_grain.h5, hence WORKING_DIRECTORY.  See
# fs_collision_coef.cc.
add_executable(fs_collision_coef fs_collision_coef.cc)
target_link_libraries(fs_collision_coef PRIVATE arche::arche)
add_test(NAME fs_collision_coef
         COMMAND fs_collision_coef
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# magnetic_eta_hall — CTest gate for the signed Hall diffusivity eta_H of
# model_resistivity / arche_model_resistivity: eta_O and eta_A against a stored
# table (four models), eta_H and the identity (eta_O+eta_A)^2 + eta_H^2 = (c^2/4pi)^2 /
# (sigma_P^2 + sigma_H^2) against an independent two-fluid evaluation, the
# special values, eta_H ~ B at large |beta|, and the C ABI against the C++
# facade.  Reads data/*.h5, hence WORKING_DIRECTORY.  See magnetic_eta_hall.cc.
add_executable(magnetic_eta_hall magnetic_eta_hall.cc)
target_link_libraries(magnetic_eta_hall PRIVATE arche::arche)
add_test(NAME magnetic_eta_hall
         COMMAND magnetic_eta_hall
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# metal_option_app_check — app-level CTest for METAL_WATER_CHAIN_RATES and the
# O I / C I collision coefficients (METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_*):
# attribute, effect, explicit default bit-identical, refusal of unknown names, for
# metal_collapse and arche_collapse_metal_minimal, and run_collapse.sh.  Needs
# Python 3 with h5py and numpy (exit 77 = skipped otherwise).
if(Python3_Interpreter_FOUND AND TARGET metal_collapse
   AND TARGET arche_collapse_metal_minimal)
  add_test(NAME metal_option_app_check
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_SOURCE_DIR}/tests/metal_option_app_check.py
                   --metal $<TARGET_FILE:metal_collapse>
                   --minimal $<TARGET_FILE:arche_collapse_metal_minimal>
                   --script ${CMAKE_SOURCE_DIR}/run_collapse.sh
                   --out ${CMAKE_CURRENT_BINARY_DIR}/metal_option_app_check
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  set_tests_properties(metal_option_app_check PROPERTIES SKIP_RETURN_CODE 77)
endif()

# invalid_settings_app_check — app-level CTest: the collapse apps refuse an invalid
# setting (not a number, out of range, NaN, a combination the library rejects, an
# unreadable table) with an ERROR line and exit status 1 before the first step.
# See invalid_settings_app_check.py.
if(Python3_Interpreter_FOUND AND TARGET metal_collapse AND TARGET prim_collapse)
  # An empty generator expression would reach the script as an empty argument
  # (read as the path ".").  An empty list variable adds no argument.
  set(_invalid_settings_xray "")
  if(ARCHE_XRAY)
    set(_invalid_settings_xray --xray)
  endif()
  add_test(NAME invalid_settings_app_check
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_SOURCE_DIR}/tests/invalid_settings_app_check.py
                   --prim $<TARGET_FILE:prim_collapse>
                          $<TARGET_FILE:arche_collapse_prim_minimal>
                   --metal $<TARGET_FILE:metal_collapse>
                           $<TARGET_FILE:arche_collapse_metal_minimal>
                   ${_invalid_settings_xray}
                   --out ${CMAKE_CURRENT_BINARY_DIR}/invalid_settings_app_check
           COMMAND_EXPAND_LISTS
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endif()

# water_chain_rates_demo_reject_metal_chem_{rate22,name} — metal_chem does not
# read METAL_WATER_CHAIN_RATES: it stops with exit status 1 on rate22 (with a
# message) and on an unknown name.
if(TARGET metal_chem)
  add_test(NAME water_chain_rates_demo_reject_metal_chem_rate22
           COMMAND ${CMAKE_COMMAND} -E env METAL_WATER_CHAIN_RATES=rate22
                   $<TARGET_FILE:metal_chem>
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  set_tests_properties(water_chain_rates_demo_reject_metal_chem_rate22 PROPERTIES
                       PASS_REGULAR_EXPRESSION
                       "does not read METAL_WATER_CHAIN_RATES='rate22'")
  add_test(NAME water_chain_rates_demo_reject_metal_chem_name
           COMMAND sh -c "METAL_WATER_CHAIN_RATES=rate12 '$<TARGET_FILE:metal_chem>' > /dev/null 2>&1; test $? -eq 1"
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endif()

# fs_collision_coef_demo_reject_metal_chem_{choice,name} — metal_chem does not
# read METAL_OI_H_COEF, METAL_CI_H_COEF, METAL_FS_*: it stops with exit status 1
# on a non-default value (with a message) and on an unknown name.
if(TARGET metal_chem)
  add_test(NAME fs_collision_coef_demo_reject_metal_chem_choice
           COMMAND ${CMAKE_COMMAND} -E env METAL_FS_HE=on
                   $<TARGET_FILE:metal_chem>
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  set_tests_properties(fs_collision_coef_demo_reject_metal_chem_choice PROPERTIES
                       PASS_REGULAR_EXPRESSION
                       "does not read METAL_FS_HE='on'")
  add_test(NAME fs_collision_coef_demo_reject_metal_chem_name
           COMMAND sh -c "METAL_OI_H_COEF=unknown '$<TARGET_FILE:metal_chem>' > /dev/null 2>&1; test $? -eq 1"
           WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
endif()

# xray_energy_budget — CTest gate for the X-ray ionization rates
# (cooling/xray_secondary.h ionization_rates): energy budget, cross terms.
# Header only; built in every configuration (the function does not depend on
# ARCHE_XRAY).  See xray_energy_budget.cc.
add_executable(xray_energy_budget xray_energy_budget.cc)
target_include_directories(xray_energy_budget PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
add_test(NAME xray_energy_budget COMMAND xray_energy_budget)

# xray_split — CTest gate (ARCHE_XRAY builds only) for the wiring of the X-ray ionization
# rates into chem_full_step: the extra H+, He+ and electrons of one call against
# ionization_rates.  Reads data/primordial.h5.  See xray_split.cc.
if(ARCHE_XRAY)
  add_executable(xray_split xray_split.cc)
  target_link_libraries(xray_split PRIVATE arche::arche)
  target_compile_definitions(xray_split PRIVATE
      PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
  add_test(NAME xray_split COMMAND xray_split)
endif()

# lw_rates — CTest gate for the Lyman-Werner rate coefficients
# (solve/integrator.h lw_rates) and the H- photodetachment factor of the
# spectral shape (kinetics/lw_spectrum.h): H2 bit-identical to Wolcott-Green &
# Haiman (2019) eqs. 7-8 written out in the test and within 10% of the fit drawn
# in their Fig. 2, the default H- rate bit-identical to 1.1e-10 J_LW21, the HD
# rate against 40-digit literals of Wolcott-Green & Haiman (2011) eq. 8, the
# factor against adaptive quadrature and the literature, and the run-time reader
# of the collapse applications.  The cross-shielding factors of WG11 eqs. 11-13
# and their wiring through chem_full_step (reads data/primordial.h5).  See
# lw_rates.cc.
add_executable(lw_rates lw_rates.cc)
target_link_libraries(lw_rates PRIVATE arche::arche)
target_compile_definitions(lw_rates PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
target_include_directories(lw_rates PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
# The bit-identity checks evaluate the same expressions in this test and in
# libarche, so both must be compiled with the same CPU flags (with -march=native
# Clang contracts a*b+c into FMA in the library; without it here the last bit
# differs).
target_compile_options(lw_rates PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME lw_rates COMMAND lw_rates)

# lw_spectrum_reject_{prim,metal}_collapse_{name,tbb} — the collapse
# applications stop with exit status 1 before the first step for an unknown
# *_LW_SPECTRUM and for blackbody without *_LW_TBB; lw_spectrum_demo_reject —
# the chemistry demos (prim_chem, metal_chem) do not read *_LW_SPECTRUM and
# stop with a message.
foreach(_app IN ITEMS prim_collapse:PRIM metal_collapse:METAL)
  string(REPLACE ":" ";" _ap "${_app}")
  list(GET _ap 0 _exe)
  list(GET _ap 1 _pre)
  if(TARGET ${_exe})
    add_test(NAME lw_spectrum_reject_${_exe}_name
             COMMAND sh -c "${_pre}_ZETA0=0 ${_pre}_Z_METAL=1e-3 ${_pre}_XNH_STOP=1 ${_pre}_LW_SPECTRUM=t4 ${_pre}_OUTDIR='${CMAKE_CURRENT_BINARY_DIR}/lw_spectrum_reject' '$<TARGET_FILE:${_exe}>' > /dev/null 2>&1; test $? -eq 1"
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    add_test(NAME lw_spectrum_reject_${_exe}_tbb
             COMMAND sh -c "${_pre}_ZETA0=0 ${_pre}_Z_METAL=1e-3 ${_pre}_XNH_STOP=1 ${_pre}_LW_SPECTRUM=blackbody ${_pre}_OUTDIR='${CMAKE_CURRENT_BINARY_DIR}/lw_spectrum_reject' '$<TARGET_FILE:${_exe}>' > /dev/null 2>&1; test $? -eq 1"
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  endif()
endforeach()
foreach(_demo IN ITEMS prim_chem:PRIM metal_chem:METAL)
  string(REPLACE ":" ";" _dp "${_demo}")
  list(GET _dp 0 _exe)
  list(GET _dp 1 _pre)
  if(TARGET ${_exe})
    add_test(NAME lw_spectrum_demo_reject_${_exe}
             COMMAND ${CMAKE_COMMAND} -E env ${_pre}_LW_SPECTRUM=powerlaw
                     $<TARGET_FILE:${_exe}>
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(lw_spectrum_demo_reject_${_exe} PROPERTIES
                         PASS_REGULAR_EXPRESSION
                         "does not read ${_pre}_LW_SPECTRUM='powerlaw'")
  endif()
endforeach()

# h2heat_ncr_option — CTest gate for ChemParams::h2heat_ncr, the choice of the
# critical density in the heating fraction of the H2 formation energy
# (cooling/h2_formation_heating.h).  n_cr and f of every single-step choice
# against literals evaluated independently at 40 digits, the table edges
# (100 K, 5000 K) and the interval lookup, omukai2000 (the default before
# cascade) bit-identical to the previous expression and to the previous kernel
# of compute_chemistry_cooling
# (four models), the wiring through compute_chemistry_cooling (including the
# grain channel of the compact metal network) and through integ::evaluate and
# the energy row of the Newton matrix, the rejection of invalid values, and the
# tables against thermal averages of per-level sums of the Lique (2015) rate
# coefficients.  Reads data/primordial.h5, hence WORKING_DIRECTORY.  See
# h2heat_ncr_option.cc.
add_executable(h2heat_ncr_option h2heat_ncr_option.cc)
target_link_libraries(h2heat_ncr_option PRIVATE arche::arche)
add_test(NAME h2heat_ncr_option
         COMMAND h2heat_ncr_option
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# h2heat_cascade_option — CTest gate for h2heat_ncr = cascade and its
# sub-options (cooling/h2_formation_cascade.h): names and their rejection
# (also by the run-time reader of src/apps/common), the HDF5 attribute,
# agreement with a Python implementation of the model at 82 points, the low-
# and high-density limits, the reduction to the two-level lique2015 f, the
# energy identity, the mix rule, the edges and the guards, the wiring through
# compute_chemistry_cooling (both metal networks for the grain channel), and
# lowt.  Reads data/primordial.h5, hence WORKING_DIRECTORY.  See
# h2heat_cascade_option.cc.
add_executable(h2heat_cascade_option h2heat_cascade_option.cc)
target_link_libraries(h2heat_cascade_option PRIVATE arche::arche)
target_include_directories(h2heat_cascade_option
                           PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
add_test(NAME h2heat_cascade_option
         COMMAND h2heat_cascade_option
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# h2heat_ncr_reject_{prim,metal}_{name,sub} — the collapse applications stop
# with exit status 1 before the first step for an unknown *_H2HEAT_NCR and for
# a cascade sub-option without *_H2HEAT_NCR=cascade.
foreach(_app IN ITEMS prim_collapse:PRIM metal_collapse:METAL)
  string(REPLACE ":" ";" _ap "${_app}")
  list(GET _ap 0 _exe)
  list(GET _ap 1 _pre)
  if(TARGET ${_exe})
    add_test(NAME h2heat_ncr_reject_${_exe}_name
             COMMAND sh -c "${_pre}_ZETA0=0 ${_pre}_Z_METAL=1e-3 ${_pre}_XNH_STOP=1 ${_pre}_H2HEAT_NCR=omukai ${_pre}_OUTDIR='${CMAKE_CURRENT_BINARY_DIR}/h2heat_ncr_reject' '$<TARGET_FILE:${_exe}>' > /dev/null 2>&1; test $? -eq 1"
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    add_test(NAME h2heat_ncr_reject_${_exe}_sub
             COMMAND sh -c "${_pre}_ZETA0=0 ${_pre}_Z_METAL=1e-3 ${_pre}_XNH_STOP=1 ${_pre}_H2HEAT_NCR=lique2015 ${_pre}_H2HEAT_CASCADE_SPLIT=present ${_pre}_OUTDIR='${CMAKE_CURRENT_BINARY_DIR}/h2heat_ncr_reject' '$<TARGET_FILE:${_exe}>' > /dev/null 2>&1; test $? -eq 1"
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
  endif()
endforeach()

# h2heat_ncr_demo_reject — the chemistry demos (prim_chem, metal_chem) do not
# read h2heat_ncr or the cascade sub-options; they stop with a message.
foreach(_demo IN ITEMS prim_chem:PRIM metal_chem:METAL)
  string(REPLACE ":" ";" _dp "${_demo}")
  list(GET _dp 0 _exe)
  list(GET _dp 1 _pre)
  if(TARGET ${_exe})
    add_test(NAME h2heat_ncr_demo_reject_${_exe}_ncr
             COMMAND ${CMAKE_COMMAND} -E env ${_pre}_H2HEAT_NCR=cascade
                     $<TARGET_FILE:${_exe}>
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(h2heat_ncr_demo_reject_${_exe}_ncr PROPERTIES
                         PASS_REGULAR_EXPRESSION
                         "does not read ${_pre}_H2HEAT_NCR='cascade'")
    add_test(NAME h2heat_ncr_demo_reject_${_exe}_sub
             COMMAND ${CMAKE_COMMAND} -E env
                     ${_pre}_H2HEAT_CASCADE_SPLIT=present
                     $<TARGET_FILE:${_exe}>
             WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(h2heat_ncr_demo_reject_${_exe}_sub PROPERTIES
                         PASS_REGULAR_EXPRESSION
                         "does not read ${_pre}_H2HEAT_CASCADE_SPLIT='present'")
  endif()
endforeach()

# h2heat_lique_table — the Lique (2015) tables of cooling/h2_formation_heating.h
# equal, line for line, the output of tools/python/gen_h2heat_lique_table.py
# for the supplementary rate file of Lique 2015 (Rates_H_H2.dat).  The file is
# not shipped; give its path with -DARCHE_LIQUE2015_RATES=<path>.  Without it
# (or without Python 3) the test is not registered; a path that does not exist
# fails it.
set(ARCHE_LIQUE2015_RATES "" CACHE FILEPATH
    "Lique 2015 Rates_H_H2.dat for the h2heat_lique_table test (empty: not registered)")
if(ARCHE_LIQUE2015_RATES AND Python3_Interpreter_FOUND)
  add_test(NAME h2heat_lique_table
           COMMAND ${Python3_EXECUTABLE}
                   ${CMAKE_SOURCE_DIR}/tools/python/gen_h2heat_lique_table.py
                   ${ARCHE_LIQUE2015_RATES}
                   --check ${CMAKE_SOURCE_DIR}/src/include/cooling/h2_formation_heating.h)
endif()

add_executable(hydrogen_excitation hydrogen_excitation.cc)
target_link_libraries(hydrogen_excitation PRIVATE arche::arche)
add_test(NAME hydrogen_excitation COMMAND hydrogen_excitation)

# photo_reverse_levels — ChemParams::photo_reverse_levels (photon reverses of
# H + e by entrance level, kinetics/hydrogen_excitation.h weight_photo_reverses):
# the f_n table, the limits of the weight (LTE gives 1, empty excited levels give
# f_>5 b_high), the log-domain sum, lte bit for bit, the two reverse slots of
# every model's kernel against W and b_1 (1e-12) with Tgas and Mix, rejection of
# a cast value.  Reads data/primordial.h5 and data/metal_grain.h5.
add_executable(photo_reverse_levels photo_reverse_levels.cc)
target_link_libraries(photo_reverse_levels PRIVATE arche::arche)
target_compile_definitions(photo_reverse_levels PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
target_compile_options(photo_reverse_levels PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME photo_reverse_levels COMMAND photo_reverse_levels)

# photo_reverse_thin — the photon reverses are proportional to the continuum depth
# in thin gas, with no cut to 0 at a small depth: the reverse loop, the metal
# kernels (Tgas and Mix) and the kernels without grains; the depth is on
# ChemShielding::cnt_column in every model, and a zero column gives no photon reverse.
# Reads data/primordial.h5 and data/metal_grain.h5.
add_executable(photo_reverse_thin photo_reverse_thin.cc)
target_link_libraries(photo_reverse_thin PRIVATE arche::arche)
target_compile_definitions(photo_reverse_thin PRIVATE
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5"
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
target_compile_options(photo_reverse_thin PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME photo_reverse_thin COMMAND photo_reverse_thin)

# three_body_hd — CTest gate for row 50 (HD + H -> 2H + D) and the three-body HD
# formation 2H + D -> HD + H (models/rate_kernel.h, primordial and metal_grain kernels):
# the formation equals row 19 (3H -> H2 + H), and the pair is in detailed balance
# above n_cr,HD.  Reads data/primordial.h5 and data/metal_grain.h5.  See three_body_hd.cc.
add_executable(three_body_hd three_body_hd.cc)
target_link_libraries(three_body_hd PRIVATE arche::arche)
target_compile_definitions(three_body_hd PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5"
    PRIM_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/primordial.h5")
add_test(NAME three_body_hd COMMAND three_body_hd)

# no_metal_water_chain — run_collapse.sh reads and checks METAL_WATER_CHAIN_RATES only
# when it runs the metal network: with --no-metal an invalid value (environment or
# option) is accepted (exit 0), with the metal run on it exits 1 and names the
# variable.  No binary is started and no data are read.
add_test(NAME no_metal_water_chain
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/no_metal_water_chain.sh
                ${CMAKE_SOURCE_DIR}
                ${CMAKE_CURRENT_BINARY_DIR}/no_metal_water_chain_out)

# exp_range — CTest gate for core/exp_range.h: std::exp returns +0 below kExpZeroBelow
# and +inf above kExpInfAbove on this machine, so exp_or_zero and evap_step, which
# answer those arguments without the math library, keep the library's results bit for
# bit.  Compiled with the CPU flags of libarche (the kernels' library path).
# Header-only and data-free.  See exp_range.cc.
add_executable(exp_range exp_range.cc)
target_link_libraries(exp_range PRIVATE arche::arche)
target_compile_options(exp_range PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME exp_range COMMAND exp_range)

add_executable(metal_ionization metal_ionization.cc)
target_link_libraries(metal_ionization PRIVATE arche::arche)
target_include_directories(metal_ionization
                           PRIVATE ${CMAKE_SOURCE_DIR}/src/apps/common)
add_test(NAME metal_ionization COMMAND metal_ionization)
add_test(NAME metal_ionization_app
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/check-metal-chem.sh
                 $<TARGET_FILE:metal_chem>
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_executable(surface_site_count surface_site_count.cc)
target_link_libraries(surface_site_count PRIVATE arche::arche)
target_compile_options(surface_site_count PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME surface_site_count COMMAND surface_site_count)

add_executable(grain_continuum grain_continuum.cc)
target_link_libraries(grain_continuum PRIVATE arche::arche)
target_compile_definitions(grain_continuum PRIVATE
    METAL_CHEM_TABLE="${PROJECT_SOURCE_DIR}/data/metal_grain.h5")
target_compile_options(grain_continuum PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME grain_continuum COMMAND grain_continuum)

# grain_chemisorption_charging — barrier crossings of direct chemisorption (gas
# temperature) and of O + CO -> CO2, the thermionic exponent W + (Z + 1/2) e^2/a,
# the dust bulk density and the grain-grain rates' rho_dust^(-1/2).  Needs no data
# files.  See grain_chemisorption_charging.cc.
add_executable(grain_chemisorption_charging grain_chemisorption_charging.cc)
target_link_libraries(grain_chemisorption_charging PRIVATE arche::arche)
target_compile_options(grain_chemisorption_charging PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME grain_chemisorption_charging COMMAND grain_chemisorption_charging)

# Check the hot reaction coefficients in each assembled network and run a C API step.
add_executable(high_temperature_rates high_temperature_rates.cc)
target_link_libraries(high_temperature_rates PRIVATE arche::arche)
target_compile_options(high_temperature_rates PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME high_temperature_rates COMMAND high_temperature_rates
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# Charge of every Saha state, counted with the composition table: see saha_charge_balance.cc.
add_executable(saha_charge_balance saha_charge_balance.cc)
target_link_libraries(saha_charge_balance PRIVATE arche::arche)
target_compile_options(saha_charge_balance PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME saha_charge_balance COMMAND saha_charge_balance
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# Saha composition of cold gas, and the switch to the network where it is not found:
# see saha_low_temperature.cc.
add_executable(saha_low_temperature saha_low_temperature.cc)
target_link_libraries(saha_low_temperature PRIVATE arche::arche)
target_compile_options(saha_low_temperature PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME saha_low_temperature COMMAND saha_low_temperature
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# Reverses of the reactions that leave an excited H or D atom, in both full networks: see
# deuterium_entrance_states.cc.
add_executable(deuterium_entrance_states deuterium_entrance_states.cc)
target_link_libraries(deuterium_entrance_states PRIVATE arche::arche)
target_compile_options(deuterium_entrance_states PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME deuterium_entrance_states COMMAND deuterium_entrance_states
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

# Li2+ + e- -> Li+ + photon in both full networks: see li2p_recombination.cc.
add_executable(li2p_recombination li2p_recombination.cc)
target_link_libraries(li2p_recombination PRIVATE arche::arche)
target_compile_options(li2p_recombination PRIVATE ${ARCHE_CXX_CPU_FLAGS})
add_test(NAME li2p_recombination COMMAND li2p_recombination
         WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
