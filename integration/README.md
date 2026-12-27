# Using ARCHE as a library

This directory shows how to drive the ARCHE chemistry network from an **external
application** — without the bundled `*_collapse` / `*_chemistry` executables or
`run_collapse.sh`. You link **`libarche.a`** and include one stable header; no
Eigen or HDF5 headers appear in your own sources (the kernel's linear solver and
the HDF5 table loader are compiled inside the library and reached only through
opaque handles).

| Public header | Language | Entry points |
|---|---|---|
| `arche_api.h` | C++ (`namespace arche`) | RAII handles, `chem_full_step_*`, runtime `Model` dispatch. Errors via C++ exceptions. |
| `arche_capi.h` | C ABI (`extern "C"`) | Mirror C structs, `arche_*` functions, status codes + `arche_last_error()`. For C / Fortran / `ctypes`. |

The CMake target is `arche` (artefact `libarche.a`), exposed to consumers as the
namespaced alias **`arche::arche`**. Its usage requirements (include path,
transitive HDF5 link, Eigen) are `PUBLIC`, so linking the target is all you need.

## Contents

- [`cpp_minimal/`](cpp_minimal) — standalone CMake project, C++ via `arche_api.h`.
- [`c_minimal/`](c_minimal) — standalone CMake project, C via `arche_capi.h`.

Both `find_package(arche)` and link `arche::arche`; neither references Eigen or
HDF5 in its own build description.

## 1. Build and install ARCHE

From the repository root, build the library and install it to a prefix of your
choice (here a throwaway `_prefix` next to the build tree):

```bash
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
cmake --install build --prefix "$PWD/_prefix"
```

> **Build your consumer with the same compiler/toolchain as `libarche.a`.** The
> archive carries compiled object code, so it is not compiler-agnostic. If ARCHE
> was built with Intel oneAPI (`icpx`/`icx`), pass `-DCMAKE_CXX_COMPILER=icpx -DCMAKE_C_COMPILER=icx` when configuring
> the consumer too; otherwise a GNU `g++` link fails with undefined references to
> Intel runtime helpers (`__cpu_core_type`, `__detect_cpu_core_type`, …). Build
> ARCHE with GNU if you need GNU consumers.

This installs:

```
_prefix/
├─ include/arche/api/{arche_api.h, arche_capi.h}
│  └─ core/{state.h, species_index.h, species_catalog.h, fast_math.h}
└─ lib/
   ├─ libarche.a
   └─ cmake/arche/{archeConfig.cmake, archeConfigVersion.cmake, archeTargets.cmake}
```

Only the lightweight facade headers are installed — the closure reachable from
`api/arche_api.h` (`-> core/state.h -> core/species_index.h -> core/species_catalog.h`),
the standalone `api/arche_capi.h`, and `core/fast_math.h`, which both include. The
Eigen/HDF5-dependent kernel headers (`solve/chemistry.h`, `solve/integrator.h`,
`kinetics/topology.h`, …), and the internal `thermo/*.h` EOS headers are
intentionally **not** shipped. Use the facade thermodynamic query functions;
do not include internal EOS headers. This preserves the
"no Eigen/HDF5 in your own sources" contract for installed consumers.

Set `-DARCHE_INSTALL=OFF` to skip generating these rules.

## 2. Consume it

### A. `find_package` (against an installed ARCHE)

```cmake
cmake_minimum_required(VERSION 3.18)
project(my_app LANGUAGES CXX)

find_package(arche REQUIRED)            # brings Eigen3 and the HDF5 library along

add_executable(my_app my_app.cc)
target_link_libraries(my_app PRIVATE arche::arche)
```

Point the consumer at the install prefix with `CMAKE_PREFIX_PATH`:

```bash
cmake -B build -S . -DCMAKE_PREFIX_PATH=/path/to/_prefix
cmake --build build
```

> `archeConfig.cmake` re-runs `find_dependency(Eigen3)`, so Eigen must be
> discoverable on the consuming machine. The HDF5 library is recorded by
> absolute path, so the install is not relocatable across machines with
> different HDF5 layouts — re-install on the target machine if needed.

### B. `add_subdirectory` (vendored source, no install)

```cmake
add_subdirectory(path/to/arche arche-build)
target_link_libraries(my_app PRIVATE arche::arche)
```

### C. `FetchContent`

```cmake
include(FetchContent)
FetchContent_Declare(arche
    GIT_REPOSITORY https://github.com/astro-sim-lab/arche.git
    GIT_TAG        main)
FetchContent_MakeAvailable(arche)
target_link_libraries(my_app PRIVATE arche::arche)
```

For B and C you may want `-DARCHE_INSTALL=OFF` so the vendored copy does not add
its install rules to your project.

## 3. Build and run the examples here

After step 1 (install to `$PWD/_prefix`), from the repository root:

```bash
# C++ example
cmake -B integration/cpp_minimal/build -S integration/cpp_minimal \
      -DCMAKE_PREFIX_PATH="$PWD/_prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build integration/cpp_minimal/build
./integration/cpp_minimal/build/cpp_minimal data/primordial.h5

# C example
cmake -B integration/c_minimal/build -S integration/c_minimal \
      -DCMAKE_PREFIX_PATH="$PWD/_prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build integration/c_minimal/build
./integration/c_minimal/build/c_minimal data/primordial.h5
```

Each prints one `chem_full_step` result with `solver_failed=0`.

## Coupling to a fluid / hydro code

The intended use is: keep your own per-cell **species abundance array** plus
`nH`, temperature and internal energy, hand them to ARCHE each step, and read the
updated abundances and the net cooling/heating rate back out. Concretely, per
cell per step you

- **set inputs** on the cell: `nH` `[cm^-3]`, `T_K` `[K]`, `mu`, `gamma`, and the
  abundance vector `y[i] = n(species i) / nH` (dimensionless, relative to H),
  charge-neutral (a charged state is neutralised once and reported in
  `status.input_neutralized`, or rejected when strongly charged — see
  `docs/api_reference.md` §4);
  plus a `ChemShielding` (attenuated CR rate, continuum shielding column
  `cnt_column = rho*L`, optional LW/X-ray field) and a `ChemParams` (`T_rad`, and for metal `Z_metal`,
  `T_gr_K`);
- **get outputs** back: ARCHE updates `y`, `mu`, `gamma` in place and returns a
  `ChemFullRates` whose `Lambda_net` `[erg g^-1 s^-1]` is the net cooling for your
  energy equation (`de/dt = -Lambda_net` on the specific internal energy), along
  with the per-process cooling breakdown and the end state's opacities and
  continuum depth (`k_gas`, `k_gr`, `tau_cnt`).

**Which slot of `y[]` is which species, and what to initialise it to**, is
documented per model — including a name → index pattern so you never hard-code
literal indices — in [`docs/api_reference.md`](../docs/api_reference.md) (§3
species tables, §4 initialisation, §6 return values). The two index-free ways to
fill `y[]` are: named C++ enums from `core/species_index.h`, or a runtime name→index
map built from `model_species()` (works from C too).

## Minimal API shape

```cpp
#include "api/arche_api.h"   // one header is enough: it already pulls in the
                             // public species metadata (core/species_index.h:
                             // zero_metal::Sp index enums, abundance_ref::).
                             // Include "core/species_index.h" explicitly only if
                             // you prefer include-what-you-use hygiene.
using namespace arche;
namespace zm = zero_metal;

PrimTablePtr tbl  = load_prim_table_owned("data/primordial.h5");
PrimCellPtr  cell = prim_cell_create_owned();

ChemStateZM& s = prim_cell_state(*cell);
s.nH = 1.0e4; s.T_K = 200.0; s.mu = 1.22; s.gamma = 5.0 / 3.0;
s.y.fill(0.0);                     // zero first, then set what you know
s.y[zm::H]  = 1.0 - 1.0e-4;        // atomic H (~all of nH)
s.y[zm::e]  = 1.0e-4;              // electrons
s.y[zm::Hp] = 1.0e-4;             // H+  (balances e-)
s.y[zm::He] = abundance_ref::yHe;  // He, n(He)/nH

ChemParams    params; params.T_rad = 2.725;
ChemShielding shield; shield.zeta  = 1.0e-17;

ChemFullRates r = chem_full_step_prim(*cell, /*dt=*/1.0e8, params, shield, *tbl);
// r.Lambda_net → net cooling; s.y / s.mu / s.gamma now updated.
```

Indexing `y[]` by name (`zm::H`, `zm::Hp`, …) instead of by literal `0`/`3` keeps
the initialisation explicit and model-correct — the index order differs between
models. Swap `prim_*` for `metal_*` (and `ChemStateZM`/23 species + `zm::` for
`ChemStateMG`/95 + `metal_grain::`) for the metal+grain network, or use the
runtime `Model` / `Cell` / `Table` dispatch layer to pick the model at runtime.
The two compact networks have their own per-model entry points in the same shape:
`prim_minimal_*` (`ChemStatePrimMinimal`/15 + `zero_metal_minimal::`) loads
`primordial.h5`, and `metal_minimal_*` (`ChemStateMetalMinimal`/44 +
`metal_grain_minimal::`) loads `metal_grain.h5`. See
[`cpp_minimal/main.cc`](cpp_minimal/main.cc) and
[`c_minimal/main.c`](c_minimal/main.c) for the full, runnable versions.

## Name-based model selection (species metadata)

For a host that chooses the network by name and maps its own columns without
hard-coding the species count, the registry API selects a model by name and
exposes its species count and host-facing names. The handle owns its reaction
table; per-cell stepping is numerically identical to the per-model entries.
Registered names: `Nakauchi2019` (23 species), `Nakauchi2019_Minimal`
(compact 15 species), `Nakauchi2021` (95 species), `Nakauchi2021_Minimal`
(compact 44 species).

`arche_model_species()` returns the species names **in `y[]` order**, so a host
can build a name → index map once and address every column by species instead of
by literal index (recommended over the `y[0]`/`y[3]` form shown below — the order
is model-specific):

```c
/* C ABI (arche_capi.h) */
ArcheModelRuntime* m = arche_model_create("Nakauchi2019_Minimal",
                                          "data/primordial.h5");
int nsp = arche_model_n_species(m);            /* 15 */
const char* const* names = arche_model_species(m);  /* {"H","H2","e","H+",...} */

ArcheModelCell* c = arche_model_cell_create(m);
double* y = arche_model_cell_y(c);             /* length nsp */
for (int i = 0; i < nsp; ++i) y[i] = 0.0;
/* index by name (build a lookup from `names`); literal indices shown for brevity: */
y[0] = 1.0 - 1.0e-4; y[2] = 1.0e-4; y[3] = 1.0e-4; y[7] = 8.33e-2;  /* H, e, H+, He */
arche_model_cell_set_scalars(c, 1.0e4, 200.0, 1.22, 5.0/3.0);

/* arche_chem_*_init set the library defaults (NOT the same as = {0}:
 * E_X_eV defaults to 300, T_rad to NaN, ...). */
ArcheChemParams p;    arche_chem_params_init(&p);    p.T_rad = 2.725;
ArcheChemShielding s; arche_chem_shielding_init(&s); s.zeta = 1.0e-17;
ArcheChemFullRates r;
arche_model_step(m, c, 1.0e8, &p, &s, &r);

arche_model_cell_free(c);
arche_model_destroy(m);
```

The C++ equivalent (`arche_api.h`) is `model_create` / `model_n_species` /
`model_species` / `model_cell_create` / `model_cell_y` / `model_step`, with
`ModelRuntimePtr` / `ModelCellPtr` RAII wrappers. This layer is additive: the
per-model entries and the `Model`-enum dispatch above are unchanged.

### Reusing registry cells and mapping thermodynamics

One registry `ModelCell` may be pooled per thread. Before loading an unrelated
fluid/grid cell into that scratch object, call `model_cell_reset()` (C:
`arche_model_cell_reset()`). It clears the hidden reaction cache,
conservation-projection carry, step-size hint, and metal line-escape warm starts
while leaving
`y[]`, `nH`, `T_K`, `mu`, and `gamma` unchanged. Do not reset between
consecutive substeps of the same physical cell.

```cpp
ModelCellPtr scratch = model_cell_create_owned(*model);  // one per thread
for (FluidCell& fluid : local_cells) {
  model_cell_reset(*scratch);
  copy_into_arche(fluid, *scratch);
  ChemFullRates rates = model_step(*model, *scratch, dt, params, shielding);
  copy_from_arche(*scratch, rates, fluid);
}
```

The same registry layer provides read-only composition-to-EOS maps:

```cpp
double mu = model_mu_from_y(*scratch);                    // [m_p]
double gamma = model_gamma_from_y(*scratch, fluid.T_K);  // dimensionless
double T_K = model_T_from_e(*scratch, fluid.e_cgs);      // K; e in erg g^-1
double e_cgs = model_e_from_T(*scratch, fluid.T_K);      // erg g^-1
```

They do not modify stored cell values. `mu`, `gamma` and `e` use the same
internal EOS implementation and operation order as the chemistry kernel for
identical `y,T`; that implementation is private and is not an installed
extension API. `gamma` and `e` require a positive finite temperature and return
quiet NaN otherwise. `e` is the specific internal energy of the kernel's energy
equation, `e = k_B [1.5 S_atoms T + e_H2(T) y_H2] / [(1+4yHe)m_p]`, with
`e_H2(T)` [K] the internal energy of one H₂ molecule (rotation and vibration
included): the integral over `T` of the heat capacity whose `c_P/c_V` is
`gamma`. It is not `k_B T / ((gamma - 1) mu m_p)` where H₂ is rotationally or
vibrationally excited (0.81 times that at 200 K in fully molecular gas): convert
between your energy and `T` with `model_e_from_T` and `model_T_from_e`.
The energy inverse searches `[1, 10^12] K`, clamps finite out-of-range energies
to those endpoints and propagates a NaN energy. `e(T)` increases strictly over
the bracket (the rotational sums are continuous across `1000 K`), so the
returned root is unique. Secant iteration in log T finds it (log-space bisection
where the iteration does not converge). Measured round trips stay within
`8.8e-15` in relative temperature over the whole bracket.
The C query functions return quiet NaN for a NULL cell; the C reset function
treats NULL as a no-op.

### Hosts whose fields are `float` (or `double`) — `HostCell<Real>`

A host built with its own floating-point type `Real` passes a fluid cell's
values in that type through `HostCell<Real>` and `model_step` (C:
`ArcheHostCellF` / `ArcheHostCellD`, `arche_model_step_host_f` / `_d`) and
receives `y`, `mu`, `gamma` and the rates (`ChemFullRatesOf<Real>`; C
`ArcheChemFullRatesF` for `float`) in that type; the overload follows the type,
so the same code builds in `float` and in `double`. Next to `y` the host keeps
the element totals of each cell (`kNumElementTotals` values of `Real`, from
`model_element_totals` of the initial `y`):

```cpp
model_element_totals(*model, fluid.y, fluid.totals);      // once per fluid cell
// every step; the registry cell is used as above (reset before a reused
// scratch cell takes another fluid cell; the step does not reset it):
HostCell<Real> c{fluid.y, fluid.totals, fluid.nH, fluid.T, fluid.mu, fluid.gamma};
ChemFullRatesOf<Real> rates = model_step(*model, *scratch, c, dt, params, shielding);
if (!rates.solver_failed) { fluid.mu = c.mu; fluid.gamma = c.gamma; }
```

The kernel still computes in `double`. In `double` the step is the copy of the
values into the registry cell, `model_step` and the copy back: the results of
the calls above, bit for bit. In `float`, rounding `y` at every store would
make the element totals drift with the number of steps; the step moves `y` back
onto the cell's totals and onto zero net charge (`model_cell_set_y_float` /
`model_cell_get_y_float`, which a host may also call itself). The totals belong
to each cell, so the cells may differ in composition (a host that mixes gas
carries them with it). `dt`, `ChemParams` and `ChemShielding` stay `double`: a
`float` time step (Athena++ and AthenaK with single precision) converts exactly.
In `float`, an abundance whose change in one step is below about 1e-6 of itself
loses accuracy, and below about 3e-8 it stays at its stored value: a host whose
time step is much shorter than the chemical times calls the chemistry of such
cells less often, with the summed time step, or keeps `y` in `double`.
See [`docs/api_reference.md`](../docs/api_reference.md) §7.6 for the order of
the totals, the grains, the errors, what the restoration does not cover, and a
measurement.

## Linking by hand (non-CMake)

`libarche.a` already contains the compiled Eigen kernel; you only need the
installed include directory at compile time and the HDF5 C library (plus the C++
runtime) at link time:

```bash
# C++ consumer
g++ -std=c++17 -I _prefix/include/arche my_app.cc _prefix/lib/libarche.a -lhdf5 -o my_app

# C consumer (compile as C, link with g++ for the C++ runtime)
gcc -std=c11 -I _prefix/include/arche -c my_app.c -o my_app.o
g++ my_app.o _prefix/lib/libarche.a -lhdf5 -o my_app
```

## Runtime data

Both stepping APIs need a reaction-table HDF5 file, loaded at startup via
`load_prim_table` / `load_metal_table` (C++) or `arche_*_table_load` (C). The
prebuilt tables ship in `data/primordial.h5` and `data/metal_grain.h5`.

See also `docs/api_reference.md` (full API) and `docs/output_schema.md`.
