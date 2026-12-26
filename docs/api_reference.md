# API Reference — libarche public API

Public headers (installed under `include/arche/`):

| Header | Language | Entry points |
|---|---|---|
| `api/arche_api.h` | C++ (`namespace arche`) | RAII handles, `chem_full_step_*`, runtime `Model` / name-registry dispatch. Errors via C++ exceptions. |
| `api/arche_capi.h` | C ABI (`extern "C"`) | mirror C structs, `arche_*` functions, status codes + `arche_last_error()`. For C / Fortran / `ctypes`. |
| `core/state.h` | C++ | `ChemState`, `ChemParams`, `ChemShielding`, `ChemFullRates`, `phys::` constants. |
| `core/species_index.h`, `core/species_catalog.h` | C++ | species catalog, per-model `Sp` index enums, cosmic-abundance constants. |

> This is the reference for **driving the network from an external application**
> (e.g. coupling ARCHE to a hydro code). For build / link / `find_package`
> instructions see [`integration/README.md`](../integration/README.md). For the
> HDF5 output of the bundled collapse apps see
> [`docs/output_schema.md`](output_schema.md).

The library is linked as a single static archive `libarche.a` (CMake target
`arche::arche`). The Eigen linear solver and the HDF5 table loader are compiled
*inside* the library; your own sources include only the headers above and never
touch Eigen or HDF5.

---

## 1. The mental model

For a hydro/fluid coupling the loop is always the same:

1. **Once at startup** — load a reaction table (an HDF5 file) and create one
   reusable per-cell scratch object (the "cell") per thread.
2. **Per cell, per step** — copy the cell's gas state *into* ARCHE (density,
   temperature, the species abundance vector), call one stepping function, then
   copy the *updated* abundances and the returned cooling/heating rates back into
   your fluid fields.

ARCHE owns no global state: the table is read-only and shareable; the cell holds
the per-cell species vector plus an inter-step rate cache used by the
predictor–corrector solver.

### The abundance vector `y[]`

The chemical state is a single array `y[]` of **dimensionless abundances
relative to hydrogen**: `y[i] = n(species i) / nH`, where `nH` is the hydrogen
nucleus number density `[cm^-3]`. So `y[H] ≈ 1` for mostly-atomic gas, and a
trace ion sits at `y ≈ 10^-4`. Helium is `y[He] = n(He)/nH ≈ 0.083`. **Indices
into `y[]` are model-specific** (see §3); never assume a literal index — resolve
it from a name or a named enum (§4).

---

## 2. Models

ARCHE ships four networks. A model fixes the species set, the species *order*
in `y[]`, the reaction count, and which HDF5 table file it loads.

| Model | Registry name | C++ `Model` enum | `N_sp` | `N_react` | HDF5 file |
|---|---|---|---|---|---|
| Primordial (Nakauchi 2019) | `"Nakauchi2019"` | `Model::Prim` | 23 | 140 | `data/primordial.h5` |
| Primordial minimal | `"Nakauchi2019_Minimal"` | — | **15** | 33 | `data/primordial.h5` |
| Metal + grain (Nakauchi 2021) | `"Nakauchi2021"` | `Model::Metal` | 95 | 1200 | `data/metal_grain.h5` |
| Metal minimal | `"Nakauchi2021_Minimal"` | — | **44** | 113 | `data/metal_grain.h5` |

- **Nakauchi2019** — full primordial H/He/D/Li network (23 species).
- **Nakauchi2019_Minimal** — compact 15-species subset of the primordial
  network (H/D/Li chemistry + cosmic-ray ionization), for embedded use where the
  full network is too heavy. Loads the *same* `primordial.h5` and remaps it
  internally. He⁺ is tracked only under cosmic rays (no collisional He
  ionization), so without a CR field He⁺ stays ≈ 0.
- **Nakauchi2021** — metal + dust-grain network (95 species), adds C/O/Mg/Na/K
  chemistry, grain charge states, ice-mantle surface species, and the dust
  reservoirs of the grain evaporation (below).
- **Nakauchi2021_Minimal** — compact 44-species composed subset of the
  metal+grain network: the H/He/D core, a reduced C/O molecular network, Li, Mg,
  four grain charge states, five ice-mantle (physisorbed) species, and the dust
  reservoirs of the grain evaporation (C, O, Mg). The
  113 reactions split into 103 gas-phase (68 standard + 8 cosmic-ray + 27
  ion–grain charge transfer) and 10 grain-surface freeze-out. A first-class
  composed model — not a runtime mask — derived from the full network's keep-set;
  it loads the *same* `metal_grain.h5` (reusing its partition functions and Saha
  table) and its coupled Newton solves 45 unknowns (44 species and the
  temperature). It drops the species the reduced network omits (He⁺⁺, the
  higher C/O ions, Na, K, Gr²⁺).

**Grain evaporation (both metal models).** The metals locked in the dust are
species of the model (`C_s`, `O_s`, `Mg_s`; the full network also `Na_s`, `K_s`),
counted as their element by the conservation projection, and `Gr_v` is the
smallest grain volume reached so far relative to the volume at T → 0 (0 = not yet
set). Where it is not set, the first step sets it to the volume at the grain
temperature T_gr and releases nothing if T_gr < 0.975 T_pyr (T_pyr: the
vaporization temperature of pyroxene). At or above 0.975 T_pyr it sets it to the
volume at 0.975 T_pyr and releases from there: the grains and the locked metals
of the input are taken as those at the onset of the release. If the input is what
is left at T_gr, set `Gr_v` to `vol_gr(rho, T_gr) / vol_gr(rho, 0)` instead.
Each `chem_full_step` releases, from its input state, the fraction of the locked
metals that the grain volume lost since `Gr_v` (once the grain temperature
T_gr ≥ 0.975 T_pyr), at a constant rate over the interval, and removes the grain
species of every charge state in proportion to the volume, their net charge going
to the electrons (full network, while the metals are released: a net positive
charge to K⁺, as far as the neutral K reaches). The release is irreversible. The
caller sets the locked amounts initially (e.g. element abundance × (1 − gas
fraction)) and carries all these species like the others; see
`solve/grain_evaporation.h`.

The two minimal models are reachable from C++ via the `prim_minimal_*` /
`metal_minimal_*` entry points and from both C++ and C via the **name registry**
(§7.3). The fixed-enum C ABI (`arche_*_prim` / `arche_*_metal`) covers only the
23- and 95-species networks.

### Gas temperature and density

The four Nakauchi models describe the chemistry and thermal evolution of
collapsing star-forming gas. Use the published collapse tracks and the domains
of the processes that dominate the local thermal balance to assess a cell.

| Process | Models | Source or table temperature [K] | Other conditions |
|---|---|---:|---|
| H₂ line cooling, low density | All | H and He collisions 10–6,000, H₂ collisions 100–6,000, H⁺ and e⁻ collisions 10–10,000 | Glover & Abel (2008), Table 8; Glover (2015a), eqs. A1–A3 for H⁺ and e⁻ (e⁻ below 80.86 K from Glover & Abel 2008, Table 8) |
| H₂ line cooling, LTE | All | 100–10,000 | Glover (2015b), §4.1.2, eq. (30). Below 100 K the LTE coefficient uses its endpoint with Boltzmann suppression. |
| HD line cooling and partition function | All | LTE fit 10–10,000, partition table 2–6,000 | The default HD cooling density transition was calibrated over 100–1,000 K and 1–10⁸ cm⁻³. |
| CO line cooling | Metal | 10–2,000 | Omukai et al. (2010), Table 2. The implementation adds 3 K and 6 K points. |
| OH line cooling | Metal | 30–600 | Omukai et al. (2010), Table 3. Check this interval where OH contributes appreciably. |
| H₂O line cooling | Metal | 10–4,000 | Implementation tables with cold and warm branches joined at 100 K. |
| C I and O I fine-structure cooling, H collisions | Metal | C I 5–1,000, O I 30–1,000 | Abrahamsson et al. (2007), eq. (1) and Tables 2–4 |
| Composition-dependent continuum emission | Primordial | 500–20,000, H⁻ free-free 900–20,000 | Matsukoba et al. (2019), Appendix A.1, for the fitted terms. |
| LTE gas opacity | Metal by default, optional for primordial | 750–7,000 (Planck), 8,000–10⁶ (OPAL Rosseland) | The density axis is log₁₀[ρ/(T/10⁶ K)³] with ρ in g cm⁻³. Gas opacity is zero below the lower table edge of −5. |

The default primordial run (`run_collapse.sh` with `params/default.conf`,
ζ₀ = 0) starts at (100 K, 0.1 cm⁻³), passes through a few hundred K in the
H₂-cooling phase and reaches about 10⁴ K near 10²¹ cm⁻³, where the step takes
the Saha branch (above 10¹⁸ cm⁻³ at ζ₀ = 0). Nakauchi et al.
(2019), Fig. 1, shows the published track. The 6,000 K endpoint applies to
specific molecular terms. Use the continuum domains as the gas heats at high
density.

For metal-enriched gas, about 100–1,000 K is a guide for the line-cooling
regime. The published tracks start at (100 K, 1 cm⁻³). Grain thermionic
emission becomes important around (1,000 K, 10¹⁵ cm⁻³), and the hotter
high-density phase reaches about 2,000 K at densities of order 10¹⁶–10¹⁷
cm⁻³ as H₂ dissociation cools the gas. The density at that stage depends on
metallicity. See Nakauchi et al. (2021), §§2.2 and 3.1 and Figs. 1–2. The
600 K OH endpoint constrains the OH contribution.

The default kinetic network can switch to Saha equilibrium above 10¹⁸ cm⁻³,
subject to the non-thermal ionisation criterion. Individual coefficients may
be held at their endpoints, extrapolated, or set to zero outside their source
domains. General hot-plasma use at 10⁵–10⁸ K remains unvalidated for all four
models. The Minimal networks omit the forward H and He collisional ionisation
channels. The C step functions apply no physical temperature or density range
check. Check the return code for API errors and `solver_failed` for
integration failures.

---

## 3. Species tables

These tables are the authoritative answer to *"which slot of `y[]` is which
species, and what should I initialise it to?"* The **name** column is exactly
the string returned by `model_species()` / `arche_model_species()` (§4); the
**C++ enum** column is the named constant in `core/species_index.h` (except the
minimal models' `zero_metal_minimal::Sp` / `metal_grain_minimal::Sp`, which live
in the in-tree headers `models/primordial/minimal.h` /
`models/metal_grain/minimal.h` and are **not** part of the installed public set —
see §3.2, §3.4).

### 3.1 Nakauchi2019 — 23 species (`zero_metal::Sp`)

| idx | name | C++ enum | | idx | name | C++ enum |
|---:|---|---|---|---:|---|---|
| 0 | `H`    | `zero_metal::H`    | | 12 | `HD`    | `zero_metal::HD`   |
| 1 | `H2`   | `zero_metal::H2`   | | 13 | `D+`    | `zero_metal::Dp`   |
| 2 | `e`    | `zero_metal::e`    | | 14 | `HD+`   | `zero_metal::HDp`  |
| 3 | `H+`   | `zero_metal::Hp`   | | 15 | `D-`    | `zero_metal::Dm`   |
| 4 | `H2+`  | `zero_metal::H2p`  | | 16 | `Li`    | `zero_metal::Li`   |
| 5 | `H3+`  | `zero_metal::H3p`  | | 17 | `LiH`   | `zero_metal::LiH`  |
| 6 | `H-`   | `zero_metal::Hm`   | | 18 | `Li+`   | `zero_metal::Lip`  |
| 7 | `He`   | `zero_metal::He`   | | 19 | `Li-`   | `zero_metal::Lim`  |
| 8 | `He+`  | `zero_metal::Hep`  | | 20 | `LiH+`  | `zero_metal::LiHp` |
| 9 | `He++` | `zero_metal::Hepp` | | 21 | `Li++`  | `zero_metal::Lipp` |
| 10 | `HeH+`| `zero_metal::HeHp` | | 22 | `Li+++` | `zero_metal::Lippp`|
| 11 | `D`   | `zero_metal::D`    | |    |         |                    |

### 3.2 Nakauchi2019_Minimal — 15 species (`zero_metal_minimal::Sp`)

| idx | name | C++ enum | | idx | name | C++ enum |
|---:|---|---|---|---:|---|---|
| 0 | `H`   | `zero_metal_minimal::H`   | | 8  | `He+` | `zero_metal_minimal::Hep` |
| 1 | `H2`  | `zero_metal_minimal::H2`  | | 9  | `D`   | `zero_metal_minimal::D`   |
| 2 | `e`   | `zero_metal_minimal::e`   | | 10 | `HD`  | `zero_metal_minimal::HD`  |
| 3 | `H+`  | `zero_metal_minimal::Hp`  | | 11 | `D+`  | `zero_metal_minimal::Dp`  |
| 4 | `H2+` | `zero_metal_minimal::H2p` | | 12 | `Li`  | `zero_metal_minimal::Li`  |
| 5 | `H3+` | `zero_metal_minimal::H3p` | | 13 | `LiH` | `zero_metal_minimal::LiH` |
| 6 | `H-`  | `zero_metal_minimal::Hm`  | | 14 | `Li+` | `zero_metal_minimal::Lip` |
| 7 | `He`  | `zero_metal_minimal::He`  | |    |       |                           |

Note the first 9 slots (0–8, through `He+`) match Nakauchi2019, but slot 9 onward
differs (the minimal set drops He++, HeH+, HD+, D-, Li-, LiH+, Li++, Li+++). This
is exactly why you must not reuse one model's literal indices for another —
resolve by name (§4).

The `zero_metal_minimal::Sp` enum above is defined in the in-tree header
`models/primordial/minimal.h` (used by the bundled apps), **not** in the
installed public header `core/species_index.h`. An installed external consumer
therefore resolves the minimal model's columns by name through the registry
(§4 Pattern B, §7.3) rather than by this enum.

### 3.3 Nakauchi2021 — 95 species (`metal_grain::Sp`)

Slots 0–15 are the H/He/D core (same order as Nakauchi2019's 0–15). The C++
enum is `metal_grain::<Name>` (e.g. `metal_grain::CO`).

| idx range | family | names (in order) |
|---|---|---|
| 0–15 | H/He/D core | `H` `H2` `e` `H+` `H2+` `H3+` `H-` `He` `He+` `He++` `HeH+` `D` `HD` `D+` `HD+` `D-` |
| 16–28 | carbon | `C` `C2` `CH` `CH2` `CH3` `CH4` `C+` `C2+` `CH+` `CH2+` `CH3+` `CH4+` `CH5+` |
| 29–38 | oxygen (neutral) | `O` `O2` `OH` `CO` `H2O` `HCO` `O2H` `CO2` `H2CO` `H2O2` |
| 39–49 | oxygen (ions) | `O+` `O2+` `OH+` `CO+` `H2O+` `HCO+` `O2H+` `H3O+` `H2CO+` `HOCO+` `H2COH+` |
| 50–56 | lithium | `Li` `LiH` `Li+` `Li-` `LiH+` `Li++` `Li+++` |
| 57–62 | K / Na / Mg | `K` `K+` `Na` `Na+` `Mg` `Mg+` |
| 63–67 | grain charge | `Gr` `Gr+` `Gr2+` `Gr-` `Gr2-` |
| 68–88 | grain-surface / ice | `H_p` `H_c` `H2_p` `D_p` `D_c` `HD_p` `O_p` `O2_p` `OH_p` `CO_p` `CO2_p` `H2O_p` `HO2_p` `H2O2_p` `HCO_p` `H2CO_p` `C_p` `CH_p` `CH2_p` `CH3_p` `CH4_p` |
| 89–94 | dust reservoirs | `C_s` `O_s` `Mg_s` `Na_s` `K_s` `Gr_v` |

(`_p` = physisorbed on grain, `_c` = chemisorbed, `_s` = locked in the refractory
dust; the gas-phase parent is named without the suffix. `Gr_v` is the
grain-volume tracer of the evaporation, §2.)

### 3.4 Nakauchi2021_Minimal — 44 species (`metal_grain_minimal::Sp`)

Slots 0–11 are the H/He/D core (same order, and same first-9 layout, as the other
networks). The C++ enum is `metal_grain_minimal::<Name>` (e.g.
`metal_grain_minimal::CO`); the five ice-mantle slots use a `_p` suffix in the
enum (`O_p`, `OH_p`, `CO_p`, `H2O_p`, `C_p`) but the host-facing `name` column is
`O(gr)` … `C(gr)`.

| idx range | family | names (in order) |
|---|---|---|
| 0–11 | H/He/D core | `H` `H2` `e` `H+` `H2+` `H3+` `H-` `He` `He+` `D` `HD` `D+` |
| 12–26 | carbon + oxygen | `C` `CH` `CH2` `C+` `O` `O2` `OH` `CO` `H2O` `HCO` `O+` `OH+` `H2O+` `HCO+` `H3O+` |
| 27–30 | Li / Mg | `Li` `Li+` `Mg` `Mg+` |
| 31–34 | grain charge | `Gr` `Gr+` `Gr-` `Gr2-` |
| 35–39 | ice mantle (physisorbed) | `O(gr)` `OH(gr)` `CO(gr)` `H2O(gr)` `C(gr)` |
| 40–43 | dust reservoirs | `C_s` `O_s` `Mg_s` `Gr_v` |

Like the primordial minimal set, the order is model-specific — do **not** reuse
the 95-species `metal_grain::Sp` indices here; resolve by name (§4) or via the
`metal_grain_minimal::Sp` enum. That enum lives in the in-tree header
`models/metal_grain/minimal.h` (used by the bundled apps), **not** in the
installed public `core/species_index.h`; an installed external consumer resolves
this model's columns by name through the registry (§4 Pattern B, §7.3).

---

## 4. Initialising `y[]` without hard-coded indices

Hard-coding `y[7] = 0.083` is fragile: the index 7 means `He` in
Nakauchi2019/Minimal but the *order is model-specific*, and a comment is the only
thing tying the number to the species. ARCHE gives you two index-free ways to set
the vector explicitly.

### Pattern A — named C++ enums (compile-time, recommended for C++)

`api/arche_api.h` already pulls in `core/species_index.h` (via `core/state.h`),
so the one facade include is enough to index `y[]` by name — no second include
is needed:

```cpp
#include "api/arche_api.h"   // brings in zero_metal::Sp, abundance_ref:: too
using namespace arche;
namespace zm = zero_metal;

ChemStateZM& s = prim_cell_state(*cell);
s.y.fill(0.0);
s.y[zm::H]  = 1.0 - 1.0e-4;         // atomic hydrogen, ~all of nH
s.y[zm::e]  = 1.0e-4;               // electrons
s.y[zm::Hp] = 1.0e-4;              // H+  (charge balances e-)
s.y[zm::He] = abundance_ref::yHe;  // helium, n(He)/nH
s.y[zm::D]  = abundance_ref::yD;   // deuterium
s.y[zm::Li] = abundance_ref::yLi;  // lithium
```

The enum for each model lives in its namespace: `zero_metal::`,
`zero_metal_minimal::`, `metal_grain::`, `metal_grain_minimal::` (table §3).

### Pattern B — name → index map at runtime (C and C++)

The name-registry API reports each model's species names *in `y[]` order*, so the
host builds its own column map without knowing `N_sp` at compile time. This is the
right pattern when the model is chosen from a config file, or for a C / Fortran
host.

```c
/* C — arche_capi.h */
ArcheModelRuntime* m = arche_model_create("Nakauchi2019", "data/primordial.h5");
int nsp = arche_model_n_species(m);                 /* 23 */
const char* const* names = arche_model_species(m);  /* {"H","H2","e","H+",...} */

/* Build name -> index once, then use it for every cell. */
int iH = -1, ie = -1, iHp = -1, iHe = -1;
for (int i = 0; i < nsp; ++i) {
    if      (!strcmp(names[i], "H"))  iH  = i;
    else if (!strcmp(names[i], "e"))  ie  = i;
    else if (!strcmp(names[i], "H+")) iHp = i;
    else if (!strcmp(names[i], "He")) iHe = i;
}

ArcheModelCell* c = arche_model_cell_create(m);
double* y = arche_model_cell_y(c);                  /* length nsp */
for (int i = 0; i < nsp; ++i) y[i] = 0.0;
y[iH]  = 1.0 - 1.0e-4;
y[ie]  = 1.0e-4;
y[iHp] = 1.0e-4;
y[iHe] = 8.33e-2;
arche_model_cell_set_scalars(c, /*nH=*/1.0e4, /*T_K=*/200.0, 1.22, 5.0/3.0);
```

Use whichever name strings your host needs; the catalog labels are listed in §3
and `arche_model_species()` returns them verbatim. `arche_model_registry_name(i)`
/ `arche_model_count()` enumerate the registered model names.

### Recommended initial values

For pristine (un-ionized, mostly atomic) gas, the conventional starting point is:

| species | initial `y` | meaning |
|---|---|---|
| `H`  | `1 − x_e` | atomic H carries (almost) all of nH |
| `e`  | `x_e` | free electron fraction (e.g. `1e-4`) |
| `H+` | `x_e` | matches `e` so net charge ≈ 0 |
| `He` | `abundance_ref::yHe` = `8.33e-2` | helium relative to H |
| `D`  | `abundance_ref::yD` = `2.58e-5` | deuterium |
| `Li` | `abundance_ref::yLi` = `4.65e-10` | lithium |
| all others | `0` | molecules/ions build up during the step |

For the metal network also seed `C`, `O`, `Mg`, `Na`, `K` from
`abundance_ref::yC`, `yO`, `yMg`, `yNa`, `yK` (scaled by your metallicity), and
set `params.Z_metal`. Constants live in `core/species_index.h`
(`arche::abundance_ref::`); the app layer's `arche::abundance::get_*_set(preset)`
exposes named presets (`solar`, `alpha-enhanced`).

> **Always zero the whole vector first** (`fill(0.0)` / a loop), then set the
> species you know. ARCHE does not assume a default composition — an
> uninitialised `y[]` slot is read as a real abundance.

Element and charge conservation is **enforced on all four shipped networks**.
After each internal backward-Euler step `solve/conservation.h` projects `y` onto
the affine set that restores the element totals the step was handed and drives
the net charge to zero. A step whose projection would move any abundance by more
than its error weight (`atol + rtol*|y_i|`) is rejected and retried with a smaller
step, so an accepted step is never silently repaired.

| Network | Tracked rows | Rows |
|---|---:|---|
| `Nakauchi2019` | 5 | H / He / D / Li + charge |
| `Nakauchi2019_Minimal` | 5 | H / He / D / Li + charge |
| `Nakauchi2021_Minimal` | 9 | the above + C / O / Mg + grain number + charge (the compact network carries no K or Na) |
| `Nakauchi2021` | 11 | the above + K / Na + grain number + charge |

Read the count back from the table you actually loaded rather than trusting this
table — `prim_table_n_invariants(*tbl)` and its three siblings (§7.1) report how
many rows that handle is **configured** with. A table built through a path that
dropped the rows returns `0` here; every internal step is then rejected
(`SolveFailure::invariants_unavailable`) and the call fails.

⚠ The configured count is not the count enforced on a given step. Weights are
the species' own abundances, so a row whose carriers are all zero drops out of
that step's solve — correctly, since it owes nothing — while the step still
reports `conservation_projected = true`.

The metals locked in the dust (`C_s`, `O_s`, `Mg_s`, `Na_s`, `K_s`) are species
of `y[]` and count toward their elements, so the metal networks conserve the
**gas + dust** total of each element, including over the grain evaporation that
releases those metals inside the call (`solve/grain_evaporation.h`).

Over a collapse run the element totals stay at their initial values to rounding.
The collapse tests (`tests/collapse/check_runs.py`) require that every step is
projected and that the net charge stays ≤ 1e-14 of the charge carried
(`charge_imbal`).

Pass a charge-neutral state (e.g. `y[e] ≈ y[H+] + y[He+] + …`). Over any fluid
cell a plasma can hold a net charge of only (λ_D / L)² of its electrons, with
λ_D = 6.90 cm (T/K)^½ (n_e/cm⁻³)^−½ the Debye length, so a charged input is a
numerical defect of the caller's state, not physics. The projection that
neutralises it shifts every species by at most 1e-2 of itself
(`conservation::kMaxRelShift`), except for the absolute exception described below.
A species of charge q moves by q times the
electrons' share, and multiply charged species count even when they are absent, so
it neutralises a net charge up to (1e-2 / max|q|) · Σ qᵢ² yᵢ: 3.33e-3 of it for
`Nakauchi2019` (Li³⁺) and 1e-2 for `Nakauchi2019_Minimal`. A move of at most
1e-16 per H nucleus (`conservation::kMaxAbsShift`, two decades under the default
`atol`) is applied even where it exceeds 1e-2 of the species: the relative bound means
nothing for a species far below `atol`, whose residuals of 1e-30..1e-22 would
otherwise make every repair exceed it. A species of at most 1e-16 that the repair
would make negative is set to zero. `chem_full_step` treats a charged input in five
ways:

- Neutralisable, and neutralising it would move no abundance by more than its
  error weight, nor by more than 1e-2 of itself: the input is integrated as given,
  and the steps' own projections remove the imbalance.
- Neutralisable within the error weights, but by more than 1e-2 of a species, e.g. an
  excess of 1e-17 electrons without ions: the input is projected before the first
  internal step, and `input_neutralized` stays `false`.
- Neutralisable, with a larger repair: the input is projected once onto zero net
  charge (element totals kept) before the first internal step.
  `status.input_neutralized` (C: `input_neutralized`) is then `true`.
- Not neutralisable, but |net charge| ≤ `atol`: the net charge is moved onto the
  electrons (`y[e] += Σ qᵢ yᵢ`), which carry no element. Where they are too few (an
  excess of H⁻ or of negative grains), the input is projected with `atol` in place of
  the 1e-16. The change is at most `atol`, inside every error weight, and
  `input_neutralized` stays `false`.
- Otherwise: `std::invalid_argument` (C: `ARCHE_ERR_INVALID_ARGUMENT`), and the
  cell is not modified.

`status.input_charge_imbalance` reports the input's |Σ qᵢ yᵢ| / Σ |qᵢ| yᵢ in every
case. For example, at `nH` = 1e10 cm⁻³ and T = 750 K a net charge of 1e-6 per H
(y(e⁻) = 2e-4, imbalance 2.5e-3) is neutralised on all four models, while a state
without electrons is rejected. The neutralisation changes ionisation states without
accounting for their ionisation energy; its energy error is at most the shifted
abundance times the ionisation potential, e.g. 1.4e-4 of 1.5 kT at 750 K for this
example, so treat a frequent `input_neutralized` as a defect to fix in the caller.
Element totals are not repaired either: the projection targets
the totals *the step was handed*, not any absolute reference, so it preserves a
composition that was wrong on entry.

---

## 5. Inputs you set each step

### `ChemState<N_sp>` — the per-cell gas state (you fill `y[]` + scalars)

```cpp
template<int N_sp>
struct ChemState {
    std::array<double, N_sp> y{};  // abundances n(i)/nH  (dimensionless)
    double nH    = 0.0;            // H nucleus number density [cm^-3]
    double T_K   = 0.0;            // gas temperature [K]
    double mu    = 1.0;            // mean molecular weight [m_p]
    double gamma = 5.0/3.0;        // adiabatic index
};
```

Aliases: `ChemStateZM` (`N_sp=23`), `ChemStateMG` (`N_sp=95`),
`ChemStatePrimMinimal` (`N_sp=15`), `ChemStateMetalMinimal` (`N_sp=44`). Access it
via `prim_cell_state(cell)` / `metal_cell_state(cell)` /
`prim_minimal_cell_state(cell)` / `metal_minimal_cell_state(cell)` (C++), or
`arche_*_cell_set_state` / `arche_model_cell_y` + `…_set_scalars` (C).

`mu` and `gamma` are **updated by the kernel** (see §6) — pass your current
values in and read the new ones out.

### `ChemParams` — read-only environment (one per thread)

| field | unit | meaning |
|---|---|---|
| `zeta` | s⁻¹ | CR ionization rate. **Ignored by `chem_full_step` — it is overwritten by `shield.zeta`.** |
| `T_rad` | K | radiation (CMB) temperature, e.g. `2.725·(1+z)`. Must be finite > 0. |
| `T_gr_K` | K | grain-temperature warm-start seed (metal only); the *solved* value comes back in `ChemFullRates::T_gr_K`. |
| `Z_metal` | Z⊙ | metallicity (metal only): the factor on the solar abundances per H nucleus, for the metals and the dust alike; the per-gram grain opacity is converted with m_H,const / m_H (docs/parameters.md, Mass per H nucleus). |
| `rtol`, `atol`, `rtol_T` | — | error-control weights of the integrator: `atol + rtol·|y_i|` per abundance (per H nucleus, the same `atol` for every species) and `rtol_T·T`; defaults `1e-4`, `1e-14`, `1e-4`. |
| `internal_max_steps` | — | attempted internal steps per call (accepted + rejected); default `100000`. |
| `internal_max_step` | s | upper bound on the internal step width; default `+inf` (no bound). |
| `saha_nonthermal_tol`, `use_saha`, `saha_threshold_nH` | — | the Saha regime above `saha_threshold_nH` (default `1e18`), with non-thermal ionisation only where it moves `y_e` at the Saha state by at most `saha_nonthermal_tol` (default `1e-3`). |
| `J_H2`, `J_H2O`, `J_tot`, `H`, `H2`, `He` | — | filled by the kernel; leave 0. |
| `mass_per_h` | — | mass per H nucleus m_H (ρ = n_H m_H): `MassPerH::Constant` (default, `(1 + 4·8.33e-2) m_p`, bit-identical to earlier versions) or `MassPerH::Composition` (`m_p Σ_i A_i y_i` of the input `y`, `A_i` the nucleons of species i; computed once per call). It sets the per-mass quantities `e`, `Λ`, `Γ`, `mu` of the step. Another value: `std::invalid_argument`. See `docs/parameters.md` (Mass per H nucleus). |
| `mass_factor_per_h_nucleus` | — | m_H / m_p of the call: filled by the kernel from `mass_per_h` and `y`; leave it. |
| `integrator` | — | time discretisation of the network steps: `Integrator::BackwardEuler` (default; backward Euler with the step doubling below) or `Integrator::BackwardEulerBDF2`. With `BackwardEulerBDF2` a call starts with backward Euler; when backward Euler has made three attempts, at least one accepted, without finishing `dt`, the rest of the call is variable-step BDF of order 1–2 from backward Euler's last accepted step (local error from the difference of the solution and the predictor, with `rtol` and `rtol_T` times 0.1; the radiative term at the step's end state; the same projection after each step). A BDF step whose second-order base has an abundance below `-atol`, or that ends across `T_rad`, is taken first order. The Saha regime, two failed BDF solves in a row and (with `ARCHE_XRAY`) a non-zero `zeta_X` leave the call, or its rest, to backward Euler. Before its first accepted step, backward Euler with `BackwardEulerBDF2` shortens an attempt that its local error refused a second time in a row by a further factor of 10 (it needs only one accepted step before the hand-over). A call that backward Euler finishes in three attempts without two such refusals in a row gives the same result with either. Another value: `std::invalid_argument`. An option for calls that need many steps (e.g. a fluid step that moved T by a few per cent); not a replacement (see `docs/parameters.md`; the method: [numerics, §5.1.1](numerics/05_optional_integrators.md)). |
| `grain_balance` | — | `GrainBalance::EmitterField` (default) or `GrainBalance::TgasField` (the default before): the energy balance that sets the grain temperature (`cooling/cooling_grain.h`). `TgasField` has the grains also absorb a radiation field at the gas temperature, κ T_gas⁴ (1 − e^−τ), and leaves every product bit-identical to earlier versions; since the grain cooling of the gas `Lambda_gr` is the whole grain emission, that absorbed heat is also removed from the gas although no term of the model supplies it. `EmitterField` makes the field from what emits, the gas at T_gas and the grains at T_gr, diluted by 1 − β (β the continuum escape fraction); within the grey single-field approximation `Lambda_gr` is then exactly the heat the gas gives the grains. The `Lambda_gr` expression is the same for both. Read only by models with grains (`Nakauchi2021`, `Nakauchi2021_Minimal`), in every evaluation of either `integrator`. Any other value, the enumerator `Omukai2005` included (disabled as a choice), makes `chem_full_step` throw `std::invalid_argument` for those models. Balances, energy bookkeeping and limits: `docs/parameters.md`, **Grain energy balance**. C ABI: `ArcheChemParams::grain_balance` (`ARCHE_GRAIN_BALANCE_*`). |
| `photo_reverse_field` | — | `PhotoReverseField::Mix` (default) or `PhotoReverseField::Tgas` (the default before): the radiation field in the detailed-balance reverse of the photon-emitting reactions (`kinetics/photo_reverse_field.h`, `models/rate_kernel.h`). `Tgas` gives (1 − e^−τ) k_f(T_gas) K(T_gas) and leaves every coefficient bit-identical to earlier versions; `Mix` gives (1 − e^−τ) [w_gas k_f(T_gas) K(T_gas) + w_gr R_gr], R_gr = k_f(T_gr) K(T_gr) capped by k_f(T_gas) K(T_gas) when T_gr < T_gas, w_gr = κ_gr / (κ_gas + κ_gr) (the source function of `GrainBalance::EmitterField`, with the dilution 1 − e^−τ instead of 1 − β), and changes no other coefficient; it equals `Tgas` bit for bit where T_gr = T_gas. Read only by `Nakauchi2021` and `Nakauchi2021_Minimal`, in every rate evaluation of either `integrator`; a value outside the enumeration makes `chem_full_step` throw `std::invalid_argument` for models with grains. `docs/parameters.md`, **Photon reverse field**. C ABI: `ArcheChemParams::photo_reverse_field` (`ARCHE_PHOTO_REVERSE_FIELD_*`). |
| `h2heat_ncr` | — | `H2HeatNcr::Cascade` (default), `Omukai2000` (the default before), `Lique2015`, `Lique2015Extrap` or `Lique2015L20`: the critical density n_cr in the heating fraction f = 1 / (1 + n_cr/nH) of the H₂ formation energy below nH = 1e13 cm⁻³ (`cooling/h2_formation_heating.h`). `Omukai2000` is Omukai 2000 eq. 23 and leaves every product bit-identical to earlier versions; `Lique2015` replaces its H-collision term with the v = 2 de-excitation rate coefficients of Lique 2015 (supplementary data, all final states, rotational-LTE average over the initial j); `Lique2015Extrap` and `Lique2015L20` are sensitivity options. The four single-step choices keep the radiative model of Hollenbach & McKee 1979 (one step from v = 2); `Cascade` instead solves a 15-level vibrational cascade at run time, per formation channel (`cooling/h2_formation_cascade.h`, sub-options in `h2heat_cascade`). Lique 2015 has no data below 100 K, and between 277 K and 1673 K `Lique2015` gives less heating than `Omukai2000`. Read by every model, in every evaluation of either `integrator`. A value outside the enumeration (only reachable by a cast) makes `chem_full_step` throw `std::invalid_argument`. Formulas, tables and limits: `docs/parameters.md`, **H2 formation heating**. C ABI: `ArcheChemParams::h2heat_ncr` (`ARCHE_H2HEAT_NCR_*`). |
| `h2heat_cascade` | — | `H2HeatCascade{}`: sub-options of `h2heat_ncr = Cascade` (`split`, `grain`, `highv`, `rot`, `xrot`, `grain_weights`, `lowt`; defaults nascent, silicate, copy_v3, lte, cooling, (0.5, 0, 0.5) used only with `grain = Mix`, fix). Read only under `Cascade`; there, a value outside an enumeration or weights that are negative, non-finite or do not sum to 1 within 1e-12 (for `Mix`) make `chem_full_step` throw `std::invalid_argument`. Definitions: `docs/parameters.md`, **H2 formation heating** (vibrational cascade). Not in the C ABI: a C host with `h2heat_ncr = ARCHE_H2HEAT_NCR_CASCADE` gets these defaults. |
| `water_chain_rate22` | — | `false` (default) keeps the coefficients of reactions 348, 377, 410 (H₂ + O⁺, OH⁺, H₂O⁺) and every coefficient bit-identical to earlier versions; `true` uses the UMIST RATE22 values (1.35e-9, 1.27e-9 (T/300)^0.18, 9.70e-10 cm³ s⁻¹, applied at every temperature), with the detailed-balance reverses following (`models/metal_grain/reaction_metal.h`). Read only by `Nakauchi2021` and `Nakauchi2021_Minimal`; every other model ignores it. `docs/parameters.md`, **Water-chain ion reactions**. Not in the C ABI: a C host gets `false`. |
| `fs_coef` | — | `FsCollisionCoef{}`: the collision coefficients of the O I and C I fine-structure cooling (`cooling/fs_collision_coef.h`, `cooling/cooling_molecular.h`). Fields `oi_h` (`OiHCoef::Abrahamsson2007` default, `Lique2018`, `Lique2018Lamda`, `Vieira2017`), `ci_h` (`CiHCoef::Abrahamsson2007` default, `Yan2023`), `h2` (`FsH2Coef::Rule` default, `Quantum`), `electron` (`FsElectronCoef::Proton` default, `Quantum`), `he` (`FsHe::Off` default, `On`). The defaults leave every product bit-identical to earlier versions; `he = On` uses `y[He]`. Read only by models with metal line cooling (`Nakauchi2021`, `Nakauchi2021_Minimal`), in every evaluation of either `integrator`; a value outside an enumeration (only reachable by a cast) makes `chem_full_step` throw `std::invalid_argument` for those models. Sources, tables and limits: `docs/parameters.md`, **O I and C I fine-structure collision coefficients**. Not in the C ABI: a C host gets the defaults. |
| `solver` | — | chemistry integrator `ChemSolver`: `backward_euler_adaptive` (default; error-controlled backward Euler), `backward_euler_one_step_checked` (one backward-Euler step per call without an error estimate, redone with `backward_euler_adaptive` when a check of the call's change fails; primordial models without grains), `per_species_substep` (per-species first-order backward-difference sub-steps of Anninos et al. 1997, no error estimate; not for grain models or J_LW21 > 0), `rosenbrock_rodas3` (RODAS3 with embedded error control on (y, e); the LW channels as first-order sinks in its rate form, outside the chemistry heat; not for grain models). C API: `ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE` = 0, `ARCHE_SOLVER_PER_SPECIES_SUBSTEP` = 2, `ARCHE_SOLVER_ROSENBROCK_RODAS3` = 3, `ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED` = 4. Another value: `std::invalid_argument`. See `docs/parameters.md` (`PRIM_SOLVER`) and, for the methods, [numerics, Chapter 5](numerics/05_optional_integrators.md). |
| `check_dlog_y`, `check_dlog_T`, `check_T_min`, `check_dlog_T_cold`, `check_dlog_y_HD` | dex, dex, K, dex, dex | `backward_euler_one_step_checked`: fall back to `backward_euler_adaptive` when y(H₂), y(e) or y(HD) changed by more than `check_dlog_y` (default `0.05`; `check_dlog_y` acts on y(H₂) and y(e) only; y(HD) is held to `check_dlog_y_HD` alone, default `0.025`, also when it is larger than `check_dlog_y`) or T by more than `check_dlog_T` (default `0.005`) over the call where max(T at the start, T at the end of the call) ≥ `check_T_min` (default `1000` K; `0` = at every T), and by more than `check_dlog_T_cold` (default `0.02`) below it; an end T that is not finite and positive always falls back; the four bounds finite and > 0, `check_T_min` finite and ≥ 0, else `std::invalid_argument`. `check_dlog_T_cold = 1e30` removes the T bound below `check_T_min`. In `ArcheChemParams` after `substep_max_n_nuclei` (offsets 192–224 on 64-bit ABIs). `ArcheChemFullRates::check_fallbacks` and `check_fallbacks_failed` (appended after `last_failure_run_h`, offsets 368 and 372) carry `SolveStatus::check_fallbacks` and `check_fallbacks_failed`. The other `SolveStatus` fields of a call that fell back are those of the redo alone (bit for bit as `backward_euler_adaptive`): the attempts and Newton iterations of the discarded one step are not counted, so they understate the work of such a call, whose wall time includes them. **ABI note:** both structs grew on 64-bit ABIs (`ArcheChemParams` from 176 to 248 bytes: to 232 with `solver` and the seven `double`s, to 248 with `cont_emission`, `cont_escape`, `lw_cross_shield` and `photo_reverse_levels`; offsets below; `ArcheChemFullRates` from 368 to 376 bytes with the two counters); a C / Fortran / `ctypes` host built against the older header allocates less than `arche_chem_params_init` and the step functions write, so it must be rebuilt against this header. The sizes and offsets are asserted in `tests/api/api_capi.c`. |
| `substep_eps`, `substep_max_n_nuclei` | —, cm⁻³ | `per_species_substep`: sub-step factor ε (default `0.05`) and the ρ/m_p above which the call uses `backward_euler_adaptive` (default `1e14`; ρ with the mass per H nucleus that `mass_per_h` sets). |
| `cont_emission` | — | gas continuum emission and depth `ContEmission`: `model_default` (default: `abundances_tau` for the models without grains, `lte_table` for the grain models), `abundances_tau` (thin emissivities of Matsukoba et al. 2019 at the cell's abundances, and the depth τ_cont = (κ_P κ_R)^½ × column from the Planck and Rosseland means at the cell's abundances, `cooling/gas_opacity.h`, for the continuum escape, the H₂/HD line attenuation and the photo reverses, set to 0 where its upper bound (κ_P κ_A)^½ × column is below 10⁻⁵ and weighted smoothly up to 10⁻⁴; `ChemFullRates::k_gas` = (κ_P κ_R)^½ at the end state, `tau_cnt` the depth used, so `tau_cnt` = `k_gas` × column only where the bound is ≥ 10⁻⁴), `abundances` (the emission alone; depth from the table) or `lte_table` (the table for both). **Default change**: until `abundances_tau` the default was `lte_table` for every model; for the models without grains it changes the results ([physics §6.1.7](physics/06_cooling_heating.md)), and `lte_table` gives the earlier ones bit for bit. `abundances_tau` on a grain model selects the [gas and grey-dust mixture](physics/06_cooling_heating.md#627-gas-continuum-with-grey-dust), with the supplied `cnt_column` for both cooling and photo reverses. It requires the default grain balance and photo-reverse field. `abundances` on a grain model and unknown values throw `std::invalid_argument`. `int` at offset 232 of `ArcheChemParams`. |
| `cont_escape` | — | continuum escape fraction `ContEscape`: `model_default` (`smooth` for the grain-free models and the abundance-based grain mixture, `step` for the grain models with `lte_table`), `smooth` (1/[(1 + τ)(1 + τ/10)], Hirano & Yoshida 2013 eq. 6) or `step` (1 for τ ≤ 1, τ⁻² above). **Default change**: earlier versions used `step` for every model; for the models without grains the default now changes the results where τ_cont passes through 1 (docs/physics chapter 6, §6.1.2), and `step` gives the earlier ones. `smooth` with the grain LTE table, or another value: `std::invalid_argument`. `int` at offset 236 of `ArcheChemParams`. The metal collapse app reads `METAL_CONT_ESCAPE`. |
| `lw_cross_shield` | — | Lyman-Werner cross-shielding `LwCrossShield`: `wg11` (default; k_H₂ × f_HI(N_H), k_HD × f_HI(N_H) f_H₂(N_H₂), the factors of Wolcott-Green & Haiman 2011 eq. 12, Table 1, applied as in their eqs. 11 and 13 on ARCHE's self-shielding (WG19 for H₂), with `ChemShielding::Nc_H` the H I column) or `none` (self-shielding only, the rates before the field). No effect for J_LW21 = 0. Another value: `std::invalid_argument`. In the C ABI as `int` at offset 240, after `cont_escape`; with `cont_emission`, `cont_escape`, `photo_reverse_levels` and `hd_cooling` it grows the struct from 232 to 256 bytes on 64-bit ABIs, and every host built against an earlier header must be rebuilt (with the shorter struct `arche_chem_params_init` writes past it, and a step reads these fields from the bytes after it). **Default change:** a host with J_LW21 > 0 and non-zero `Nc_H` or `Nc_H2` gets lower H₂ and HD photodissociation rates than before; `none` restores them. |
| `photo_reverse_levels` | — | entrance levels of the photon reverse of case-B recombination `PhotoReverseLevels`: `populations` (default; the reverse of H⁺ + e → H + γ × W = b₂[4s f₂ₛ + (4/3)(1 − s) f₂ₚ] + f₃ b₃ + f₄ b₄ + (f₅ + f₍>5₎) b₅ with bₙ the H(n) departures of the local excitation solve and fₙ = αₙ/α_B; with `PhotoReverseField::Mix` the grain term with bₙ against LTE at T_gr; [physics §3.1.2](physics/03_primordial_network.md)) or `lte` (the coefficients before the field, bit for bit). Every model. Another value: `std::invalid_argument`. In the C ABI as `int` at offset 244, after `lw_cross_shield` (the struct is 256 bytes on 64-bit ABIs); a host that fills the struct without `arche_chem_params_init` and leaves it 0 gets `lte`. **Default change:** the photoionization reverse of H⁺ + e is lower than before when the excited levels are below LTE (W < 1); `lte` restores it. |
| `hd_cooling` | — | HD line cooling coefficient `HdCooling`: `ncr` (default; L_HD = L_LTE [1 + (n_cr/n_H)^0.55]^(−1/0.55), n_cr = L_LTE/L_low, L_LTE of Coppola, Lodi & Tennyson 2011 eq. 7, L_low of Lipovka et al. 2005 eq. 5 above 181.87 K and of Galli & Palla 1998 eq. A.8 below; at most L_LTE) or `lipovka2005` (Lipovka et al. 2005 eq. 4 at every T, the coefficient before the field). Read by every model. Another value: `std::invalid_argument`. In the C ABI as `int` at offset 248, followed by `dplus_h2_rate` (the struct is 256 bytes on 64-bit ABIs); a host that fills the struct without `arche_chem_params_init` and leaves it 0 gets `lipovka2005`. **Default change:** earlier versions used `lipovka2005`, which exceeds the LTE value below 100 K. With `ncr` HD cools less there; the two are close at 100–10³ K, where the exponent is fitted (docs/physics chapter 6, §6.1.4). |
| `dplus_h2_rate` | cm³ s⁻¹ | Rate coefficient of D⁺ + H₂ → H⁺ + HD, network row 57 `DplusH2Rate`: `ga08` (default; Glover & Abel 2008 No. 39, (0.417 + 0.846 log₁₀T − 0.137 log₁₀²T) × 10⁻⁹ cm³ s⁻¹), `constant` (1.6e-9 at every T), `langevin` (2.1e-9) or `faure2024` (1.5e-9). The default fit extrapolates beyond the 30–600 K source range from above 600 K through 10,000 K. Above 10,000 K it is held at 1.609 × 10⁻⁹ cm³ s⁻¹, 0.77 times the Langevin rate of `langevin` (2.1 × 10⁻⁹ cm³ s⁻¹). The value is continuous at the hold and the slope jumps to zero. The rate is floored at zero. Read by every network that has the row (primordial full and Minimal, metal_grain full and Minimal). The reverse HD + H⁺ → D⁺ + H₂ follows from detailed balance with the chosen forward rate in every network. Another value: `std::invalid_argument`. In the C ABI as `int` at offset 252, in the 4 bytes of tail padding after `hd_cooling` (the struct stays 256 bytes and no offset moves); a host that fills the struct without `arche_chem_params_init` gets 0 (`ga08`, the default) only if its memory was zeroed; uninitialised padding is undefined (any value, and an invalid one gives `ARCHE_ERR_INVALID_ARGUMENT`); rebuild hosts against this header and set the field explicitly. **Default change:** above 10⁴ K, where earlier versions evaluated the polynomial, which falls and turns negative above 4.31 × 10⁶ K, `ga08` is now held. At and below 10⁴ K, and for the other choices, the expression is unchanged. Sources: [physics §3.2.9](physics/03_primordial_network.md). |

The C mirror `ArcheChemParams` carries the same fields (`use_saha` as `int`,
1 = true; `mass_per_h` as `int`, `ARCHE_MASS_PER_H_CONSTANT` = 0 or
`ARCHE_MASS_PER_H_COMPOSITION` = 1, another value gives
`ARCHE_ERR_INVALID_ARGUMENT`; `integrator` as `int`,
`ARCHE_INTEGRATOR_BACKWARD_EULER` = 0 or `ARCHE_INTEGRATOR_BE_BDF2` = 1, likewise;
`grain_balance` as `int`, `ARCHE_GRAIN_BALANCE_TGAS_FIELD` = 0 or
`ARCHE_GRAIN_BALANCE_EMITTER_FIELD` = 2;
`photo_reverse_field` as `int`, `ARCHE_PHOTO_REVERSE_FIELD_TGAS` = 0 or
`ARCHE_PHOTO_REVERSE_FIELD_MIX` = 1; `h2heat_ncr` as `int`,
`ARCHE_H2HEAT_NCR_OMUKAI2000` = 0, `ARCHE_H2HEAT_NCR_LIQUE2015` = 1,
`ARCHE_H2HEAT_NCR_LIQUE2015_EXTRAP` = 2, `ARCHE_H2HEAT_NCR_LIQUE2015_L20` = 3 or
`ARCHE_H2HEAT_NCR_CASCADE` = 4; for these three another value gives
`ARCHE_ERR_INVALID_ARGUMENT` for every model, the primordial ones included;
`solver` as `int`, `ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE` = 0,
`ARCHE_SOLVER_PER_SPECIES_SUBSTEP` = 2, `ARCHE_SOLVER_ROSENBROCK_RODAS3` = 3,
`ARCHE_SOLVER_BACKWARD_EULER_ONE_STEP_CHECKED` = 4; `substep_eps`, `substep_max_n_nuclei`,
`check_dlog_y`, `check_dlog_T` (`double`, dex), `check_T_min` (`double`, K),
`check_dlog_T_cold`, `check_dlog_y_HD` (`double`, dex); `cont_emission` (`int`,
`ARCHE_CONT_EMISSION_LTE_TABLE` = 0, `ARCHE_CONT_EMISSION_ABUNDANCES` = 1,
`ARCHE_CONT_EMISSION_MODEL_DEFAULT` = 2, the value `arche_chem_params_init` writes,
`ARCHE_CONT_EMISSION_ABUNDANCES_TAU` = 3; a host that fills the struct itself and leaves 0
gets `LTE_TABLE`, the earlier default; a host that stores the integer and may be read by
a library from before the change has to store `LTE_TABLE` or `ABUNDANCES`, since 2 and 3
are invalid there) and
`cont_escape` (`int`, `ARCHE_CONT_ESCAPE_STEP` = 0, `ARCHE_CONT_ESCAPE_SMOOTH` = 1,
`ARCHE_CONT_ESCAPE_MODEL_DEFAULT` = 2, the value `arche_chem_params_init` writes; a host
that fills the struct itself and leaves 0 gets `STEP`, the earlier default; a host that
checks `cont_escape <= 1` itself has to accept 2; a host that stores the integer, e.g.
in a restart or parameter file, and may be read by a library from before the change
has to store `STEP` or `SMOOTH`, since 2 is invalid there) `lw_cross_shield` (`int`, `ARCHE_LW_CROSS_SHIELD_NONE` = 0, `ARCHE_LW_CROSS_SHIELD_WG11` = 1, default WG11), `photo_reverse_levels` (`int`, `ARCHE_PHOTO_REVERSE_LEVELS_LTE` = 0, `ARCHE_PHOTO_REVERSE_LEVELS_POPULATIONS` = 1, default POPULATIONS),
`hd_cooling` (`int`, `ARCHE_HD_COOLING_LIPOVKA2005` = 0, `ARCHE_HD_COOLING_NCR` = 1, the value
`arche_chem_params_init` writes; a host that fills the struct itself and leaves 0 gets
`LIPOVKA2005`, the earlier coefficient) and `dplus_h2_rate` (`int`,
`ARCHE_DPLUS_H2_RATE_GA08` = 0, `_CONSTANT` = 1, `_LANGEVIN` = 2, `_FAURE2024` = 3, the
value `arche_chem_params_init` writes is `GA08`, and a zeroed struct gives it too; from
uninitialised padding the value is undefined);
for these another value gives `ARCHE_ERR_INVALID_ARGUMENT`; no
`mass_factor_per_h_nucleus`, `h2heat_cascade`, `water_chain_rate22` or `fs_coef`:
the C facade passes their defaults);
`arche_chem_params_init()` sets the defaults above.  A step through the C ABI
is bit-identical to the C++ step with the same `ChemParams` values
(`tests/api/api_capi_model_choices.cc` checks the defaults, `EmitterField`,
`Mix`, `Cascade`, and the defaults before, `TgasField`, `Tgas`, `Omukai2000`).  The fields after `saha_nonthermal_tol` were added in 2.1.0 (the struct of 2.0.1 has 152 bytes on the
64-bit ABIs): `mass_per_h` (offset 152), `integrator` (156, in what was the tail
padding of `mass_per_h`), `grain_balance`, `photo_reverse_field` and
`h2heat_ncr` (160, 164, 168), `solver` (172), `substep_eps` and
`substep_max_n_nuclei` (176, 184), `check_dlog_y`, `check_dlog_T`, `check_T_min`,
`check_dlog_T_cold`, `check_dlog_y_HD` (192–224), `cont_emission` and
`cont_escape` (232, 236), `lw_cross_shield` (240), `photo_reverse_levels` (244), `hd_cooling` (248) and `dplus_h2_rate` (252, in what was the tail padding).  The struct is 256 bytes; no 2.0.1 offset moves.  A host compiled against the 2.0.1
header must be rebuilt; it does not fail visibly otherwise:
`arche_chem_params_init()` writes 104 bytes past the host's struct, and a step
reads `mass_per_h`, `integrator` and the later fields from the bytes past it, so
the step fails with `ARCHE_ERR_INVALID_ARGUMENT` or silently takes another
choice.  The CMake package version file (`SameMajorVersion`) still reports such a
library as compatible with a 2.0.1 request.
`tests/api/api_capi.c` checks the struct size and the offsets of
`saha_nonthermal_tol`, `mass_per_h`, `integrator`, the three choices, `solver`,
`substep_eps`, the five check bounds, `cont_emission`, `cont_escape`, `lw_cross_shield`, `photo_reverse_levels`, `hd_cooling` and `dplus_h2_rate`.

### `ChemShielding` — pre-computed shielding / radiation environment

You fill this every call; it carries no state.

| field | unit | meaning |
|---|---|---|
| `zeta` | s⁻¹ | Effective ionization rate, including already attenuated CR and any radionuclide contributions. `chem_full_step` uses this sum directly. |
| `Nc_H`, `Nc_H2`, `Nc_HD` | cm⁻² | one-sided column densities, from the cell to the edge of the region the radiation crosses, for line self-shielding and the H₂ / HD line escape fractions, taken as given (optically-thin limit: 0; the collapse applications pass y n_H min(λ_J/2, 3 v_D t_eff), [physics, Chapter 6 §6.1.2](physics/06_cooling_heating.md#612-column-densities-and-continuum-depth)). `Nc_H` is the H I (atomic H) column; with `ChemParams::lw_cross_shield = wg11` (default) `Nc_H` and `Nc_H2` also shield the LW photodissociation of H₂ and HD. |
| `cnt_column` | g cm⁻² | one-sided column mass `ρ·L_shield` of the continuum (the collapse applications: L_shield = λ_J/2); `0` = optically thin (see below). |
| `J_LW21` | 10⁻²¹ erg s⁻¹ cm⁻² Hz⁻¹ sr⁻¹ | Lyman–Werner intensity at 12.4 eV; drives H₂/HD photodissociation + H⁻ photodetachment. `0` = off (default). |
| `lw_spectrum`, `lw_Tbb_K` | —, K | Spectrum at the atomic H bound-bound transitions. The C++ API accepts Flat (default), PowerLaw and Blackbody. For Blackbody, supply the same temperature (1000–10⁷ K) used for the H⁻ factor. The C API uses Flat. |
| `Hm_photodetach` | — | H⁻ photodetachment rate relative to a spectrum flat in J_ν from 0.74 to 13.6 eV at the same `J_LW21` (`k_H⁻ = 1.1e-10 J_LW21 Hm_photodetach` s⁻¹). `1` = flat (default). `arche::hminus_photodetach_factor` (`kinetics/lw_spectrum.h`) gives it for J_ν ∝ ν⁻¹ and a black body ([physics, Chapter 7 §7.1.1](physics/07_external_irradiation.md#711-lymanwerner-photodissociation-and-photodetachment)). C ABI: `ArcheChemShielding::Hm_photodetach` (`double`, last field; `arche_chem_shielding_init()` sets 1). |
| `zeta_X`, `E_X_eV` | s⁻¹, eV | X-ray HI ionization rate (pre-attenuated) and representative photon energy (`ARCHE_XRAY` builds only; `0` = off). |
| `Nc_CO`, `Nc_OH`, `Nc_H2O`, `Nc_CII`, `Nc_CI`, `Nc_OI` | cm⁻² | one-sided metal-line column densities (metal only; 0 otherwise), taken as given by the line optical depths ([physics, Chapter 6 §6.1.2](physics/06_cooling_heating.md#612-column-densities-and-continuum-depth)). Earlier versions halved them in the line optical depths (release notes, 2.1.0). |

The continuum optical depth is not an input. `chem_full_step` derives it at every
state it evaluates from the opacity of that state and the column you pass, over a local
shielding length `L_shield` (Jeans length, Sobolev length, …):

```cpp
shield.cnt_column = rho * L_shield;
// inside chem_full_step, at each evaluated state (T, and T_gr for the grain models):
//   tau_cnt = (k_gas(T) + k_gr(T_gr)) * cnt_column,  esc_cnt = tau_cnt > 1 ? 1/tau_cnt^2 : 1
//   (models without grains under abundances_tau: tau_cnt = w * k_gas * cnt_column, w the
//    thin-band weight of the bound tau_A = sqrt(kappa_P kappa_A) * cnt_column: 0 for
//    tau_A <= 1e-5, 1 for tau_A >= 1e-4; esc_cnt from cont_escape)
```

For the grain models the grain temperature and `tau_cnt` are solved together. A depth
built from a previous step's opacity lags the state by one step and can drive a
period-2 oscillation of the grain temperature, which is why the depth is not an input.

---

## 6. What ARCHE returns

### Updated in place (read these back into your fluid fields)

| object | fields the kernel writes |
|---|---|
| `cell` state | `y[]` (new abundances), `mu`, `gamma` |
| `cell` history | rate cache, conservation carry, step-size hint and (metal) escape-probability state — keep it between steps of the same cell; `model_cell_reset` before reusing the cell for another one |
| `ChemFullRates::T_gr_K` | solved grain temperature (metal only); feed it back as next step's `params.T_gr_K` |

### `ChemFullRates` — full cooling/heating breakdown (return of `chem_full_step_*`)

All rates are **specific powers in `erg g⁻¹ s⁻¹`**, averaged over the requested
interval (the accepted internal steps, weighted by their widths). Metal-only fields are
0 for the primordial networks.

```cpp
struct ChemFullRates {
    // aggregate
    double Lambda_net;   // net cooling = Lambda_line + Lambda_cnt + Lambda_chem − Gamma_CR (− Gamma_X)
    double Lambda_line;  // total line cooling
    double Lambda_cnt;   // total continuum cooling (grain + gas)
    double Lambda_chem;  // chemistry (endothermic-reaction) cooling
    double Gamma_CR;     // cosmic-ray ionization heating
    double Gamma_X;      // X-ray heating (ARCHE_XRAY only)
    // per-line (all networks)
    double Lambda_H2, Lambda_HD, Lambda_Lya;
    // per-line (metal only)
    double Lambda_CO, Lambda_OH, Lambda_H2O, Lambda_CII, Lambda_CI, Lambda_OI;
    double Lambda_gr;    // grain continuum cooling
    double Lambda_gas;   // gas continuum cooling (opacity table; docs/physics/06_cooling_heating.md §6.2.5)
    // end state of the interval
    double k_gas;        // gas mean opacity [cm^2/g]: Planck mean ≤ 7000 K, OPAL Rosseland mean ≥ 8000 K (§6.2.5); abundances_tau: (kappa_P kappa_R)^1/2 at the end state
    double k_gr;         // grain opacity per gram of gas [cm^2/g]  (metal only)
    double tau_cnt;      // continuum optical depth used (from shield.cnt_column); abundances_tau: 0 where its bound is below 1e-5
    double esc_cnt;      // continuum escape fraction
    double T_gr_K;       // solved grain temperature [K]  (metal only)
    SolveStatus status;  // internal steps, Newton iterations, failure reason
    bool   solver_failed;// true → step rolled back; state unchanged
    bool   conservation_projected;  // true → every accepted step was projected
                         // onto the element/charge invariants (§4).
};
```

**Sign / energy-equation convention.** `Lambda_net` is the *net cooling* rate
(positive cools). Apply it to the **specific internal energy** `e` `[erg/g]`:

```
de/dt |_chem = − Lambda_net          // e = k_B·T / ((γ−1)·μ·m_p)
```

i.e. add `−Lambda_net·dt` to `e` alongside your adiabatic / compression terms,
then recompute `T` from the returned `mu`, `gamma`. (The bundled collapse driver
does exactly this in `update_thermodynamics`.) The kernel integrates its own
temperature inside the interval but returns `T_K` at its input value: `e − dt·Lambda_net`
is the energy of its end state, so your EOS inversion recovers that temperature.

**On solver failure** `solver_failed == true`: the cell state is left rolled back
(unchanged) and the rates are not meaningful. The kernel has already shortened its
internal steps under its own error control before giving up (`status.reason` says
why). The outcome can still depend on `dt`: `no_progress` stops once refused
attempts shorten the step below `8ε·dt`, a floor that grows with `dt`, so a call that
fails can succeed over a shorter `dt`. Retrying the interval in shorter calls is
therefore a valid recovery.

`status.reason` (C: `failure_reason`) is the outcome of the call and
`status.last_failure` (C: `last_failure`) the cause of the last rejected internal
attempt, which is also set on a successful call that rejected some attempts. The C
API names the numeric values `ARCHE_SOLVE_*` (`api/arche_capi.h`):

| code | `SolveFailure` | meaning |
|---:|---|---|
| 0 | `none` | success |
| 1 | `max_iterations` | Newton iteration limit |
| 2 | `stagnation` | not produced by this version |
| 3 | `nonfinite` | NaN/Inf in a residual or update |
| 4 | `singular_jacobian` | Newton matrix not factorisable |
| 5 | `line_search` | damping found no acceptable step |
| 6 | `temperature_bracket` | no bracket for the temperature root |
| 7 | `temperature_iterations` | temperature root iteration limit |
| 8 | `projection_rejected` | conservation projection declined or exceeded the error weights (§4) |
| 9 | `invariants_unavailable` | the table carries no invariant rows |
| 10 | `output_rejected` | local error above tolerance, or the end state failed validation |
| 11 | `thermal_rejected` | not produced by this version |
| 12 | `interval_budget` | `internal_max_steps` exhausted |
| 13 | `no_progress` | a rejection for a cause other than the local error shortened the step below the interval's resolution `8ε·dt` (ε = 2.2e-16), the step can no longer advance the time, or `dt <= 0` |

The error control may take the step below `8ε·dt`: a stiff start can need its
first steps many decades below `dt` (e.g. ~1e-11 s at n_H = 1e19 cm⁻³ and
4000 K). A rejection for any other cause — a failed solve, a refused projection,
a non-finite error estimate — that shortens the step below `8ε·dt` ends the
call. A cause that does not shrink with the step width — a defect of the state
rather than of the step — therefore ends the call after at most log₄(1/(8ε)) ≈ 25
shortenings, and `last_failure` is the cause of the narrowest refused attempt.
`status.last_failure_run` counts the attempts rejected for it in a row since the
last accepted step, and `status.last_failure_run_h` [s] is the width of the first
of them; `status.rejections_by_reason[k]` counts the rejected attempts of the
call by code `k`. With `Integrator::BackwardEulerBDF2`, `status.bdf_handovers` (0 or 1)
says whether the call was handed over to BDF, `status.bdf_steps` counts its accepted
BDF steps (`status.bdf_order1_steps` of them first order), and `status.bdf_returns`
(0 or 1) whether its rest went back to backward Euler; these four are not in the C
`ArcheSolveStatus`. A run that starts at a width independent of `dt` and reaches
`8ε·dt` points at the input state. Example (a charged input with the entry
neutralisation of §4 switched off): every model rejects every width from about
2.9e-3 s down for `dt` = 10, 1e3 and 1e5 s, in 24–30 attempts, with
`last_failure = projection_rejected`. The C fields have the same names
(`ARCHE_SOLVE_COUNT` entries in `rejections_by_reason`).

---

## 7. Functions

Three interchangeable layers select the model differently but step through the
same kernel (numerically identical). The C ABI in `arche_capi.h` mirrors each
with `ArcheChem*` POD structs and `int` status codes (`ARCHE_OK` /
`ARCHE_ERR_*`, message via `arche_last_error()`).

### 7.1 Per-model, model fixed at compile time

```cpp
// Tables (load once, share across threads):
PrimTablePtr         tbl   = load_prim_table_owned("data/primordial.h5");
PrimMinimalTablePtr  tblm  = load_minimal_table_owned("data/primordial.h5");
MetalTablePtr        tblM  = load_metal_table_owned("data/metal_grain.h5");
MetalMinimalTablePtr tblMm = load_metal_minimal_table_owned("data/metal_grain.h5");

// Cells (one per thread):
PrimCellPtr         cell   = prim_cell_create_owned();
PrimMinimalCellPtr  cellm  = prim_minimal_cell_create_owned();
MetalCellPtr        cellM  = metal_cell_create_owned();
MetalMinimalCellPtr cellMm = metal_minimal_cell_create_owned();

// Invariant rows the conservation projection will enforce for each table
// (0 = none; see §4). Read from the handle, not from the factory:
int n   = prim_table_n_invariants(*tbl);           // 5
int nm  = prim_minimal_table_n_invariants(*tblm);  // 5
int nM  = metal_table_n_invariants(*tblM);         // 10
int nMm = metal_minimal_table_n_invariants(*tblMm);// 8

ChemStateZM&           s   = prim_cell_state(*cell);
ChemStatePrimMinimal&  sm  = prim_minimal_cell_state(*cellm);
ChemStateMG&           sM  = metal_cell_state(*cellM);
ChemStateMetalMinimal& sMm = metal_minimal_cell_state(*cellMm);

ChemFullRates r  = chem_full_step_prim          (*cell,   dt, params, shield, *tbl);
ChemFullRates m  = chem_full_step_prim_minimal  (*cellm,  dt, params, shield, *tblm);
ChemFullRates M  = chem_full_step_metal         (*cellM,  dt, params, shield, *tblM);
ChemFullRates Mm = chem_full_step_metal_minimal (*cellMm, dt, params, shield, *tblMm);
```

C ABI (Prim/Metal only): `arche_prim_table_load` / `arche_prim_cell_create` /
`arche_prim_cell_set_state` / `arche_chem_full_step_prim` (+ `_metal`).

### 7.2 Runtime `Model`-enum dispatch (length-erased)

Pick `Model::Prim` or `Model::Metal` at runtime; `y` is exposed as a pointer of
length `cell_n_sp()`.

```cpp
TablePtr tbl  = load_table_owned(Model::Prim, "data/primordial.h5");
CellPtr  cell = cell_create_owned(Model::Prim);
double*  y    = cell_y(*cell);                 // length cell_n_sp(*cell)
cell_nH(*cell) = 1e4; cell_T_K(*cell) = 200; /* … */
ChemFullRates r = chem_full_step(*cell, dt, params, shield, *tbl);
```

C ABI: `arche_table_load` / `arche_cell_create` / `arche_cell_y` /
`arche_cell_set_scalars` / `arche_chem_full_step`.

### 7.3 Name registry (species metadata; includes the minimal model)

Choose by name, read the species count and names, map your columns (§4), step.
This is the only runtime (name-erased) path that exposes the minimal models
(`Nakauchi2019_Minimal`, `Nakauchi2021_Minimal`).

```cpp
ModelRuntimePtr m = model_create_owned("Nakauchi2019_Minimal", "data/primordial.h5");
int n = model_n_species(*m);                   // 15
const char* const* names = model_species(*m);  // y-order names
ModelCellPtr c = model_cell_create_owned(*m);
double* y = model_cell_y(*c);                  // length n
model_cell_nH(*c) = 1e4; model_cell_T_K(*c) = 200; /* mu, gamma … */
ChemFullRates r = model_step(*m, *c, dt, params, shield);
```

C ABI: `arche_model_create` / `arche_model_n_species` / `arche_model_species` /
`arche_model_cell_create` / `arche_model_cell_y` / `arche_model_cell_set_scalars`
/ `arche_model_step`.

### 7.4 Registry cell reset and read-only thermodynamic maps

The name-registry layer additionally exposes these C++ functions:

```cpp
void model_cell_reset(ModelCell& c) noexcept;
double model_mass_per_h(const ModelCell& c, MassPerH m = MassPerH::Constant) noexcept;
double model_mu_from_y(const ModelCell& c, MassPerH m = MassPerH::Constant) noexcept;
double model_gamma_from_y(const ModelCell& c, double T_K,
                          MassPerH m = MassPerH::Constant) noexcept;
double model_T_from_e(const ModelCell& c, double e_cgs,
                      MassPerH m = MassPerH::Constant) noexcept;
double model_e_from_T(const ModelCell& c, double T_K,
                      MassPerH m = MassPerH::Constant) noexcept;
```

The C ABI mirrors them:

```c
void arche_model_cell_reset(ArcheModelCell* cell);
double arche_model_mu_from_y(const ArcheModelCell* cell);
double arche_model_gamma_from_y(const ArcheModelCell* cell, double T_K);
double arche_model_T_from_e(const ArcheModelCell* cell, double e_cgs);
double arche_model_e_from_T(const ArcheModelCell* cell, double T_K);
/* with a choice of the mass per H nucleus (ARCHE_MASS_PER_H_*) */
double arche_model_mass_per_h(const ArcheModelCell* cell, int mass_per_h);
double arche_model_mu_from_y_mass_per_h(const ArcheModelCell* cell, int mass_per_h);
double arche_model_gamma_from_y_mass_per_h(const ArcheModelCell* cell, double T_K,
                                           int mass_per_h);
double arche_model_T_from_e_mass_per_h(const ArcheModelCell* cell, double e_cgs,
                                       int mass_per_h);
double arche_model_e_from_T_mass_per_h(const ArcheModelCell* cell, double T_K,
                                       int mass_per_h);
```

`m` (`mass_per_h`) is the mass per H nucleus of `ChemParams::mass_per_h`; pass
the value your steps use, so that `e`, `mu` and `rho = n_H m_H` are those of the
kernel.  Without it (or with `Constant`) the maps are those of earlier versions.
`model_mass_per_h()` returns m_H / m_p: `1 + 4·8.33e-2` for `Constant`, and
`Σ_i A_i y_i` of the cell's `y` for `Composition`, so a host converts
`n_H = rho / (m_p · model_mass_per_h(c, m))`, from the `y` it passes to the
step, before the step.  `y` is per H nucleus: a `y` whose H nuclei sum to
1 + ε gives an m_H high by about ε.  With `Composition`, a cell whose
`Σ_i A_i y_i` is not finite and positive (every `y` zero, a NaN or a negative
`y`; the step rejects it) gives quiet NaN from all five maps.  The C functions
also return quiet NaN when `cell` is NULL or `mass_per_h` is not an
`ARCHE_MASS_PER_H_*` value (the message is then in `arche_last_error()`).

`model_cell_reset()` clears only hidden integration history: the reaction-rate
cache `var`, the conservation-projection remainder `cons_carry`, the step-size
hint `step_hint`, and, for the two `Nakauchi2021*` models, the persisted
line-cooling `EscapeState` warm-start arrays. It does not change `y[]`, `nH`,
`T_K`, stored `mu`, or stored `gamma`.

`step_hint` is the internal step size that the error control proposed at the end
of the cell's previous call. The next call starts with it, rather than with the
whole interval, when `nH`, `T_K`, `zeta`, `J_LW21` and `cnt_column` have each
changed by at most 10% since that call. The hint sets only where the error
control starts: every accepted step still meets `rtol` / `atol` / `rtol_T`. A
stale hint from another physical cell therefore costs only extra or rejected
steps; it does not change the accuracy contract.
Reset a thread-local scratch cell when assigning it to a different physical
cell. Do not reset between consecutive steps of the same physical cell: that
would discard the intended conservation remainder and solver warm starts.

`model_cell_matches(m, c)` (C: `arche_model_cell_matches`, 1 or 0) tells
whether `c` was created from a runtime of the same model as `m`. `model_step`
throws for a cell of another model; a host loop over `model_n_species(m)`
values of `model_cell_y(c)` is valid only for a matching cell, and the calls of
§7.6 check it before they read or write `y`.

The four thermo functions are read-only and do not write their results back to
the cell. `mu` is dimensionless in proton-mass units, `gamma` is dimensionless,
`T_K` is in K, and `e_cgs` is in erg g⁻¹. They evaluate the same
internal `thermo` EOS implementation that the kernel uses for the same `y` and
`T`, including its species-summation order and its `c_H2()` and `e_H2()`
evaluations. The
`thermo` headers and implementation are private library details: external code
uses only this facade (or the C ABI below) and must not include them. This
guarantee concerns identical inputs; a completed step may subsequently alter
`y[]` through the conservation projection or the operator-split photo channels.

`model_gamma_from_y()` and `model_e_from_T()` require a positive, finite
`T_K`. They return quiet NaN for `T_K <= 0`, NaN, and either infinity. Positive
finite inputs retain the kernel EOS summation order and bit identity described
above.

`model_e_from_T()` returns the specific internal energy of the kernel's energy
equation,

```text
e(T) = k_B [1.5 S_atoms(y) T + e_H2(T) y_H2]
       / m_H,   m_H = (1 + 4 yHe) m_p (Constant) or m_p Σ_i A_i y_i (Composition)
```

with `e_H2(T)` [K] the internal energy of one H₂ molecule divided by k_B:
`1.5 T`, plus the rotational energy of the para/ortho (1:3) mixture with each
spin species measured from its lowest level (para K = 0, ortho K = 1), plus
the vibrational energy `6100 K / (exp(6100 K / T) − 1)` ([physics, Chapter 2
§2.1.3](physics/02_thermodynamics.md)). `e(T)` is the integral from `T = 0` of
the heat capacity at constant volume `k_B [1.5 S_atoms + c_H2(T) y_H2] / m_H`,
whose `c_P / c_V` is `model_gamma_from_y()`, so `de/dT` at fixed `y` is that
heat capacity.  It is not `k_B T / ((gamma − 1) mu m_p)`: the two agree only
where `c_H2` does not depend on `T` (atomic gas, and molecular gas below about
50 K); for fully molecular gas at 200 K `e` is 0.81 times that expression.  A
host that keeps a specific internal energy for ARCHE converts with
`model_e_from_T()` and `model_T_from_e()`.  **Change:** earlier versions used
`e(T) = k_B T [1.5 S_atoms(y) + c_H2(T) y_H2] / m_H`, which is
`k_B T / ((gamma − 1) mu m_p)`; `model_T_from_e()` of the same energy now
returns a higher temperature where H₂ is excited.

`model_T_from_e()` inverts `e(T)` by secant iteration in `log(T)` inside
`[1, 10¹²] K`, stopping when a step
changes `log(T)` by at most `1e-14`; where the iteration leaves the bracket or
does not converge, bracket-preserving bisection in `log(T)` over the bracket
decides, stopping when the bracket endpoints are adjacent at double precision.
A finite energy below or above the bracket maps to `1 K` or `10¹² K`,
respectively. An `e_cgs = NaN` input produces a NaN result.

`c_H2()` and `e_H2()` evaluate the para/ortho (1:3) rotational partition
functions continuously across `1000 K`; they do not switch to the classical
rotational limit at that temperature.  Through `10^6 K`, the rotational sum
retains enough states that the last included level has a Boltzmann exponent of
at least 60; above that temperature they use the continuous rigid-rotor
high-temperature expansions.  Thus `e(T)` increases strictly over the bracket,
and `model_T_from_e()` returns the unique root, to the rounding level of
`e(T)`.  The residual steps at `1000 K` (the number of summed rotational states)
and at `10^6 K` (the expansion) are at the rounding level.  `T -> e -> T` round
trips over `[1, 10¹²] K` stay within `2e-14` relative (`tests/api/api_facade.cc`).

For C, reset is a no-op when `cell == NULL`; each NULL thermo query returns a
quiet NaN.

### 7.5 Ohmic, ambipolar and Hall magnetic diffusivities

```cpp
struct MagneticDiffusivities {
  double eta_O;  // Ohmic      [cm^2 s^-1]
  double eta_A;  // ambipolar  [cm^2 s^-1]
  double eta_H;  // Hall, signed  [cm^2 s^-1]
};
MagneticDiffusivities model_resistivity(const ModelCell& c, double T_K,
                                        double B_G) noexcept;
```

```c
typedef struct { double eta_O; double eta_A; double eta_H; } ArcheMagneticDiffusivities;
ArcheMagneticDiffusivities arche_model_resistivity(const ArcheModelCell* cell,
                                                   double T_K, double B_G);
```

`model_resistivity()` evaluates η_O, η_A and η_H for the cell's `y[]` and `nH` at
the gas temperature `T_K` [K] and field strength `B_G` [G]. It reads the cell
and changes nothing.

- **Charged particles:** every charged species of the model; the grain charge
  states are spread over the MRN size distribution.
- **Collision partners:** H, H₂ and He.

All three values are quiet NaN unless `nH` and `T_K` are positive and finite and
`B_G` is non-negative and finite. Without charged particles `eta_O` and `eta_A`
are `+inf` and `eta_H` is `0`; `eta_A` and `eta_H` are `0` for `B_G = 0`.
`eta_H` is signed (the sign of σ_H). The C function returns NaN in all three
fields for a NULL cell. `eta_H` is the last member, so `ArcheMagneticDiffusivities`
grew from 16 to 24 bytes: rebuild the host against the new header.

The formulas, the momentum-transfer rate coefficients and their sources, the
grain size bins, and the differences from Nakauchi, Omukai & Susa (2021) are in
[`physics/09_magnetic_diffusivity.md`](physics/09_magnetic_diffusivity.md).

### 7.6 Abundances stored in single precision

For a host that keeps `y[]` in `float` between steps (to halve the memory of the
abundances, or because its fields are single precision). The kernel computes in
`double` either way; these calls convert at the boundary and keep the element
totals. A host that keeps `y[]` in `double` reads and writes `model_cell_y()`
(§7.3) as before: these calls are not on its path, and its results do not
change.

```cpp
inline constexpr int kNumElementTotals = 10;
void model_cell_element_totals(const ModelRuntime& m, const ModelCell& c,
                               double* totals);
void model_cell_set_y_float(const ModelRuntime& m, ModelCell& c, const float* y,
                            const float* totals);
void model_cell_get_y_float(const ModelRuntime& m, const ModelCell& c, float* y,
                            float* totals);
```

```c
#define ARCHE_N_ELEMENT_TOTALS 10
int arche_model_cell_element_totals(const ArcheModelRuntime* model,
                                    const ArcheModelCell* cell, double* totals);
int arche_model_cell_set_y_float(const ArcheModelRuntime* model,
                                 ArcheModelCell* cell, const float* y,
                                 const float* totals);
int arche_model_cell_get_y_float(const ArcheModelRuntime* model,
                                 const ArcheModelCell* cell, float* y,
                                 float* totals);
```

**Why the totals.** Storing `y[]` in `float` rounds every abundance to a 24-bit
significand at every step. A change smaller than half the float spacing of an
abundance is lost at the store; the change of a smaller abundance of the same
element is kept. The element totals then drift from step to step, in one
direction where the lost changes have one sign (H₂ forming from H that stays at
the same float value). `model_cell_set_y_float` moves the float `y` back onto
element totals that the host keeps next to it, also in `float`, and onto zero
net charge, with the weighted least-squares shift of the conservation projection
(§4: each species moves in proportion to itself). The totals of the stored state
are then off by the rounding of one store, however many steps the host takes.

**The totals.** `kNumElementTotals` values per H nucleus, in the order H, He, D,
Li, C, O, K, Na, Mg, number of grains (Gr, Gr⁺, Gr²⁺, Gr⁻, Gr²⁻). The H total is
1 by the definition of `y[]`; an element the model does not carry has the total
0. The host stores them per cell, in `float`, next to the float `y[]`:
`model_cell_get_y_float` gives them for the initial `double` state, and returns
them with `y` after every step, rounded from the `double` state the step ended
with. The step conserves the elements, and `model_cell_set_y_float` puts them on
the stored floats to far below half a float spacing (10⁻¹⁴ against 6e-8), so the
same floats come back every step: an element total is rounded once, when the
host first stores it, and does not drift. The number of grains falls where the
grains evaporate, and is rounded at the steps where it changes.
`model_cell_element_totals` returns the totals of the cell's `double` `y` (a
query; the host does not store them). The totals belong to the cell, so the
cells may differ in composition; a host that mixes gas of different composition
carries the totals with the gas.

**The grains.** The evaporation scales the grains by the ratio of the grain
volume V at the step's grain temperature to the smallest volume reached so far,
`Gr_v` (`solve/grain_evaporation.h`), and lowers `Gr_v` to V. Rounding `Gr_v` to
`float` alone would change that ratio, and where V stays the same a `Gr_v`
rounded up would evaporate grains at every step. `model_cell_get_y_float`
therefore scales the grain species by the factor that rounds `Gr_v`,
`float(Gr_v) / Gr_v`, before it rounds them, and returns the number of grains of
the scaled state: the next step divides by the same rounded `Gr_v` and gives the
grains of the `double` state.

**Per step** (registry cells, §7.3):

```cpp
model_cell_reset(*c);                               // pooled scratch cell, §7.4
model_cell_set_y_float(*m, *c, g.y_float, g.totals);
model_cell_nH(*c) = g.nH; /* T_K, mu, gamma */
ChemFullRates r = model_step(*m, *c, g.dt, params, shield);
model_cell_get_y_float(*m, *c, g.y_float, g.totals);
```

`model_cell_get_y_float` rounds `y` to nearest; it throws `std::invalid_argument`
if a pointer is null or the cell was not created from `m` (`model_cell_matches`,
§7.4). `model_cell_set_y_float` throws `std::invalid_argument` and leaves the
cell unchanged if a pointer is null, the cell was not created from `m`, a `y` or
total is negative or not finite, a positive total is one of which `y` holds
none, or a species would have to move by more than 1e-2 of itself to reach the
totals and zero net charge, other than by a move of at most 1e-16 per H nucleus
(`conservation::kMaxAbsShift`, as for charged inputs):
y and totals that do not describe the same gas. A net charge of at most 1e-14 (the
default `atol`) is accepted and removed as from a `double` input. The
C functions return `ARCHE_OK`, `ARCHE_ERR_NULL` or `ARCHE_ERR_INVALID_ARGUMENT`
for the same cases.

**Host cells in the host's type.** A host whose fields are in its own type `Real`
(`float` or `double`, chosen when it is built) passes one fluid cell's values in
that type and receives `y`, `mu`, `gamma` and the rates in that type; the overload
follows the type, so the same host code builds in `float` and in `double`.

```cpp
template <class Real>
struct HostCell {
  Real* y = nullptr;       // model_n_species abundances per H nucleus
  Real* totals = nullptr;  // kNumElementTotals element totals (float)
  Real nH = 0;             // [cm^-3]
  Real T_K = 0;            // [K]
  Real mu = 0;             // written by the step
  Real gamma = 0;          // written by the step
};
struct ChemFullRatesF;  // ChemFullRates with float rates (rounded to nearest)
template <class Real>   // ChemFullRatesF for float, ChemFullRates for double
using ChemFullRatesOf = ...;
void model_element_totals(const ModelRuntime& m, const float* y, float* totals);
void model_element_totals(const ModelRuntime& m, const double* y, double* totals);
ChemFullRatesF model_step(const ModelRuntime& m, ModelCell& c,
                          HostCell<float>& cell, double dt,
                          const ChemParams& params, const ChemShielding& shield);
ChemFullRates model_step(const ModelRuntime& m, ModelCell& c,
                         HostCell<double>& cell, double dt,
                         const ChemParams& params, const ChemShielding& shield);
```

```c
typedef struct ArcheHostCellF { float* y; float* totals; float nH, T_K, mu, gamma; } ArcheHostCellF;
typedef struct ArcheHostCellD { double* y; double* totals; double nH, T_K, mu, gamma; } ArcheHostCellD;
int arche_model_element_totals_f(const ArcheModelRuntime* model, const float* y, float* totals);
int arche_model_element_totals_d(const ArcheModelRuntime* model, const double* y, double* totals);
int arche_model_step_host_f(const ArcheModelRuntime* model, ArcheModelCell* cell,
                            ArcheHostCellF* host, double dt,
                            const ArcheChemParams* params,
                            const ArcheChemShielding* shield,
                            ArcheChemFullRatesF* out);  /* the rates in float */
int arche_model_step_host_d(/* ArcheHostCellD, ..., ArcheChemFullRates* out */);
```

```cpp
model_element_totals(*m, g.y, g.totals);   // once per fluid cell, from its initial y
// every step, with the registry cell c of this fluid cell (or one cell per
// thread, reset before it takes another fluid cell, §7.4):
HostCell<Real> hc{g.y, g.totals, g.nH, g.T_K, g.mu, g.gamma};
ChemFullRatesOf<Real> r = model_step(*m, *c, hc, dt, params, shield);
if (!r.solver_failed) { g.mu = hc.mu; g.gamma = hc.gamma; }
```

- `double`: `y`, `nH`, `T_K`, `mu` and `gamma` are copied into `c`, `c` is stepped
  by `model_step` (§7.3), and `y`, `mu`, `gamma` are copied back. The results are
  those of the registry calls used the same way, bit for bit, whether `c` is kept
  for the fluid cell or reset and reused. `totals` is not used.
- `float`: `y` is set through `model_cell_set_y_float` onto `totals`, `c` is
  stepped, and `y` and `totals` are read back through `model_cell_get_y_float`;
  `mu`, `gamma` and the rates are those of the `double` state rounded to nearest.
- The step does not reset `c`: the host resets a reused registry cell as with
  the registry calls (§7.4).
- `dt` stays `double`: a host whose time step is `float` (Athena++ and AthenaK
  with single precision, where the time step is `Real`) passes it as it is; the
  conversion is exact. `ChemParams` and `ChemShielding` stay `double` as well.
- `y`, `totals`, `mu` and `gamma` are written only by a step that did not fail.
  The step throws `std::invalid_argument`, leaving the host's values and `c`
  unchanged, if `y` is null, `c` was not created from `m`, for `float` if
  `totals` is null or `model_cell_set_y_float` rejects `y` and `totals`; its own
  errors are those of `model_step`.
  `model_element_totals` throws if a pointer is null or a value of `y` is
  negative or not finite. The C functions return `ARCHE_ERR_NULL` for a NULL
  pointer (`y`, and for `float` `totals`, included) and
  `ARCHE_ERR_INVALID_ARGUMENT` for the other cases.

**Abundances that change slowly.** The restoration keeps the totals and the
charge, not each abundance. Storing `y` in `float` rounds the change of every
abundance in a step to its float spacing (2⁻²⁴ to 2⁻²³ of itself): a change
below half the spacing is lost, and one of a few spacings is rounded by up to
half a spacing, in the same direction step after step while the abundance stays
in the same range. The restoration adds to it: it spreads the rounding of the
dominant carrier of an element (up to about 6e-8 of the total) over all the
carriers in proportion to themselves. With r the relative change of an abundance
in one step (about dt over the time in which it changes by e), the change kept
over many steps is within 1 % of that of `double` where r ≳ 1e-6, off by up to
some 10 % where r ≈ 1e-7, and lost (the abundance stays at its stored value)
where r ≲ 3e-8. A host whose time step is much shorter than the chemical times
(for example one global time step set by its finest cells) calls the chemistry
of such cells less often, with the summed time step, or keeps `y` in `double`.

The metals locked in the dust are
not scaled with the grains: below 0.975 of the pyroxene evaporation temperature
they do not follow `Gr_v`. Above it they are released by the same ratio, so
where the grain volume stays the same there, a `Gr_v` rounded up moves up to
2⁻²⁴ of them per step from the dust to the gas (the element totals stay as they
are).

**Checks** (`tests/api/api_float_io.cc`; `y[]` stored in `float` between the steps
of one cell). Through these calls:

- the H total stays within 1e-7 of 1 over 4000 steps of a primordial cell, and
  the element totals returned by `model_cell_get_y_float` stay the same floats.
  A float `y` copied into the cell without `model_cell_set_y_float` lets the
  total drift with the number of steps, to about 1e-4 there;
- at a constant grain volume the number of grains stays within 2⁻²³ of the start,
  and while the ice evaporates it ends within 1e-8 per step of that of a `double`
  cell.

---

## 8. What `chem_full_step_*` does internally

It integrates the interval `dt` with an error-controlled implicit method (backward
Euler by default, `solve/integrator.h`). This section gives what a caller needs; the
equations, the Newton iteration, the linear systems and their sources are in
[`docs/numerics/`](numerics/README.md).

1. Copies `shield.zeta` → `params.zeta` (the kernel uses the attenuated rate).
2. Takes internal steps ([numerics, Chapter 3](numerics/03_step_control.md)). The first
   spans the whole interval, or the cell's `step_hint` (the step size the error control
   proposed at the end of the previous call) where it is shorter and `nH`, `T_K`,
   `zeta`, `J_LW21` and `cnt_column` have each changed by at most 10% since that call.
   Each attempt solves one step of width `h` and two of `h/2` from the same start; the
   difference, in the weighted norm of `rtol`/`atol`/`rtol_T`, is the local error, and
   `h` is shortened or grown from it.
3. Each step solves the abundances and the specific internal energy in one Newton
   system ([numerics, Chapters 1](numerics/01_implicit_step.md) and
   [2](numerics/02_newton_and_linear.md)). The reaction rates, `Lambda_chem` and
   `Gamma_CR` are those at the end of the step. The radiative cooling (`Lambda_line`,
   `Lambda_cnt`) is the mean of its values at the start and the end, or the value at the
   end where the mean would carry `T` across `params.T_rad`. Radiation alone therefore
   does not carry `T` across `T_rad` within a call. This holds for `T_rad` ≲ 3e3 K,
   since Ly α cooling has no background term; and not for the kinetic steps of
   `rosenbrock_rodas3` and `per_species_substep`, which do not test for a crossing.
   With `shield.J_LW21 > 0` the Lyman–Werner channels (H₂, HD, H⁻;
   [physics, §7.2.1](physics/07_external_irradiation.md)) are part of the reaction
   rates. They act at fixed specific internal energy: their part of the composition
   change does not enter `Lambda_chem`.
4. Above `saha_threshold_nH` (subject to `saha_nonthermal_tol` with non-thermal
   ionisation) the composition is the model's Saha state at `T` and the step solves the
   same energy equation for `T` alone.
5. Each accepted step is projected onto the element and charge invariants (refused,
   and the step shortened, if the repair exceeds the tolerance weights), then gets the
   operator-split channels ([numerics, Chapter 4](numerics/04_conservation.md)):
   - **Lyman–Werner** after a Saha step (if `shield.J_LW21 > 0`) — the same three
     channels as first-order exponential decay over the step width;
   - **X-ray secondary ionization / heating** (if `shield.zeta_X > 0`, `ARCHE_XRAY`).
6. Returns the width-weighted means of the step rates,
   `Lambda_net = Lambda_line + Lambda_cnt + Lambda_chem − Gamma_CR (− Gamma_X)`,
   with `k_gas`, `k_gr`, `tau_cnt`, `esc_cnt` and `T_gr_K` of the end state.

**What the tolerances bound.** `rtol`, `atol` and `rtol_T` bound the local error (an
RMS over the species and T, so one component may exceed its weight), not the accuracy
of the call's result: the steps are first order, so the error accumulated over a call
falls only as about `rtol`^½. At the default `rtol` = `rtol_T` = 1e-4 it can reach the
order of 1 % of an abundance over one long call. In the collapse applications the
error from the outer time step dominates instead.

**Convergence in the caller's `dt`.** First hold `dt` fixed and tighten `rtol`, `atol`
and `rtol_T` (or set `internal_max_step`) until the result changes by much less than it
does when `dt` is halved. The boundaries of the calls decide which internal steps are
accepted, so the difference between successive halvings of `dt` reflects the internal
tolerances and need not decrease, even in a fixed-density one-zone run; a small
difference does not bound the error of the result. `rtol` = 1e-6 with `atol` = 1e-18,
or an `internal_max_step` of a few per cent of `dt`, lowers this floor by about two
orders of magnitude. Keep the history for successive calls of the same physical cell,
and reset it when a cell is reused for another (§7.4).

**Other integrators.** `params.integrator` and `params.solver` (§5) replace the steps of
items 2 and 3 by another method; items 4 to 6 stay. The methods, their constants and
the conditions under which a call returns to backward Euler are in
[numerics, Chapter 5](numerics/05_optional_integrators.md).

**Counters.** `SolveStatus` counts the work of a call. Besides the attempts, the
rejections by reason and the Newton iterations (which for BDF include every linear
solve):

| Field (C++ `SolveStatus` only) | Counts |
|---|---|
| `trad_resolves`, `trad_resolve_failures` | steps solved again because the mean of the radiative term carried `T` across `T_rad`, and the failures among them (each refuses the attempt) |
| `bdf_handovers`, `bdf_returns` | whether the call went over to BDF, and whether it went back |
| `bdf_steps`, `bdf_order1_steps` | accepted BDF steps, and those of order 1 |
| `bdf_newton_evaluations` | residual evaluations in the BDF solves, without the matrix assembly |

---

## 9. Thread safety

| object | rule |
|---|---|
| cell / `ChemState` | **per-thread** — never share a cell between threads |
| `ChemParams` | **per-thread** (`T_gr_K` warm-start is per-cell) |
| table (`PrimTable` / `MetalTable` / `ModelRuntime`) | **read-only, freely shared** across threads |
| `ChemShielding` | local / per-call, no state |

Cells are not large but are not trivially small either (the metal cell plus the
solver's stack scratch is tens of KB). For OpenMP, allocate one cell per thread
on the heap (the `*_create_owned()` helpers) and reuse it across cells/steps,
calling the stepping function in the parallel region.

When a name-registry cell is a per-thread scratch object, reset it once per new
physical cell before loading that cell's visible state:

```cpp
#pragma omp parallel
{
  ModelCellPtr scratch = model_cell_create_owned(*model);
  #pragma omp for
  for (std::size_t i = 0; i < grid.size(); ++i) {
    model_cell_reset(*scratch);  // grid[i] is unrelated to the prior i
    load_visible_state(grid[i], *scratch);
    for (int substep = 0; substep < n_substeps; ++substep) {
      // No reset here: these are consecutive steps of the same physical cell.
      ChemFullRates r = model_step(*model, *scratch, dt, params, shield);
      /* update the same physical cell */
    }
    store_visible_state(*scratch, grid[i]);
  }
}
```

---

## 10. Fluid-code coupling — end-to-end sketch (C++)

```cpp
#include "api/arche_api.h"   // single include: also provides zero_metal::Sp, abundance_ref::
using namespace arche;
namespace zm = zero_metal;

// ── startup (once) ──────────────────────────────────────────────────────────
PrimTablePtr tbl = load_prim_table_owned("data/primordial.h5");

// ── per thread ──────────────────────────────────────────────────────────────
PrimCellPtr cell = prim_cell_create_owned();
ChemParams  params; params.T_rad = 2.725 * (1.0 + z);

for (int step = 0; step < n_steps; ++step) {
  for (Cell3D& g : grid) {                    // your hydro cells
    ChemStateZM& s = prim_cell_state(*cell);

    // 1) copy fluid → ARCHE
    s.nH = g.nH; s.T_K = g.T; s.mu = g.mu; s.gamma = g.gamma;
    for (int i = 0; i < zm::N_sp; ++i) s.y[i] = g.y[i];   // your stored vector

    // 2) shielding: attenuated CR rate, columns, continuum column
    ChemShielding shield;
    shield.zeta       = g.zeta_attenuated;
    shield.cnt_column = g.rho * g.L_shield;

    // 3) advance one dt (the kernel controls its own internal steps)
    ChemFullRates r = chem_full_step_prim(*cell, g.dt, params, shield, *tbl);
    if (r.solver_failed) { /* cell rolled back: keep its old state for this dt */ continue; }

    // 4) copy ARCHE → fluid
    for (int i = 0; i < zm::N_sp; ++i) g.y[i] = s.y[i];
    g.mu = s.mu; g.gamma = s.gamma;
    g.e += -r.Lambda_net * g.dt;          // specific internal energy update
  }
}
```

For the metal network swap the `prim_*` calls for `metal_*`, use `ChemStateMG` /
`metal_grain::`, set `params.Z_metal` and `params.T_gr_K`, fill the metal column
densities, and feed `r.T_gr_K` back into `params.T_gr_K` each step.

A host that stores `y[]` in `float` copies it through the registry calls of §7.6
instead of steps 1) and 4), with the element totals of each cell kept in `float`.

---

## 11. Physical constants (`arche::phys`, via `core/state.h`)

Values are CODATA 2022 converted to CGS (`src/include/core/state.h`, namespace `arche::phys`);
`k_B`, `h_P` and `eV_to_erg` are exact (defined in the SI),
and `G` is known to 6 significant digits.

| constant | value | unit |
|---|---|---|
| `k_B` | 1.380649×10⁻¹⁶ | erg K⁻¹ |
| `k_B_eV` | 8.617333262×10⁻⁵ | eV K⁻¹ |
| `h_P` | 6.62607015×10⁻²⁷ | erg s |
| `hbar` | 1.054571817×10⁻²⁷ | erg s |
| `m_p` | 1.672621926×10⁻²⁴ | g |
| `m_e` | 9.109383714×10⁻²⁸ | g |
| `qe` | 4.803204713×10⁻¹⁰ | statC |
| `G` | 6.67430×10⁻⁸ | cm³ g⁻¹ s⁻² |
| `sigma_B` | 5.670374419×10⁻⁵ | erg cm⁻² s⁻¹ K⁻⁴ |
| `eV_to_erg` | 1.602176634×10⁻¹² | erg eV⁻¹ |

## Network / abundance constants (`core/species_index.h`)

| constant | value | meaning |
|---|---|---|
| `zero_metal::N_sp` / `N_react` | 23 / 140 | full primordial |
| `zero_metal_minimal::N_sp` / `N_react` | 15 / 33 | compact primordial |
| `metal_grain::N_sp` / `N_react` | 95 / 1200 | metal + grain |
| `metal_grain_minimal::N_sp` / `N_react` | 44 / 113 | compact metal + grain |
| `abundance_ref::yHe` | 8.33×10⁻² | He/H |
| `abundance_ref::yD` | 2.58×10⁻⁵ | D/H |
| `abundance_ref::yLi` | 4.65×10⁻¹⁰ | Li/H |
| `abundance_ref::yC` | 2.69×10⁻⁴ | C/H (solar) |
| `abundance_ref::yO` | 4.90×10⁻⁴ | O/H (solar) |
| `abundance_ref::yMg` | 3.98×10⁻⁵ | Mg/H (solar) |
| `abundance_ref::yNa` | 1.74×10⁻⁶ | Na/H (solar) |
| `abundance_ref::yK` | 1.07×10⁻⁷ | K/H (solar) |

---

## Note for in-tree work

The public facade above wraps an internal template kernel
(`chem_full_step<Model>(ChemCell<N_sp,N_react>&, …)` in `solve/chemistry.h`,
plus `make_*_table()` loaders). Those headers pull in Eigen/HDF5 and are **not
installed** — they are for building the bundled apps inside this repository, not
for external consumers. External couplings use only the installed public headers
listed at the top of this page.
