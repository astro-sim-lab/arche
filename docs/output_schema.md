# HDF5 Output Format

Both `prim_collapse` and `metal_collapse` write a single HDF5 file per run.
Each file contains 1-D datasets of length N_rows (one row per recorded step)
plus a few root-level attributes. The compact-network binaries
(`arche_collapse_prim_minimal`, `arche_collapse_metal_minimal`) write the **same**
schema with a reduced `y` column count and a `_min` filename tag (see below).

---

## Schema version

Current files carry a root attribute **`schema_version`** (int).

| Version | Layout |
|---|---|
| **3** *(current)* | Metal files store the effective radionuclide rates `zeta_sra_cgs` and `zeta_lra_cgs` in s⁻¹. All collapse variants use version 3 and the version 2 dataset names. |
| **2** | `x`-prefix dropped and abbreviations expanded: `nH`, `Lambda_*` (cooling), `Gamma_*` (heating), `M_J` (Jeans mass), `lambda_J` (Jeans length). The metal attributes `sra_rate` and `lra_rate` recorded dimensionless inputs for the additive radionuclide terms. |
| **1** *(legacy)* | x-prefixed names: `xnH`, `xLmbd_*`, `xGam_*`, `xMJ`, `xlmbd_J`. Files written before this rename have **no** `schema_version` attribute — treat a missing attribute as version 1. |

The bundled tools (`analyze_collapse.py`, `resample_collapse.py`) read all
three versions. They alias legacy dataset keys to their current names on
load (see `LEGACY_TO_V2`) and expose root attributes under their stored names.
Only the dataset **names** changed at v1→v2; the stored **values are identical**.

v1→v2 dataset name map: `xnH`→`nH`, `xLmbd_net`→`Lambda_net`,
`xLmbd_line`→`Lambda_line`, `xLmbd_cnt`→`Lambda_cnt`, `xLmbd_ch`→`Lambda_chem`,
`xLmbd_gas`→`Lambda_gas`, `xLmbd_gr`→`Lambda_gr`, `xLmbd_Lya`→`Lambda_Lya`,
`xLmbd_H2`→`Lambda_H2`, `xLmbd_HD`→`Lambda_HD`, `xLmbd_CO`→`Lambda_CO`,
`xLmbd_OH`→`Lambda_OH`, `xLmbd_H2O`→`Lambda_H2O`, `xLmbd_CII`→`Lambda_CII`,
`xLmbd_CI`→`Lambda_CI`, `xLmbd_OI`→`Lambda_OI`, `xGam_CR`→`Gamma_CR`,
`xGam_cmp`→`Gamma_cmp`, `xMJ`→`M_J`, `xlmbd_J`→`lambda_J`.

### Definition of `M_J` and `B_cr`

`M_J` is the mass of a uniform sphere of diameter `lambda_J`,
(4π/3) ρ (λ_J/2)³ = (π/6) ρ λ_J³, with λ_J = (π k_B T / (G μ m_p ρ))^½
(`lambda_J`). `B_cr` = (4π G M_J ρ / λ_J)^½ (Nakauchi et al. 2021, eq. 43) with
this `M_J` ([physics/01](physics/01_collapse_dynamics.md) §1.1.5).

Files written by ARCHE 2.0.1 and earlier used the sphere of **radius**
`lambda_J`, (4π/3) ρ λ_J³: their `M_J` is 8 times (0.903 dex) and their `B_cr`
√8 = 2.83 times (0.452 dex) larger. Divide them by 8 and by √8 to compare. No
other dataset changed. Both mass conventions appear in version 2 files.

---

## File naming

### `prim_collapse` (full primordial)

```
collapse_CR<cr_tag>[_fret<fret_tag>][_z<zred_tag>].h5
```

| Component | Value |
|---|---|
| `<cr_tag>` | `PRIM_ZETA0` with `.` replaced by `p` (e.g. `1e-17`, `1p5e-18`, `0`) |
| `_fret<fret_tag>` | Appended only when `PRIM_FF_RET` ≠ 1.0 (scalar) or when `PRIM_FRET_TABLE` is set (always `_fret-step`) |
| `_z<zred_tag>` | Appended only when `PRIM_REDSHIFT` ≠ 0.0 |

Examples:
- Scalar f_ret=3.0 → `collapse_CR1e-17_fret3p0.h5`
- Step-function table → `collapse_CR1e-17_fret-step.h5`

Default output directory: `results/prim/h5/`

### `arche_collapse_prim_minimal` (minimal primordial)

```
collapse_CR<cr_tag>_min[_fret<fret_tag>][_z<zred_tag>].h5
```

This compact model writes the same scalar datasets/attributes as full
primordial, but uses a `_min` file stem and stores a 15-column `y` dataset.

When executed via `run_collapse.sh --minimal`, the wrapper also creates a
compatibility symlink without `_min` so existing plot/resample tools can keep
the same filename pattern.

### `metal_collapse`

```
collapse_CR<cr_tag>_Z<z_tag>[_fret<fret_tag>][_JLW<jlw_tag>][_z<zred_tag>].h5
```

Default output directory: `results/metal/h5/`

### `arche_collapse_metal_minimal` (minimal metal-grain)

```
collapse_CR<cr_tag>_Z<z_tag>[_fret<fret_tag>][_JLW<jlw_tag>][_z<zred_tag>]_min.h5
```

This compact model writes the same scalar datasets/attributes as full
metal-grain, but appends a `_min` tag to the file stem and stores a 44-column
`y` dataset (vs. 95). The `network` attribute reads
`"metal_grain_minimal N_sp=44 N_react=113 (...)"`.

---

## Exit codes

Every run ends with one line on stdout, `=== EXIT code=<n>: <message> ===`, and
stores the same code and message in the root attributes `exit_code` and
`exit_message`.  Code `0` is the expected end of a collapse.  Every other code
also prints a `WARNING` line on stderr.  The process exit status is not the code:
it stays 0 for all of them.  When the HDF5 file cannot be created, the
application prints `ERROR: cannot create <path>` on stderr and exits with
status 1.  An invalid setting ends the run with an `ERROR` line and status 1 before
the first step, without this line and without a file.

| `exit_code` | Name | `exit_message` | Condition |
|---|---|---|---|
| 0 | Normal | `Normal: nH reached nH_stop` | nH > nH_stop after a step that passed every test below |
| 1 | MaxIter | `Abnormal: max_iter reached` | The step limit (`*_MAX_ITER`) was reached first |
| 3 | NegEnergy | `Abnormal: internal energy e <= 0` | e ≤ 0 |
| 4 | NonFinite | `Abnormal: NaN/Inf in nH, T_K or e` | nH, T, e or nH_stop is NaN or ±Inf |
| 5 | SolverFailed | `Abnormal: chem_full_step returned solver_failed` | The chemistry step could not complete |
| 6 | NonPhysical | `Abnormal: non-physical step (...)` | T ≤ 0, or log₁₀ T or log₁₀ e changed by more than 0.5 dex in one step |

Code `2` is unused.  It was once a temperature ceiling and is not assigned to
anything else.

**Order of the tests after each step.**  1. NonFinite, 2. NegEnergy,
3. NonPhysical, 4. Normal.  The first test that holds decides the code.  Every
test that marks a broken state comes before the expected end, so a broken state
is never reported as `0`, even when the same step crosses nH_stop.

**Why the limit is 0.5 dex per step.**  Two bounds fix it.

- At a fixed e, T can change only through the composition:
  T = e (1 + 4 y_He) m_p / (k_B c_V), where c_V is the heat capacity per H nucleus
  in units of k_B.  For H/He gas c_V lies between 0.875 (fully molecular H₂ with
  frozen rotation) and 3.375 (fully ionized H and He), a range of 0.59 dex.  The
  limit stays below this range.
- Healthy runs at the default `*_DT_FACTOR` = 10⁻³ change by at most a few 10⁻² dex in
  one step, so the limit keeps a margin of about 10.  The margin shrinks with a larger
  `*_DT_FACTOR`.

**What an abnormal end adds to the output.**
- stderr: `WARNING [<label>]: last step <n>: nH = ..., T_K <before> -> <after> K
  (<dex>), e <before> -> <after> erg/g (<dex>)`.
- HDF5: the last row is written even when it falls between output strides, so
  the last row of `y` shows the state that ended the run.  For codes `3`, `4`,
  `6` and `1` the row is that of the step that was judged (`exit_step`).  That
  row holds T *before* the step's thermal update (as every row does); the
  attributes `exit_T_K` and `exit_e` hold the values after it.
- Code `5` (`SolverFailed`) is the exception: the failed chemistry step is
  rolled back and builds no row, so the last row is that of the last step that
  succeeded.  There `exit_step` is the failed step and `exit_row_step` =
  `exit_step` − 1 (0 when the first step fails), and `exit_T_K` equals
  `exit_T_K_prev` (the failed step changed nothing).  If the last successful
  step was already on the output stride, no row is added.
- HDF5: the attributes `exit_step` (the step that was judged), `exit_row_step`
  (the step of the last row; `0` if no row exists), `exit_nH`, `exit_T_K_prev`,
  `exit_T_K`, `exit_e_prev`, `exit_e`.  They are absent after the expected end
  (`0`).  Except for code `5`, `exit_row_step` equals `exit_step`.

**What the 0.5 dex limit does not catch.**
- The limit is a safety test for the default `*_DT_FACTOR` (10⁻³).  The step size
  scales with it: with `*_DT_FACTOR` of order 1 or more a run can end as `6`.  There
  code `6` marks the unresolved step, not a broken network.
- A change below 0.5 dex can come from the composition alone, so no test on T and
  e can tell it from a wrong composition.  An error that moves T by less than
  that, or that leaves T and e unchanged, is not caught.
- When you analyse a file, check `exit_code` first.  After an abnormal end the
  last row can be the state that failed, and `resample_collapse.py` includes the
  last row in its averages.

Every run also prints, after the exit line, the largest one-step change of
log₁₀ T and log₁₀ e and the step where it occurred:
`step jump: max |dlog10 T_K| = ... dex (step ..., nH = ... cm^-3), max |dlog10 e| = ...`.
This line shows how far the run stayed below the 0.5 dex limit.

---

## `prim_collapse` — zero-metal network

### Root attributes

| Attribute | Type | Description |
|---|---|---|
| `description` | string | Human-readable label |
| `schema_version` | int | Output schema version (currently `3`; see [Schema version](#schema-version)) |
| `cr_tag` | string | CR tag derived from `PRIM_ZETA0` |
| `zeta0_cgs` | float64 | CR ionization rate [s⁻¹] |
| `f_ret` | float64 | Free-fall retardation factor (1.0 = standard).  When a step-function table is used this is the **initial** (first row) value |
| `f_ret_table` | string | *(optional)* Path to the f_ret step-function table file.  Present only when `PRIM_FRET_TABLE` was set |
| `ff_collapse_mode` | string | *(optional)* `"gamma"` when `PRIM_FF_GAMMA=1`; absent otherwise |
| `ff_gamma_source` | string | *(optional, `PRIM_FF_GAMMA=1` only)* `"adiabatic"` or `"effective"`, the γ in the collapse factor (`PRIM_FF_GAMMA_SOURCE`); a missing attribute means `adiabatic`.  With `effective` the file also holds the `ff_gamma_*` attributes and the datasets `t`, `t_eff`, `gamma_eff`, `f_gamma` ([parameters.md](parameters.md#gamma-dependent-collapse-factor-prim_ff_gamma-metal_ff_gamma)) |
| `zred` | float64 | Cosmological redshift z (0.0 if not set) |
| `T_rad` | float64 | CMB radiation temperature [K] = 2.725 × (1+z) |
| `J_LW21` | float64 | Lyman-Werner intensity J₂₁ [10⁻²¹ erg/s/cm²/Hz/sr].  `0.0` = no LW field |
| `zeta_X` | float64 | X-ray primary HI photoionization rate ζ_X [s⁻¹].  `0.0` = no X-ray field.  Present only when compiled with `-DARCHE_XRAY=ON` |
| `E_X_eV` | float64 | Representative X-ray photon energy E_X [eV].  Present only when compiled with `-DARCHE_XRAY=ON` |
| `ic_T_K0` | float64 | Initial gas temperature [K] used for this run (default 100.0) |
| `ic_y_e0` | float64 | Initial electron fraction y(e⁻) = y(H⁺) (default 1e-4) |
| `ic_y_H2` | float64 | Initial H₂ fraction (default 6e-7) |
| `ic_y_HD` | float64 | Initial HD fraction (default 4e-10) |
| `ic_y_He` | float64 | *(optional)* Initial He/H number ratio, only when `PRIM_YHE` set it off the abundance preset's 8.33e-2; absent = 8.33e-2 |
| `ic_y_D` | float64 | *(optional)* Initial D/H number ratio (all D species), only when `PRIM_YD` set it off the abundance preset's 2.58e-5; absent = 2.58e-5 |
| `mass_per_h` | string | *(optional)* `"composition (...)"` when `PRIM_MASS_PER_H=composition`: m_H = m_p Σ_i A_i y_i, also in the `rho` dataset and every per-mass quantity ([parameters.md](parameters.md#mass-per-h-nucleus-prim_mass_per_h-metal_mass_per_h)); absent = constant, m_H = (1 + 4 × 8.33e-2) m_p |
| `h2heat_ncr` | string | *(optional)* `"<name> (<formula and source>)"` when `PRIM_H2HEAT_NCR` is not `omukai2000`, the default `cascade` included ([parameters.md](parameters.md#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr)); absent = `omukai2000` |
| `lw_spectrum` | string | *(optional)* `"<shape> (<J_nu, T_bb, Hm_photodetach>)"` when `PRIM_LW_SPECTRUM` is not `flat` ([parameters.md](parameters.md#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum)); absent = `flat` |
| `Hm_photodetach` | float64 | *(optional)* H⁻ photodetachment factor F of `PRIM_LW_SPECTRUM` (k_H⁻ = 1.1e-10 J_LW21 F s⁻¹), with `lw_spectrum`; absent = 1 |
| `lw_cross_shield` | string | *(optional)* `"none"` when `PRIM_LW_CROSS_SHIELD=none` (LW photodissociation shielded by the own column only); absent = `wg11` (H I and H₂ cross-shielding, [parameters.md](parameters.md)) |
| `photo_reverse_levels` | string | *(optional)* `"lte"` when `PRIM_PHOTO_REVERSE_LEVELS=lte` (photon reverse of case-B recombination at LTE levels); absent = `populations` ([parameters.md](parameters.md)) |
| `cont_emission` | string | `"abundances_tau"` (emission and depth at the cell's abundances, the default), `"abundances"` or `"lte_table"` (`PRIM_CONT_EMISSION`). Always written; a missing attribute means `lte_table` |
| `cont_escape` | string | `"smooth"` (β = 1/[(1 + τ)(1 + τ/10)], the default) or `"step"` (`PRIM_CONT_ESCAPE=step`). Always written; a missing attribute means `step` |
| `hd_cooling` | string | HD cooling coefficient of the run, written for every choice: `"ncr"` (default; between the low-density limit and the LTE limit of Coppola et al. 2011, [parameters.md](parameters.md)) or `"lipovka2005"` (`PRIM_HD_COOLING=lipovka2005`, Lipovka et al. 2005 eq. 4 at every T). A missing attribute means `lipovka2005` |
| `dplus_h2_rate` | string | *(optional)* `"constant"` (1.6e-9 cm³ s⁻¹), `"langevin"` (2.1e-9) or `"faure2024"` (1.5e-9) when `PRIM_DPLUS_H2_RATE` chooses it; absent = `ga08`, the Glover & Abel (2008) No. 39 fit ([parameters.md](parameters.md)) |
| `h2heat_cascade` | string | *(optional)* sub-options and the sha256 of the tables (`split=...; grain=...; ...; tables=<sha256>`) when `PRIM_H2HEAT_NCR=cascade` (the default); absent otherwise |
| `network` | string | Full: `"zero_metal N_sp=23 N_react=140"`; minimal: `"zero_metal_minimal N_sp=15 N_react=33 (...)"` |
| `units_density` | string | `"cm^-3 (nH), g/cm^3 (rho)"` |
| `units_cooling` | string | `"erg g^-1 s^-1"` |
| `units_time` | string | `"s"` |
| `units_length` | string | `"cm"` |
| `units_B` | string | `"G"` |
| `exit_code` | int | Why the run stopped: `0` normal (nH ceiling), `1` max_iter, `2` unused, `3` internal energy e ≤ 0, `4` NaN/Inf in nH, T or e, `5` `chem_full_step` returned `solver_failed`, `6` non-physical step.  See [Exit codes](#exit-codes) |
| `exit_message` | string | The same reason in words, e.g. `"Normal: nH reached nH_stop"` |
| `exit_step`, `exit_row_step`, `exit_nH`, `exit_T_K_prev`, `exit_T_K`, `exit_e_prev`, `exit_e` | int ×2, float64 ×5 | *(abnormal end only: `exit_code` ≠ 0)* The step that was judged, the step of the last output row (`0`: none; differs from `exit_step` only for `exit_code` = 5), and the state the loop held when it stopped: nH [cm⁻³], T before and after the step [K], specific internal energy e before and after the step [erg g⁻¹].  See [Exit codes](#exit-codes) |
| `conservation_rows` | int | Element/charge rows the projection is **configured** to enforce (`n_invariants`, read from the loaded table).  `0` = this network registers none.  ⚠ Not the number enforced on any given step — see below |
| `conservation_steps_total` | int | Steps whose chemistry solve succeeded.  ⚠ Counted right after the kernel, so a step whose later thermodynamic update fails (`exit_code` = 3) is still included; `0` means the run solved nothing |
| `conservation_steps_projected` | int | Of those, the steps whose every accepted internal step was projected (equals `conservation_steps_total` in a completed run) |
| `conservation_first_unprojected_step` | int | Step index of the first unprojected step; `-1` = every step was projected |
| `conservation_first_unprojected_nH` | float64 | Density [cm⁻³] that same step entered with; `-1.0` = every step was projected |


**Reading the `conservation_*` attributes.** They report whether the element /
charge projection (`solve/conservation.h`) ran, which the abundances themselves
do not show. Within `chem_full_step` an internal step whose projection declines,
or would move an abundance by more than its error weight, is rejected and retried;
a call that cannot complete returns `solver_failed`, and the run ends with
`exit_code` = 5. A completed call has projected every internal step it accepted.

Read the counts together with `conservation_rows`:

| `conservation_rows` | projected / total | Meaning |
|---|---|---|
| `> 0` | `N / N` | Every step was projected. Expected |
| `0` | — | The table carries no invariant rows, so every call fails and the run ends with `exit_code` = 5 on its first step. Not expected for the shipped tables (5 / 5 / 9 / 11 rows) |
| `> 0` | anything below `N / N` | ⚠ Not produced by a completed call; start at `conservation_first_unprojected_nH` |

⚠ **`conservation_rows` counts configured rows, not rows enforced on a step.**
The projection weights each species by its own abundance, so a row whose carrier
species are all zero contributes nothing and is dropped from that step's solve.
Dropping it is correct — there is nothing to conserve and nothing owed — and the
step still counts as projected. So `conservation_rows = 11` together with
`projected = total` asserts that the projection ran on every step, not that eleven
rows carried a non-zero total on every step.

Treat these diagnostics as optional when reading older files. They are
available in version 3 and in some version 2 files.

### Datasets

All datasets are 1-D with shape `(N_rows,)` and dtype `float64`, except `step`
(int32) and `y` (float64; full: `(N_rows, 23)`, minimal: `(N_rows, 15)`).

One row is written every `PRIM_OUTPUT_STRIDE` steps (default: 10).

| Dataset | Shape | Description |
|---|---|---|
| `step` | (N_rows,) int32 | Integration step number |
| `y` | (N_rows, 23) full / (N_rows, 15) minimal | Species abundances [dimensionless, / nH].  Attribute `species` lists names (see below) |
| `nH` | (N_rows,) | H number density [cm⁻³] |
| `T_K` | (N_rows,) | Gas temperature [K] |
| `rho` | (N_rows,) | Mass density [g cm⁻³] |
| `Lambda_net` | (N_rows,) | Net cooling Λ_line + Λ_cnt + Λ_ch − Γ_CR [erg g⁻¹ s⁻¹] |
| `Lambda_line` | (N_rows,) | Total line cooling (H₂ + HD + Ly-α) |
| `Lambda_cnt` | (N_rows,) | Continuum cooling; equal to `Lambda_gas` (no dust in this network) |
| `Lambda_chem` | (N_rows,) | Chemical (endothermic) cooling |
| `Lambda_gas` | (N_rows,) | Gas continuum cooling: under `abundances` and `abundances_tau` H and H⁻ free–bound and free–free and H₂–H₂ and H₂–He collision-induced emission, under `lte_table` the tabulated mean opacity (docs/physics §6.1.7) |
| `Lambda_Lya` | (N_rows,) | Lyman-alpha cooling |
| `Lambda_H2` | (N_rows,) | H₂ line cooling |
| `Lambda_HD` | (N_rows,) | HD line cooling |
| `Gamma_CR` | (N_rows,) | CR ionization heating |
| `Gamma_cmp` | (N_rows,) | Compressional heating p/ρ/t_eff |
| `t_ff` | (N_rows,) | True free-fall time [s]  (= t_eff / f_ret) |
| `t_cool` | (N_rows,) | Cooling time e/\|Λ_net\| [s] |
| `t_chem` | (N_rows,) | Chemistry timescale min_i(y_i/\|Δy_i/Δt\|) [s] |
| `tau_cnt` | (N_rows,) | Continuum optical depth used at the step's end state (`cnt_column = rho*lambda_J/2`, the one-sided column, times the opacity; under `abundances_tau` 0 where its bound is below 10⁻⁵ and weighted up to 10⁻⁴, see docs/physics §6.1.7) |
| `lambda_J` | (N_rows,) | Jeans length [cm] |
| `M_J` | (N_rows,) | Jeans mass [g], (π/6) ρ λ_J³, the mass of a sphere of diameter `lambda_J` (see [Definition of `M_J` and `B_cr`](#definition-of-m_j-and-b_cr)) |
| `B_cr` | (N_rows,) | Critical magnetic field [G], (4π G M_J ρ / λ_J)^½ (see [Definition of `M_J` and `B_cr`](#definition-of-m_j-and-b_cr)) |
| `y_plus` | (N_rows,) | Total positive charge fraction |
| `y_minus` | (N_rows,) | Total negative charge fraction |
| `charge_imbal` | (N_rows,) | \|y⁺ − y⁻\| / (y⁺ + y⁻) |

### Species order (`y` dataset, zero-metal network)

For full primordial, `y` stores all 23 species below.
For minimal primordial, `y` stores 15 compact-network species in this order:
H, H2, e-, H+, H2+, H3+, H-, He, He+, D, HD, D+, Li, LiH, Li+.

`y.attrs["species"]` contains a comma-separated list that matches the
actual columns of `y`:

- Full (23 species):

```
H, H2, e-, H+, H2+, H3+, H-, He, He+, He++, HeH+,
D, HD, D+, HD+, D-, Li, LiH, Li+, Li-, LiH+, Li++, Li+++
```

- Minimal (15 species):

```
H, H2, e-, H+, H2+, H3+, H-, He, He+, D, HD, D+, Li, LiH, Li+
```

Index 0 → H, index 1 → H₂, index 2 → e⁻, …

---

## `metal_collapse` — metal-grain network

### Root attributes

| Attribute | Type | Description |
|---|---|---|
| `schema_version` | int | Output schema version (currently `3`; see [Schema version](#schema-version)) |
| `zeta_sra_cgs` | float64 | Effective short-lived radionuclide ionization rate [s⁻¹] (Nakauchi et al. 2021, p. 3397, eq. 14) |
| `zeta_lra_cgs` | float64 | Effective long-lived radionuclide ionization rate [s⁻¹], including the metallicity factor (Nakauchi et al. 2021, p. 3397, eq. 13) |
| `f_ret` | float64 | Free-fall retardation factor.  When a step-function table is used this is the **initial** (first row) value |
| `f_ret_table` | string | *(optional)* Path to the f_ret step-function table file.  Present only when `METAL_FRET_TABLE` was set |
| `ff_collapse_mode` | string | *(optional)* `"gamma"` when `METAL_FF_GAMMA=1`; absent otherwise |
| `ff_gamma_source` | string | *(optional, `METAL_FF_GAMMA=1` only)* `"adiabatic"` or `"effective"`, the γ in the collapse factor (`METAL_FF_GAMMA_SOURCE`); a missing attribute means `adiabatic`.  With `effective` the file also holds the `ff_gamma_*` attributes and the datasets `t`, `t_eff`, `gamma_eff`, `f_gamma` ([parameters.md](parameters.md#gamma-dependent-collapse-factor-prim_ff_gamma-metal_ff_gamma)) |
| `zred` | float64 | Cosmological redshift z (0.0 if not set) |
| `T_rad` | float64 | CMB radiation temperature [K] |
| `J_LW21` | float64 | Lyman-Werner intensity J₂₁ [10⁻²¹ erg/s/cm²/Hz/sr].  `0.0` = no LW field |
| `zeta_X` | float64 | X-ray primary HI photoionization rate ζ_X [s⁻¹].  `0.0` = no X-ray field.  Present only when compiled with `-DARCHE_XRAY=ON` |
| `E_X_eV` | float64 | Representative X-ray photon energy E_X [eV] used for Beer-Lambert shielding cross-section.  Present only when compiled with `-DARCHE_XRAY=ON` |
| `ic_T_K0` | float64 | Initial gas temperature [K] used for this run (default 100.0) |
| `ic_y_e0` | float64 | Initial electron fraction y(e⁻) = y(H⁺) (default 1e-4) |
| `ic_y_H2` | float64 | Initial H₂ fraction (default 6e-7) |
| `ic_y_HD` | float64 | Initial HD fraction (default 4e-10) |
| `ic_y_He` | float64 | *(optional)* Initial He/H number ratio, only when `METAL_YHE` set it off the abundance preset's 8.33e-2; absent = 8.33e-2 |
| `mass_per_h` | string | *(optional)* `"composition (...)"` when `METAL_MASS_PER_H=composition`: m_H = m_p Σ_i A_i y_i, also in the `rho` dataset and every per-mass quantity ([parameters.md](parameters.md#mass-per-h-nucleus-prim_mass_per_h-metal_mass_per_h)); absent = constant, m_H = (1 + 4 × 8.33e-2) m_p |
| `h2heat_ncr` | string | *(optional)* `"<name> (<formula and source>)"` when `METAL_H2HEAT_NCR` is not `omukai2000`, the default `cascade` included ([parameters.md](parameters.md#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr)); absent = `omukai2000` |
| `grain_balance` | string | *(optional)* `"<name> (<balance and source>)"` when `METAL_GRAIN_BALANCE` is not `tgas_field`, the default `emitter_field` included ([parameters.md](parameters.md#grain-energy-balance-metal_grain_balance)); absent = `tgas_field` |
| `cont_emission` | string | *(optional)* `"abundances_tau"` when `METAL_CONT_EMISSION=abundances_tau`: gas continuum at the cell's abundances with grey dust ([physics §6.2.7](physics/06_cooling_heating.md#627-gas-continuum-with-grey-dust)); absent = `lte_table`, the default |
| `cont_escape` | string | `"step"` or `"smooth"` (`METAL_CONT_ESCAPE`); written for the abundance mixture or an explicitly selected step law. Absence with the LTE table means step. |
| `photo_reverse_field` | string | *(optional)* `"mix (<formula>)"` when `METAL_PHOTO_REVERSE_FIELD=mix`, the default ([parameters.md](parameters.md#photon-reverse-field-metal_photo_reverse_field)); absent = `tgas` |
| `lw_spectrum` | string | *(optional)* `"<shape> (<J_nu, T_bb, Hm_photodetach>)"` when `METAL_LW_SPECTRUM` is not `flat` ([parameters.md](parameters.md#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum)); absent = `flat` |
| `Hm_photodetach` | float64 | *(optional)* H⁻ photodetachment factor F of `METAL_LW_SPECTRUM` (k_H⁻ = 1.1e-10 J_LW21 F s⁻¹), with `lw_spectrum`; absent = 1 |
| `lw_cross_shield` | string | *(optional)* `"none"` when `METAL_LW_CROSS_SHIELD=none`; absent = `wg11` |
| `photo_reverse_levels` | string | *(optional)* `"lte"` when `METAL_PHOTO_REVERSE_LEVELS=lte`; absent = `populations` |
| `hd_cooling` | string | `"ncr"` (default) or `"lipovka2005"` (`METAL_HD_COOLING`), written for every choice; a missing attribute means `lipovka2005` |
| `dplus_h2_rate` | string | *(optional)* `"constant"`, `"langevin"` or `"faure2024"` (`METAL_DPLUS_H2_RATE`); absent = `ga08` |
| `h2heat_cascade` | string | *(optional)* sub-options and the sha256 of the tables (`split=...; grain=...; ...; tables=<sha256>`) when `METAL_H2HEAT_NCR=cascade` (the default); absent otherwise |
| `water_chain_rates` | string | *(optional)* `"rate22 (...)"` when `METAL_WATER_CHAIN_RATES=rate22`, the UMIST RATE22 coefficients of reactions 348, 377, 410 ([parameters.md](parameters.md#water-chain-ion-reactions-metal_water_chain_rates)); absent = `default` |
| `fs_collision_coef` | string | *(optional)* the five O I / C I collision-coefficient choices with their sources (`oi_h=<name> (<source>); ci_h=...; h2=...; electron=...; he=...`) when one of `METAL_OI_H_COEF`, `METAL_CI_H_COEF`, `METAL_FS_H2_COEF`, `METAL_FS_ELECTRON_COEF`, `METAL_FS_HE` is not the default ([parameters.md](parameters.md#o-i-and-c-i-fine-structure-collision-coefficients)); absent = every default |
| `network` | string | Full: `"metal_grain N_sp=95 N_react=1200"`; minimal: `"metal_grain_minimal N_sp=44 N_react=113 (...)"` |
| `exit_code` | int | Why the run stopped: `0` normal (nH ceiling), `1` max_iter, `2` unused, `3` internal energy e ≤ 0, `4` NaN/Inf in nH, T or e, `5` `chem_full_step` returned `solver_failed`, `6` non-physical step.  See [Exit codes](#exit-codes) |
| `exit_message` | string | The same reason in words, e.g. `"Normal: nH reached nH_stop"` |
| `exit_step`, `exit_row_step`, `exit_nH`, `exit_T_K_prev`, `exit_T_K`, `exit_e_prev`, `exit_e` | int ×2, float64 ×5 | *(abnormal end only: `exit_code` ≠ 0)* The step that was judged, the step of the last output row (`0`: none; differs from `exit_step` only for `exit_code` = 5), and the state the loop held when it stopped: nH [cm⁻³], T before and after the step [K], specific internal energy e before and after the step [erg g⁻¹].  See [Exit codes](#exit-codes) |
| `conservation_rows` | int | Element/charge rows the projection is **configured** to enforce (`n_invariants`, read from the loaded table).  `0` = this network registers none.  ⚠ Not the number enforced on any given step — see below |
| `conservation_steps_total` | int | Steps whose chemistry solve succeeded.  ⚠ Counted right after the kernel, so a step whose later thermodynamic update fails (`exit_code` = 3) is still included; `0` means the run solved nothing |
| `conservation_steps_projected` | int | Of those, the steps whose every accepted internal step was projected (equals `conservation_steps_total` in a completed run) |
| `conservation_first_unprojected_step` | int | Step index of the first unprojected step; `-1` = every step was projected |
| `conservation_first_unprojected_nH` | float64 | Density [cm⁻³] that same step entered with; `-1.0` = every step was projected |

See [`prim_collapse` root attributes](#root-attributes) for how to read the
`conservation_*` group.

### Datasets

One row is written every `METAL_OUTPUT_STRIDE` steps (default: 10).

| Dataset | Shape | Description |
|---|---|---|
| `step` | (N_rows,) int32 | Integration step number |
| `y` | (N_rows, 95) full / (N_rows, 44) minimal | Species abundances [/ nH].  Attribute `species` lists names (see below) |
| `nH` | (N_rows,) | H number density [cm⁻³] |
| `T_K` | (N_rows,) | Gas temperature [K] |
| `T_gr_K` | (N_rows,) | Grain temperature [K] |
| `rho` | (N_rows,) | Mass density [g cm⁻³] |
| `Lambda_net` | (N_rows,) | Net cooling [erg g⁻¹ s⁻¹] |
| `Lambda_line` | (N_rows,) | Total line cooling |
| `Lambda_cnt` | (N_rows,) | Total continuum cooling (grain + gas) |
| `Lambda_gr` | (N_rows,) | Grain continuum cooling; under `abundances_tau` the escaping emission less the net transfer X of the next row |
| `Lambda_gas` | (N_rows,) | Gas continuum cooling: under `lte_table` (default) the tabulated mean opacity, under `abundances_tau` the escaping emission of the six processes of docs/physics §6.1.7 plus X, the net radiative transfer from the gas to the grains ([§6.2.7](physics/06_cooling_heating.md#627-gas-continuum-with-grey-dust)) |
| `Lambda_chem` | (N_rows,) | Chemical cooling |
| `Gamma_cmp` | (N_rows,) | Compressional heating |
| `Lambda_H2` | (N_rows,) | H₂ line cooling |
| `Lambda_HD` | (N_rows,) | HD line cooling |
| `Lambda_Lya` | (N_rows,) | Lyman-alpha cooling |
| `Lambda_CO` | (N_rows,) | CO line cooling |
| `Lambda_OH` | (N_rows,) | OH line cooling |
| `Lambda_H2O` | (N_rows,) | H₂O line cooling |
| `Lambda_CII` | (N_rows,) | C II line cooling |
| `Lambda_CI` | (N_rows,) | C I line cooling |
| `Lambda_OI` | (N_rows,) | O I line cooling |
| `Gamma_CR` | (N_rows,) | CR ionization heating |
| `t_ff` | (N_rows,) | True free-fall time [s] |
| `t_cool` | (N_rows,) | Cooling time [s] |
| `t_chem` | (N_rows,) | Chemistry timescale [s] |
| `tau_cnt` | (N_rows,) | Continuum optical depth at the step's end state. With `cont_emission = abundances_tau`, the one-sided column multiplies the geometric mean of the mixed Planck and Rosseland opacities after the thin gate. See [gas continuum with grey dust](physics/06_cooling_heating.md#627-gas-continuum-with-grey-dust). |
| `lambda_J` | (N_rows,) | Jeans length [cm] |
| `M_J` | (N_rows,) | Jeans mass [g], (π/6) ρ λ_J³, the mass of a sphere of diameter `lambda_J` (see [Definition of `M_J` and `B_cr`](#definition-of-m_j-and-b_cr)) |
| `B_cr` | (N_rows,) | Critical magnetic field [G], (4π G M_J ρ / λ_J)^½ (see [Definition of `M_J` and `B_cr`](#definition-of-m_j-and-b_cr)) |
| `y_plus` | (N_rows,) | Total positive charge fraction |
| `y_minus` | (N_rows,) | Total negative charge fraction |
| `charge_imbal` | (N_rows,) | \|y⁺ − y⁻\| / (y⁺ + y⁻) |

### Species order (`y` dataset, metal-grain network)

`y.attrs["species"]` contains a comma-separated list matching the actual columns
of `y`. For the full 95-species order see
[`api_reference.md` §3.3](api_reference.md); the app writes the dust reservoirs
as `C(s)` `O(s)` `Mg(s)` `Na(s)` `K(s)` `Gr_v`. The minimal model stores 44
compact-network species in this order:

```
H, H2, e-, H+, H2+, H3+, H-, He, He+, D, HD, D+,
C, CH, CH2, C+, O, O2, OH, CO, H2O, HCO, O+, OH+, H2O+, HCO+, H3O+,
Li, Li+, Mg, Mg+, Gr, Gr+, Gr-, Gr2-,
O(gr), OH(gr), CO(gr), H2O(gr), C(gr),
C(s), O(s), Mg(s), Gr_v
```

Index 0 → H, index 1 → H₂, index 2 → e⁻, …  (see [`api_reference.md`
§3.4](api_reference.md) for the matching `metal_grain_minimal::Sp` enum.)

---

---

## Resampled CSV output (`resample_collapse.py`)

`tools/resample_collapse.py` reads an HDF5 file and resamples physical quantities
onto a uniform log₁₀(nH) grid, writing a CSV table.
See [`tools/resample_collapse.md`](../tools/resample_collapse.md) for the full CLI reference.

### File naming

```
resample_collapse_CR<cr_tag>[_fret<fret_tag>][_z<zred_tag>].csv          # prim
resample_collapse_CR<cr_tag>_Z<z_tag>[_fret<fret_tag>][_z<zred_tag>].csv # metal
```

The file name mirrors the input HDF5 stem with a `resample_` prefix.

### CSV format

```
# resample_collapse.py output
# species: H,H2,e-,...
# NaN = empty bin (no data points)
log10_nH,T_K,Lambda_net,y_0,y_1,...,y_N
-1.750000,2.726000e+01,1.234567e-20,...
...
```

Lines beginning with `#` are header comments.  The fourth `#` line is the
column-name row (no leading `#`).

### Output columns

| Column | Description | Averaging |
|---|---|---|
| `log10_nH` | Bin centre in log₁₀(nH [cm⁻³]) | — (grid index) |
| `T_K` | Gas temperature [K] | log-average |
| `T_gr_K` | Grain temperature [K] (metal only) | log-average |
| `Lambda_net` | Net cooling rate [erg g⁻¹ s⁻¹] | arithmetic mean |
| `y_0` … `y_N` | Species abundances (prim: N=22, metal: N=88) | log-average |

Empty bins (no data points in range) are written as `NaN`.

### Averaging conventions

| Method | Formula | Used for |
|---|---|---|
| `log_avg` | 10^(mean(log₁₀(x))) for x > 0; NaN if all ≤ 0 | T_K, T_gr_K, species |
| `lin_avg` | mean(x) | Lambda_net (signed/zero-capable) |

The mapping is defined in the `AVG_FUNCS` dict in the script and can be
customised by editing that dict.

---

## Reading HDF5 output with Python

```python
import h5py
import numpy as np

with h5py.File("results/prim/h5/collapse_CR1e-17.h5", "r") as f:
    # Scalar attributes
    zeta0 = f.attrs["zeta0_cgs"]
    f_ret = f.attrs["f_ret"]

    # 1-D arrays
    nH   = f["nH"][:]
    T_K   = f["T_K"][:]
    Lnet  = f["Lambda_net"][:]

    # Species abundances: shape (N_rows, 23)
    y         = f["y"][:]
    species   = f["y"].attrs["species"].split(",")
    idx_H2    = species.index("H2")
    y_H2      = y[:, idx_H2]
```
