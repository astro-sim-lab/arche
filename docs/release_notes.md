# Release notes

## 2.1.0

ARCHE 2.1.0 revises the thermal and chemical model (column densities, internal energy,
gas continuum, H₂ formation heating, grain energy balance, HD cooling, partition
functions, excited hydrogen and many rate coefficients), adds integrators, model options
and a single-precision interface for host codes, and documents the physics and the
numerical methods with their sources. The defaults follow the revised model, so the
results of default runs change. Host codes must be rebuilt, and some must change what
they pass (see "Updating from 2.0.1").

### Output changes from 2.0.1

The largest difference in T between 2.1.0 and 2.0.1 at the same n_H, with the default
settings of each version, in one-zone collapses of the full networks from
n_H = 0.1 to 10²¹ cm⁻³, where runs of 2.1.0 stop by default:

| Gas | Conditions | log₁₀ T(2.1.0) − log₁₀ T(2.0.1) | n_H [cm⁻³] | Main cause |
|---|---|---|---|---|
| Primordial | z = 20 | −0.09 | 10²¹ | one-sided columns |
| Primordial | ζ₀ = 10⁻¹⁷ s⁻¹, f_ret = 3, z = 0 | +0.1 | 3 × 10¹ | HD cooling |
| Primordial | z = 20, f_ret = 0.35 (0.1 from 10⁹ cm⁻³) | +0.1 | 4 × 10¹¹ | excited hydrogen |
| Primordial | z = 20, J_LW21 = 10³ | +1 | 10⁴ | excited hydrogen |
| Z = 10⁻⁴ Z☉ | z = 0 | +0.4 | 10¹⁰ | grain energy balance |
| Z = 10⁻³ Z☉ | z = 0 | +0.4 | 10⁸ | H₂ formation heating, grain energy balance |
| Z = 1 Z☉ | z = 0 | +0.3 | 5 × 10¹ | H₂ formation heating |
| Z = 10⁻³ Z☉ | ζ₀ = 10⁻¹⁷ s⁻¹, z = 0 | +0.4 | 10⁸ | H₂ formation heating, grain energy balance |
| Z = 1 Z☉ | ζ₀ = 10⁻¹⁷ s⁻¹, z = 0 | −0.2 | 6 × 10¹¹ | one-sided columns |
| Z = 10⁻³ Z☉ | J_LW21 = 10⁵, z = 0 | +2 | 3 × 10⁴ | grain energy balance, photon reverse field |

ζ₀ = 0, J_LW21 = 0 and f_ret = 1 where not given. Up to 10²³ cm⁻³ only the first row
changes (−0.2 at 10²³ cm⁻³). In primordial gas (z = 20, flat
spectrum) the J_LW21 above which H₂ does not cool the gas falls from ~2 × 10³ to
~6.5 × 10².

The entries below give the size of each change alone, so they do not add up to the table.

### Updating from 2.0.1

1. Rebuild every C and C++ host against the 2.1.0 headers and `libarche.a`. The C structs
   grew (`ArcheChemParams` 152 → 256 bytes, `ArcheChemShielding` 112 → 120,
   `ArcheChemFullRates` 368 → 376, `ArcheMagneticDiffusivities` 16 → 24). Nothing reports
   an object compiled against the old header: `find_package(arche 2.0)` accepts 2.1.0.
2. Use the files of `data/` that come with this version. The partition functions of H₃⁺ and
   CH₃ in them changed, and a file of 2.0.1 is read without an error.
3. Pass one-sided columns in `ChemShielding::Nc_*` and `cnt_column`: half of the columns
   over the full shielding length.
4. Convert between T and the specific internal energy with `model_e_from_T` and
   `model_T_from_e`; e is no longer k_B T / ((γ − 1) μ m_p).
5. Call `arche_chem_params_init()` before you set fields. In a zeroed `ArcheChemParams`
   several choices take the value 0, which is the model of 2.0.1 and not the default.
6. Collapse runs: they stop at n_H = 10²¹ cm⁻³ by default, not 10²³ cm⁻³ (set
   `PRIM_XNH_STOP=1e23` or `METAL_XNH_STOP=1e23` for the earlier end); settings that were
   read in part or ignored now stop the run ("Invalid settings"); `METAL_SRA_RATE` and `METAL_LRA_RATE` replace the default
   contribution instead of adding to it; `M_J` and `B_cr` have a new definition; the output
   has `schema_version` 3.
7. Regenerate stored reference outputs. These settings restore single choices of 2.0.1, but
   all of them together do not restore its output: `COMMON_H2HEAT_NCR=omukai2000`;
   `HD_COOLING=lipovka2005`, `LW_CROSS_SHIELD=none` and `PHOTO_REVERSE_LEVELS=lte`, each with
   the prefix `PRIM_` or `METAL_`; `PRIM_CONT_EMISSION=lte_table` and `PRIM_CONT_ESCAPE=step`;
   `METAL_GRAIN_BALANCE=tgas_field` and `METAL_PHOTO_REVERSE_FIELD=tgas`.

### Known limitations

- The minimal networks are not reliable in a Lyman–Werner field: they omit reactions that
  matter there, among them the collisional ionization of H, and H₂ cooling starts at another
  density or J_LW21. log₁₀ T then differs from that of the full networks by up to ~1 in
  primordial gas (z = 20, J_LW21 = 30–600) and ~2 at Z = 10⁻³ Z☉ (J_LW21 ≥ 10²) without cosmic
  rays, and by up to ~0.1 and ~1 at ζ₀ = 10⁻¹⁷ s⁻¹. Use the full networks for J_LW21 > 0.
- The metal models still take the gas continuum from a table for LTE abundances;
  `METAL_CONT_EMISSION=abundances_tau` uses the abundances of the cell.
- Fast-math is not supported in host code that includes the kernel headers: the results
  change. Compile it without `-ffast-math`, and with `-fp-model=precise` for `icx` / `icpx`.
  The headers warn, except for `icx` with `-fp-model=precise -ffinite-math-only`, which
  also removes the NaN and Inf checks
  ([host flags](getting_started.md#floating-point-flags-of-the-host--ffast-math-icx)).

### Corrections after the first publication

2.1.0 was corrected after its first publication, with the same version number. A copy without
`saha_unsolved_attempts` in `src/include/core/state.h` is an earlier one: update it and
rebuild C++ hosts (`SolveStatus` has a new last field; the C API does not change). The results
change most with J_LW21 > 0.

The corrections are the exponent of the H₂ self-shielding ("H₂ self-shielding" below) and the
entries of this section. Each entry gives the size of its change alone, from the 2.1.0
before it.

#### Reverse rates of the deuterium rows with the populations of the excited levels

- The reverses of HD⁺ + e → H + D, D⁺ + D⁻ → 2D, H⁺ + D⁻ → H + D and D⁺ + H⁻ → D + H (rows 62,
  64, 65 and 82) carry the weights of their hydrogen counterparts (rows 15 and 17, "Reverse
  rates with the populations of excited hydrogen" below). They still assumed LTE
  populations, which in a Lyman–Werner field ionized low-density hydrogen through deuterium
  ([physics, Chapter 3 §3.1.2](physics/03_primordial_network.md#312-detailed-balance)).
- In the full networks H₂ cooling fails at lower J_LW21 or starts at higher density. J_crit of
  primordial gas (z = 20, flat spectrum) falls by ~25 %, to J_LW21 ~ 650, and by less than 1 %
  at ζ₀ = 10⁻¹⁶ s⁻¹. Near the onset of cooling log₁₀ T at the same n_H rises by up to ~1
  (primordial, J_LW21 = 10²–8 × 10²; Z = 10⁻³ Z☉, J_LW21 = 10²–10⁵) without cosmic rays and by
  up to ~0.6 at ζ₀ = 10⁻¹⁷ s⁻¹ (Z = 10⁻³ Z☉, J_LW21 = 10⁵, n_H ~ 10⁵ cm⁻³). Without a field T
  changes by less than 10⁻⁵. The minimal networks do not have these rows.

#### H⁻ free–free and H₂ collision-induced emission

- The thin emission at the cell's abundances (`abundances`, `abundances_tau`) of H⁻
  free–free, H₂–H₂ and H₂–He is taken from the Planck means of their absorption (John 1988;
  HITRAN CIA). The H⁻ free–free fit used before counted the stimulated emission twice; the
  emission rises by a factor of ~1.6 above 1000 K. The collision-induced fits did not match
  the absorption: at 700–3500 K the H₂–He emission rises and the H₂–H₂ emission falls by up
  to ~30 % each, and by more above.
- Outside the 1400–10 080 K of John's fit the H⁻ free–free absorption is continued by the
  scaling of a constant e–H cross section below and by the polynomial itself above
  (`docs/physics/06_cooling_heating.md` §6.1.7). The old continuation was too large by a
  factor of ~3000 at 100 K.
- Primordial gas in a Lyman–Werner field turns to H₂ cooling more easily. J_crit rises by less
  than 0.2 % without cosmic rays and by ~10 % at ζ₀ = 10⁻¹⁵ s⁻¹ (f_ret = 1); the stronger
  field above which slow collapses (f_ret = 3–10, J_LW21 ~ 10⁵–10⁷) turn to H₂ cooling below
  n_H = 10⁹ cm⁻³ falls by ~10 %. Near these fields log₁₀ T at the same n_H falls by up to ~1
  (n_H ≳ 10⁴ cm⁻³). Elsewhere it changes by up to ~0.2, and without a field by up to ~0.03,
  y(e⁻) by a factor of up to ~10 (n_H ~ 10¹⁸ cm⁻³). The metal models keep their results with
  their default `lte_table` (full network: up to rounding, at most ~1e-6 in log₁₀ T, on builds
  with fused multiply-add).

#### Cosmic-ray desorption from grains (full metal model)

- In `Nakauchi2021` the 21 cosmic-ray desorption rows (surface rows 131–151) used the rate
  coefficient of the row three numbers lower, in all versions from 0.1.0 on; each row
  now uses its own ([Table 5.1](physics/05_grains.md#52-implementation-reaction-tables)).
- In one-zone collapses log₁₀ T at the same n_H changes by up to ~0.1 (Z ≥ 10⁻² Z☉,
  f_ret = 10, n_H ~ 10²–10⁴ cm⁻³) and y(HCO(p)) by up to a factor of ~10 (Z = 10⁻⁴ Z☉,
  n_H ~ 4×10⁷ cm⁻³). The minimal and the primordial networks do not change.

#### Photo reverses on the column of the continuum cooling

- The photoionization, photodetachment and photodissociation by the continuum of the cell
  (the reverses of the photon-emitting reactions) take their optical depth on
  `ChemShielding::cnt_column`, as the cooling and the grain temperature do; they used
  ρλ_J/2 whatever the host passed. With `cnt_column = 0` they are now 0.
- Output changes for hosts that pass another column: with 10 × ρλ_J/2, y(e⁻) falls by up to
  a factor of ~20 and log₁₀ T by ~0.07 (primordial gas, z = 20, f_ret = 0.1,
  n_H ~ 10¹⁵ cm⁻³). The collapse applications pass ρλ_J/2: log₁₀ T changes by at most
  ~2e-4 (minimal metal network, Z = 10⁻⁵ Z☉, n_H ~ 10¹¹ cm⁻³).

#### Li²⁺ recombination and the charge of HOCO⁺

- Li²⁺ + e⁻ → Li⁺ + γ (row 121; metal row 821) is the sum of the radiative and dielectronic
  recombination of Lepp et al. (2002). The radiative term was missing, and the
  dielectronic term had exp(−T/9.23e5 K) in place of exp(−9.23e5 K/T): the rate was too
  high by a factor of ~1000 at 1000 K and ~90 at 10⁵ K, and ~20 times too low at 3×10⁶ K.
- The charge balance of the Saha composition of the full metal network counts HOCO⁺.
- In one-zone collapses of the full networks log₁₀ T changes by at most ~3e-5 (Z = 10⁻⁵ Z☉,
  n_H ~ 10¹¹ cm⁻³, where a grain component evaporates) and the abundances by up to
  ~0.01 dex (H at Z = Z☉, n_H ~ 2×10¹⁴ cm⁻³). The minimal networks do not change.

#### Saha regime only from 2000 K

- The Saha regime now also requires T ≥ 2000 K, where H₂ begins to dissociate. Before,
  it was used at every temperature above the threshold density (n_H > 10¹⁸ cm⁻³). In
  colder gas its assumption of equilibrium does not hold, and calls could end with
  `solver_failed` because the composition was not found. Such gas is now solved by the
  network ([Physics, §8.2.1](physics/08_saha_equilibrium.md#821-choice-of-regime)).
- Collapses that pass 10¹⁸ cm⁻³ below 2000 K (`f_ret` = 10 at Z ≤ 10⁻⁵ Z☉) change by
  ~2×10⁻⁷ in T. Their CO, H₂O and other C and O species change by up to order unity from
  there to ~2000 K. The others do not change.
- From 2000 K on, a step whose Saha composition is not found is also taken by the network;
  `SolveStatus::saha_unsolved_attempts` (C++ only) counts these attempts.
- The solver no longer returns a composition with wrong element totals at the limits of
  double precision (seen in the full primordial network at 144 K, n_H ~ 3×10²¹ cm⁻³).
- C++ hosts must be rebuilt (`SolveStatus` has a new last field). The C API does not change.

#### Newton matrix next to one monolayer of ice (full metal model)

- The differences that give the coverage part of the Jacobian no longer cross the kink of
  the coverage at one monolayer from below. Steps failed where the water ice is in balance
  just below one monolayer, and a call could need hundreds of sub-steps. The equations and
  the acceptance criteria are the same; log₁₀ T changes by less than 1e-7
  ([Numerics, §2.2.1](numerics/02_newton_and_linear.md#221-entries-of-the-newton-matrix)).

### Default models and results

#### Model defaults: H₂ formation heating, grain energy balance, photon reverse field

- Three defaults change, and the results of the default runs change with them:
  `ChemParams::h2heat_ncr` `Omukai2000` → `Cascade`
  (`PRIM_H2HEAT_NCR`, `METAL_H2HEAT_NCR`), `ChemParams::grain_balance`
  `TgasField` → `EmitterField` (`METAL_GRAIN_BALANCE`) and
  `ChemParams::photo_reverse_field` `Tgas` → `Mix`
  (`METAL_PHOTO_REVERSE_FIELD`).  `arche_chem_params_init()` follows
  (`ARCHE_H2HEAT_NCR_CASCADE`, `ARCHE_GRAIN_BALANCE_EMITTER_FIELD`,
  `ARCHE_PHOTO_REVERSE_FIELD_MIX`).
- Output, from the H₂ formation heating (`cascade` heats the gas also below the critical
  density) and from the grain energy balance (`tgas_field` took heat from the gas that no
  term of the model supplied):
  - metal gas is warmer by up to ~0.4 dex (Z = 10⁻⁵–10⁻³ Z☉, ζ₀ = 0): `cascade` at
    n_H ~ 10⁵–10⁸ cm⁻³, the grain energy balance at ~10⁷–10¹¹ cm⁻³;
  - cold gas at Z = 1 Z☉ is warmer by up to ~0.4 dex at n_H ≲ 10³ cm⁻³ (~10 → ~20 K with
    ζ₀ = 0), from `cascade`;
  - with a strong Lyman–Werner field it is warmer by up to ~2 dex (Z = 10⁻³ Z☉,
    J_LW21 ≥ 10³): it now stays at several 10³ K until H₂ cooling sets in;
  - with ζ₀ = 10⁻¹⁵ s⁻¹ it is warmer by up to ~1 dex at n_H ~ 0.1 cm⁻³ (Z ≥ 10⁻² Z☉),
    and colder by up to ~1 dex at n_H ~ 1–10 cm⁻³ (Z = 10⁻⁵–10⁻⁴ Z☉) and ~1.4 dex at
    ~1–10³ cm⁻³ (Z = 10⁻⁶ Z☉), from the photon reverse field;
  - primordial gas changes by ≲ 0.001 dex with ζ₀ = 0 and is warmer by up to ~0.2 dex
    with ζ₀ = 10⁻¹⁵ s⁻¹ (`cascade`).
- The earlier defaults stay selectable: `COMMON_H2HEAT_NCR=omukai2000`,
  `METAL_GRAIN_BALANCE=tgas_field`, `METAL_PHOTO_REVERSE_FIELD=tgas`.  They restore these three choices of 2.0.1; the
  other changes of this release still apply.
- A default run now writes the root attributes `h2heat_ncr`, `h2heat_cascade`
  and, for the metal models, `grain_balance` and `photo_reverse_field`.
- `prim_chem` and `metal_chem` keep the earlier choices.
- `cascade` keeps its last 16 steady states per thread, compared bit for bit
  with their inputs, so the abundance columns of the energy-row Jacobian that
  leave T, n(H) and n(H₂) unchanged do not solve the 15 × 15 system again.
  The output is the same bit for bit, whatever the order of the calls and the
  threads (`tests/api/api_thread_order`).  With it `cascade` adds of order 10 % to the
  time of a run with `omukai2000`.

#### One-sided column densities (default change)

- Every column density and continuum depth is one-sided, from the centre of
  the core (the sphere of diameter λ_J whose mass is `M_J`) to its edge: the
  shielding length is L_sh,X = min(λ_J/2, 3 v_D,X t_eff) instead of
  min(λ_J, 6 v_D,X t_eff) (Omukai 2001, eqs. B19–B20), and the continuum
  column is ρ λ_J/2 instead of ρ λ_J. This halves the columns of the H₂ and HD
  escape fractions, of the Lyman–Werner self- and cross-shielding (H₂, HD and
  H I), of the continuum depth (β_cont, the continuum attenuation of the lines
  and the grain temperature), of the photon factor of the photo reverses in
  the rate kernel, and of the cosmic-ray and X-ray attenuation. The escape
  fractions and the Lyman–Werner factors are fits for slabs as functions of
  the one-sided column (from a point outward, from the irradiated face). The
  metal-line optical depths take the same columns ("Line cooling" below). See
  [physics, Chapter 6 §6.1.2](physics/06_cooling_heating.md#612-column-densities-and-continuum-depth)
  and [Chapter 7 §7.1.1–§7.1.4](physics/07_external_irradiation.md).
- Library: `ChemShielding::Nc_*` and `cnt_column` (C ABI: `ArcheChemShielding`)
  are one-sided columns, taken as given by every process. A host that passed the
  columns over its full shielding length must now pass half of them. `prim_chem` and
  `metal_chem` pass one-sided columns too.
- Output:
  - With a Lyman–Werner field H₂ cooling starts at higher density, by ~0.2–0.6 dex in
    n_H, and T near that onset is higher by up to ~1.5 dex. J_crit of the primordial
    track (z = 20, flat spectrum) falls by ~0.2 dex, to J_LW21 ~ 500.
  - Where the continuum becomes optically thick (n_H ≳ 10¹² cm⁻³) T is lower by up to
    ~0.4 dex.
  - The H₂/HD escape columns change T by ≲ 0.06 dex, except at Z ~ 10⁻⁵ Z☉ with
    J_LW21 ≥ 10³, where the cooling after the three-body H₂ formation starts earlier
    (~0.4 dex in T).
  - The cosmic-ray attenuation and the photo-reverse depth change T by ≲ 0.002 dex.
    The X-ray attenuation (`ARCHE_XRAY` builds) was not measured.

#### Specific internal energy: the integral of the heat capacity (default change)

- The specific internal energy of the energy equation is now
  e = k_B [1.5 N' T + e_H2(T) y_H2] / m_H, the integral over T of the heat
  capacity at constant volume whose c_P / c_V is γ_ad, with e_H2 the internal
  energy of one H₂ molecule: 1.5 T, the rotational energy of the 1:3
  para/ortho mixture (each spin species measured from its lowest level, para
  K = 0 and ortho K = 1, so e → 0 as T → 0) and the vibrational energy
  ([physics, Chapter 2 §2.1.2–2.1.3](physics/02_thermodynamics.md)).  Earlier
  versions used the heat capacity times T, k_B T / ((γ_ad − 1) μ m_p).  Its
  de/dT exceeds the heat capacity where H₂ is rotationally or vibrationally
  excited (1.35 times at 100 K and 1.20 times at 2000 K in fully molecular
  gas), so with no cooling the gas heated more slowly than the adiabat
  d ln T / d ln ρ = γ_ad − 1.  No option keeps the earlier form.
- The collapse applications recover T from e with the inversion of the
  equation of state (the one of `model_T_from_e`), instead of
  T = e (γ_ad − 1) μ m_p / k_B with γ_ad at the previous T.  The metal
  application's floor T ≥ 1 K is the lower end of the inversion's bracket.
- New queries `model_e_from_T(c, T, m)` and, in the C ABI,
  `arche_model_e_from_T` and `arche_model_e_from_T_mass_per_h`: e(T) of the
  cell's composition.  `model_T_from_e` inverts the new e, so a host that
  formed e as k_B T / ((γ − 1) μ m_p) gets a higher T where H₂ is excited;
  convert with `model_e_from_T`.
- Output: T is higher by up to ~0.2 dex at Z = 10⁻⁴–1 Z☉ where fully molecular gas heats
  from ~50 K to 1500 K (n_H ~ 10¹⁴–10¹⁷ cm⁻³), and by ~0.1 dex at n_H = 10²³ cm⁻³ for
  Z ≤ 10⁻⁵ Z☉.  In primordial gas it is higher by ≲ 0.01 dex with f_ret = 1 and
  ≲ 0.06 dex with f_ret = 10 (n_H ≥ 10¹⁷ cm⁻³).
- New test `tests/eos_adiabatic`: with no cooling the collapse update follows
  the adiabat to first order in the density step, de/dT is the heat capacity
  of γ_ad to 1e-6, and e → 0 as T → 0.

#### Gas continuum of the models without grains (default change)

- Escape fraction: β_cont = 1/[(1 + τ_cont)(1 + τ_cont/10)] (Hirano & Yoshida
  2013, eq. 6) instead of the step form (1 for τ_cont ≤ 1, τ_cont⁻² above). New
  `ChemParams::cont_escape` (`ContEscape`): `model_default` (default: `smooth`
  for the models without grains, `step` for the grain models with
  `lte_table`, which refuse `smooth`), `smooth` or `step`; `step` gives the
  earlier results bit for bit.
- Emission and depth from the cell's abundances: the optically thin
  emission of six processes (H free–bound, H⁻ free–bound and H free–free from Matsukoba et
  al. 2019, App. A.1; H⁻ free–free, H₂–H₂ and H₂–He collision-induced from the Planck means
  of their absorption) and
  τ_cont = (κ_P κ_R)^½ × column from the Planck and Rosseland means at the
  cell's abundances (their App. A.2; `cooling/gas_opacity.h`), which also set
  the H₂/HD line attenuation and the photon reverses. New
  `ChemParams::cont_emission` (`ContEmission`): `model_default` (default:
  `abundances_tau` for the models without grains, `lte_table` for the grain
  models, which refuse the other two), `abundances_tau`, `abundances` (the
  emission alone, the depth from the table) or `lte_table` (the table for both;
  the earlier results bit for bit). Below n_H = 1e13 cm⁻³ the emission at the
  abundances counts the H free–bound term as the recombination cooling of the
  electrons' kinetic energy and credits 0.754 eV per H₂ formed through H⁻.
- Output of the primordial models (z = 20, ζ₀ = 0):
  - `smooth` raises T around n_H ~ 10¹⁶ cm⁻³, by up to ~300 K on free fall and ~900 K in
    fast compression (f_ret ≤ 0.1).
  - `abundances_tau` changes T by ≲ 0.02 dex on free fall. In fast compression T at
    10¹² cm⁻³ is higher by ~1000 K, and the drop of T where the table's opacity sets in
    (log₁₀ R = −5) is gone.
  - The primordial free fall costs ~10 % more than with `lte_table`.
  - See [`physics/06_cooling_heating.md`](physics/06_cooling_heating.md) §6.1.2 and
    §6.1.7.
- With `abundances_tau`, κ_R is evaluated only where an upper bound of the depth exceeds
  10⁻⁵ (a smooth band up to 10⁻⁴). `ChemFullRates::k_gas` is (κ_P κ_R)^½ at the end
  state of the call, and `tau_cnt` the depth used: 0 where the bound is below 10⁻⁵ (on
  the primordial free fall below n_H ~ 10¹¹ cm⁻³), so `tau_cnt` = `k_gas` × `cnt_column`
  holds only where the bound is ≥ 10⁻⁴.
- `prim_collapse` reads `PRIM_CONT_ESCAPE` and `PRIM_CONT_EMISSION` and always
  writes the root attributes `cont_escape` and `cont_emission` (absent in files of 2.0.1 =
  `step`, `lte_table`).
- C ABI: `ArcheChemParams::cont_emission` (offset 232;
  `ARCHE_CONT_EMISSION_LTE_TABLE` = 0, `_ABUNDANCES` = 1, `_MODEL_DEFAULT` = 2, `_ABUNDANCES_TAU` = 3) and
  `cont_escape` (236; `ARCHE_CONT_ESCAPE_STEP` = 0, `_SMOOTH` = 1,
  `_MODEL_DEFAULT` = 2). `arche_chem_params_init()` writes `MODEL_DEFAULT`; a
  host that fills the struct itself and leaves 0 gets `LTE_TABLE` and `STEP`.

#### HD line cooling between its low-density and LTE limits (default change)

- The HD cooling coefficient per molecule is
  L_HD = L_LTE [1 + (n_cr/n_H)^0.55]^(−1/0.55), n_cr = L_LTE/L_low, with L_LTE of
  Coppola, Lodi & Tennyson (2011, eq. 7) and L_low of Lipovka et al. (2005, eq. 5)
  above 181.87 K and of Galli & Palla (1998, eq. A.8) below. It never exceeds L_LTE and
  increases with n_H. Before, Lipovka et al. (2005) eq. 4 was used at every T, also
  below its range (100 K), where it exceeds the LTE value. The exponent 0.55 is
  fitted to eq. 4 at 100–10³ K and 1–10⁸ cm⁻³ (0.053 dex rms, 0.169 dex at most).
  Every model.
- New `ChemParams::hd_cooling` (`HdCooling`): `ncr` (default) or `lipovka2005`, the
  earlier results bit for bit; `PRIM_HD_COOLING` / `METAL_HD_COOLING` in the collapse
  applications, which write the root attribute `hd_cooling` in every file (absent =
  a file from before, `lipovka2005`).
- Output: gas that HD cools below 100 K is warmer. With ζ₀ = 10⁻¹⁷ s⁻¹ T is higher by up
  to ~0.2 dex at n_H ~ 10–10² cm⁻³ and its minimum by ~7 K; with ζ₀ = 0 T is higher by
  ≲ 0.07 dex. Collapses that stay above 100 K change by ≲ 0.01 dex. See
  [`physics/06_cooling_heating.md`](physics/06_cooling_heating.md) §6.1.4.
- C ABI: `ArcheChemParams::hd_cooling` (offset 248; `ARCHE_HD_COOLING_LIPOVKA2005` = 0,
  `_NCR` = 1). `arche_chem_params_init()` writes `NCR`; a host that fills the struct
  itself and leaves 0 gets `LIPOVKA2005`.

#### Line cooling

- The optical depths of the metal lines use the one-sided column, from the
  centre of the core to its edge: the C II, C I and O I fine-structure lines
  and the C II metastable line (Omukai 2000 eq. 13), and Ñ of the CO, OH and
  H₂O cooling tables (Omukai et al. 2010 §2.2.1). Before, the full column
  entered, twice the optical depth these sources define. Where the shielding
  length is velocity-limited (O, OH, H₂O and CO throughout the collapse
  applications at f_ret = 1), the depth is now the Sobolev depth. The
  collapse applications pass one-sided columns, which the library takes as
  given ("One-sided column densities" above). See
  [physics, Chapter 6 §6.1.2](physics/06_cooling_heating.md#612-column-densities-and-continuum-depth).
- New HD escape fraction (1 + N_HD/N_c)^−α, with α and log₁₀ N_c quintics in
  log₁₀ T over 10–10⁴ K (held at the edges; α = 0.28–1.07): a fit, within
  0.209 dex, to the escape fraction of an LTE slab of HD averaged line by line
  over the ExoMol HD line list of Amaral et al. (2019), with the lines weighted
  by their optically thin emission. Fukushima et al. (2018, App. B) fit a line
  average of the escape fractions of an LTE slab for H₂; with these definitions the H₂ line list reproduces their
  fit to 0.036 dex rms. It replaces a fit of unidentified source whose α turned
  negative above 6.8×10³ K. See [physics, Chapter 6](physics/06_cooling_heating.md)
  §6.1.4.
- Output: T is lower by ≲ 0.07 dex in metal gas and ≲ 0.03 dex in primordial gas (the
  latter from the HD escape fraction). At Z ~ 10⁻⁴ Z☉ the heating jump at
  n_H ~ 10⁷–10⁸ cm⁻³ moves to higher n_H by 0.1–0.2 dex.

#### H₂ cooling below the fit ranges

- Below the lower edge T_e of each H₂ cooling fit (the H, He, H⁺ and e⁻
  colliders: 10 K; H₂ and the LTE limit: 100 K) the fit is evaluated at T_e and
  multiplied by exp[−θ (1/T − 1/T_e)], θ = 509.85 K the energy of the J = 2 → 0
  transition, instead of being held at its edge value; the rate is 0 where this
  factor underflows (T ≲ 0.7 K). The held values made the CMB term
  Λ_H₂(T_rad) the 100 K value for any T_rad < 100 K, which cancelled the H₂
  cooling of gas at T ≤ 100 K. The rotational share of `h2heat_ncr = Cascade`
  keeps the held values. Every model. See
  [`physics/06_cooling_heating.md`](physics/06_cooling_heating.md) §6.2.2.
- Output of this item and the three-body HD formation above: on the primordial free fall
  T changes by ≲ 0.001 dex. In slow compression (f_ret = 30, z = 20), where the
  three-body HD formation acts, T is higher by up to ~0.3 dex and y(HD) lower by up to
  ~0.9 dex (n_H ~ 10⁹ cm⁻³). Metal gas below 100 K at z = 0 changes by ≲ 0.1 dex in T.

#### Partition functions (result change)

- The equilibrium constants use partition functions that agree with their sources: H₂ above
  1000 K from the fit of PJ16 alone; the BC16 tables interpolated by a cubic spline in
  log T–log Q (it was linear in T); H₃⁺ and CH₃ from ExoMol levels; the change to the
  polynomials of Irwin (1988) where both agree. Outside its range each is held at its end
  value. See
  [physics, Chapter 2 §2.1.4–§2.2.2](physics/02_thermodynamics.md#214-forms-of-the-partition-functions).
- `data/primordial.h5` and `data/metal_grain.h5` hold the new tables;
  `tools/python/build_pf_tables.py` rebuilds them.
- Output: T changes by ≲ 0.06 dex, mostly near n_H = 10²³ cm⁻³, and y(e⁻) by ≲ 0.6 dex.

#### Reverse rates with the populations of excited hydrogen (result change)

- The reverses of H⁻ + H⁺ → 2H (row 15), H₂⁺ + e → 2H (row 17) and HeH⁺ + e → H + He
  (row 36) are weighted by the populations of the H levels n ≤ 5, solved in local
  statistical equilibrium (collisions, radiative transitions, the external field and line
  escape). They assumed LTE populations, which in low-density gas made too many electrons
  and too much H₂. Their deuterium counterparts carry the same weights ("Corrections after
  the first publication" above). The weights tend to 1 in LTE. All models with these rows; no option
  keeps the earlier form. See
  [physics, Chapter 3 §3.1.2](physics/03_primordial_network.md#312-detailed-balance).
- Output: primordial gas in a strong Lyman–Werner field that H₂ does not cool stays at
  ~7000 K instead of ~5000 K (n_H ~ 10⁵ cm⁻³), and H₂ cooling fails at lower J_LW21 (T higher
  by ~1 dex at J_LW21 = 10³). In fast compression (f_ret ~ 0.1) T is higher by up to
  ~0.2 dex at n_H ~ 4 × 10¹¹ cm⁻³. The primordial free fall without the field and the
  metal gas change negligibly.

#### Lyman–Werner rates

- HD self-shielding: the fit of Wolcott-Green & Haiman (2011, eq. 8), x =
  N_HD/8.465e13 cm⁻², exponent 1.879, in place of the H₂ fit of Draine &
  Bertoldi (1996, eq. 37) applied to HD. WG11 fitted it for molecules in the
  (v, J) = (0, 0) level; it is 0.9725 at N_HD = 0, and up to 7.3 (200 K) and
  9.6 (8000 K) times smaller than the previous factor at N_HD ≈ 10¹⁵–10¹⁶ cm⁻².
- HD photodissociation coefficient: 1.5e-12 J_LW21 s⁻¹ (Glover & Jappsen 2007,
  eq. 51, the source of the H₂ coefficient 1.38e-12), in place of 1.38e-12.
- New option `PRIM_LW_SPECTRUM` / `METAL_LW_SPECTRUM` (`flat`, the default,
  `powerlaw`, `blackbody` with `*_LW_TBB` [K]; `--common-lw-spectrum`,
  `--common-lw-tbb` in `run_collapse.sh`): the spectral shape below 13.6 eV
  for the H⁻ photodetachment, k_H⁻ = 1.1e-10 J_LW21 F, F = 1 (flat), 6.760
  (ν⁻¹), 594.6 (10⁴ K black body), 0.1172 (10⁵ K). J_LW21 stays the intensity
  at 12.4 eV. The library takes F as `ChemShielding::Hm_photodetach`
  (default 1; not in the C struct). See [parameters](parameters.md#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum)
  and [physics, Chapter 7 §7.1.1](physics/07_external_irradiation.md#711-lymanwerner-photodissociation-and-photodetachment).
- Output (only with J_LW21 > 0): HD self-shielding sets in at lower n_H, where y(HD)
  rises by up to ~0.8 dex in the primordial networks and ~2 dex in the metal ones. T is
  lower by ≲ 0.01 dex (primordial) and ≲ 0.07 dex (metal).

#### H₂ self-shielding: exponent of Wolcott-Green & Haiman (2019) (result change)

- The factor `dexp(-0.2856 log n)` in eq. 8 of the fit is now the natural exponential; it
  was taken as a power of ten, which does not reproduce the fit drawn in Fig. 2 of the
  paper. No option keeps the earlier form. See
  [physics, Chapter 7 §7.1.1](physics/07_external_irradiation.md#711-lymanwerner-photodissociation-and-photodetachment).
- Output (only with J_LW21 > 0): within the range of the fit (N_H2 ≤ 10¹⁷ cm⁻²) the H₂
  photodissociation rate falls by up to a factor of ~4 (n_H = 10³ cm⁻³, 8000 K,
  10¹⁷ cm⁻²), at larger columns by more. H₂ cooling starts at lower density, and log₁₀ T
  at the same n_H near that onset is lower by up to ~1.1 in primordial gas (z = 20,
  J_LW21 = 600) and ~1.5 in the full metal network at Z = 10⁻³ Z☉ (z = 0,
  J_LW21 = 10³). J_crit of the primordial track (z = 20, flat spectrum) rises by
  ~0.2 dex, from J_LW21 ~ 500 to ~900. With J_LW21 = 0 T changes by rounding at most
  (relative 1e-8).
- This correction was added after the first publication of 2.1.0 ("Corrections after the
  first publication" above).

#### Lyman–Werner cross-shielding (default change)

- With J_LW21 > 0 the H₂ and HD photodissociation rates carry the
  cross-shielding factors of Wolcott-Green & Haiman (2011, eqs. 11–13,
  Table 1) on top of the self-shielding: H I shields H₂ and HD
  (`ChemShielding::Nc_H`), H₂ shields HD (`Nc_H2`). New
  `ChemParams::lw_cross_shield` (`LwCrossShield`): `wg11` (default) or `none`
  (the earlier rates). No effect at J_LW21 = 0. Every model.
- Output (only with J_LW21 > 0): more H₂ and HD survive, so H₂ cooling starts at lower
  n_H. In primordial gas T changes by ≲ 0.01 dex and y(H₂) and y(HD) rise by up to
  ~0.2 dex. In metal gas T is lower by up to ~1 dex where the onset of the H₂ cooling
  moves (Z = 10⁻³ Z☉, J_LW21 = 10⁵). See
  [`physics/07_external_irradiation.md`](physics/07_external_irradiation.md).
- `PRIM_LW_CROSS_SHIELD`, `METAL_LW_CROSS_SHIELD`; the root attribute
  `lw_cross_shield` is written for `none` (absent = `wg11`). C ABI:
  `ArcheChemParams::lw_cross_shield` (offset 240; `ARCHE_LW_CROSS_SHIELD_NONE`
  = 0, `_WG11` = 1); `arche_chem_params_init()` writes `WG11`, and a host that
  fills the struct itself and leaves 0 gets `NONE`.

#### Photon reverse of case-B recombination by entrance level (default change)

- The photoionization reverse of H⁺ + e → H + γ (case B, row 2) is weighted by
  the H(n) populations of the local excitation solve: k_rev × W,
  W = b₂[4s f₂ₛ + (4/3)(1 − s) f₂ₚ] + f₃ b₃ + f₄ b₄ + (f₅ + f₍>5₎) b₅, with
  b_n = x_n/x_n^LTE, f_n = α_n/α_B and s the share of 2s in n = 2; with
  `PhotoReverseField::Mix` the grain term takes b_n against LTE at T_gr. New
  `ChemParams::photo_reverse_levels` (`PhotoReverseLevels`): `populations`
  (default) or `lte` (W = 1, the earlier coefficients bit for bit). Every model.
- Output of the primordial models: unchanged on free fall. In fast compression
  (f_ret ≤ 0.1) T is higher by up to ~0.1 dex and y(e) and y(H₂) are lower by up to
  ~2 dex, at n_H ~ 10¹⁰–10¹¹ cm⁻³. See
  [`physics/03_primordial_network.md`](physics/03_primordial_network.md) §3.1.2.
- `PRIM_PHOTO_REVERSE_LEVELS`, `METAL_PHOTO_REVERSE_LEVELS`; the root attribute
  `photo_reverse_levels` is written for `lte` (absent = `populations`). C ABI:
  `ArcheChemParams::photo_reverse_levels` (offset 244;
  `ARCHE_PHOTO_REVERSE_LEVELS_LTE` = 0, `_POPULATIONS` = 1); a host that fills
  the struct itself and leaves 0 gets `LTE`.

#### Photon reverses in optically thin gas (bug fix, result change)

- The reverses of the photon-emitting reactions now stay proportional to the continuum
  depth τ in thin gas. They were set to 0 for τ ≤ 10⁻¹⁰, so the photoionization rates
  jumped where τ passed that value. With `METAL_PHOTO_REVERSE_FIELD=tgas` the solver
  could stall there or return `solver_failed` (Z ~ 10⁻⁷ Z☉, T ~ 4000–8000 K,
  n_H ~ 0.1–10 cm⁻³).
- Output of default primordial runs: T changes by ≲ 0.004 dex and the abundances by
  ≲ 0.01 dex, with ζ₀ = 10⁻¹⁵ s⁻¹ (mostly at the start, n_H ~ 0.1 cm⁻³) or
  J_LW21 ≥ 10³ (n_H ~ 10⁷–10⁸ cm⁻³). Other primordial and metal runs change by
  ≲ 10⁻⁵ dex in T.
- See [Chapter 3, §3.1.2](physics/03_primordial_network.md#312-detailed-balance).

#### Species masses in atomic mass units (output change)

- The species masses of `core/species_catalog.h` are in atomic mass units u
  but were converted to grams with the proton mass, which made every mass
  0.73 % too large (m_p/m_u = 1.007277). They are now converted with the
  atomic mass constant `phys::m_u` = 1.660539069 × 10⁻²⁴ g (CODATA 2022). The
  electron is 0.000548579909 u (CODATA 2022) instead of 0.00055 u, and He²⁺,
  Li⁺, Li⁻, Li²⁺, Li³⁺, LiH, LiH⁺, HD, HD⁺ and HD on grains are the sums of
  their atoms minus the charge times m_e (He²⁺ was 4.0 u, the Li species were
  rounded to 3 decimals, HD was 1.1 × 10⁻⁴ u heavy).
- Grain rates: the collision rates of grain charging and the adsorption rates
  (∝ m^−1/2) are 0.36 % larger; the reduced masses in the tunnelling
  exponents of the grain-surface reactions are 0.73 % smaller.
- Magnetic diffusivities: η_O changes by ≲ 0.004 dex and η_A by ≲ 0.01 dex.
- Detailed balance: the mass factors Cmass = (Π m_reactants /
  Π m_products)^{3/2} of the primordial and metal reaction tables (network and
  Saha rows) had been made with the same conversion. They are now computed
  from the catalog masses to 6 significant digits. The equilibrium constants and the
  reverse rates change by up to ~1.5 %. Rows of 0.0 (forward only) and 1.0 keep their
  values.
- Output: T changes by ≲ 0.002 dex in the primordial models and ≲ 0.005 dex in the metal
  models, and y(e) by ≲ 0.02 dex.
- Unchanged: n_H, ρ, μ, the EOS and the mass per H nucleus, which count mass
  numbers times m_p.

#### Radiative recombination in the chemical heat (result change, all models)

- Below n_H = 10¹³ cm⁻³ the chemical heat excludes the net radiative recombination
  (forward minus photon reverse) of H⁺, He⁺ and He²⁺ (rows 2, 4 and 6). He²⁺ was not
  excluded, so each recombination heated the gas by 54.4 eV. For H⁺ and He⁺ the
  photon reverse was charged to the gas even where the photons are trapped. At and
  above 10¹³ cm⁻³ the heat still uses the net abundance changes.
- Output, He²⁺: in full primordial free fall T is lower by up to ~10⁻⁴ dex from a start at
  2 × 10⁵ K, and by up to ~1 dex while the gas cools from 5 × 10⁵ K or more.
- Output, H⁺ and He⁺: T changes by ~10⁻⁵ dex and y(e⁻) by ~10⁻⁴ dex in atomic-cooling
  collapse (J₂₁ ≥ 10⁴, n_H ~ 10⁸ cm⁻³).

#### X-ray secondary ionization with abundance weights; He in τ_X (`ARCHE_XRAY` builds)

- The secondary ionizations that the photoelectrons of one element cause in the
  other now carry the abundance ratio: ζ_eff,H gets y_He/y_H on its He term and
  ζ_eff,He gets y_H/y_He on its H term (new `xray::ionization_rates`,
  `cooling/xray_secondary.h`; [physics, Chapter 7 §7.1.3](physics/07_external_irradiation.md)).
  Without them the energy spent on ionization exceeded the absorbed photon
  energy, by a factor of ~3 at E_X = 300 eV in atomic gas and more at higher E_X.
  Now ionization plus heat stays at or below it, with
  equality at x_e = 1 (`tests/xray_energy_budget.cc`).  H₂ is not a target of
  the secondary ionizations: in H₂-dominated gas the H ionizations by the He
  photoelectrons all go to the atomic H.
- The collapse applications add the neutral He column to the X-ray depth:
  τ_X = n_H L_sh,H [(y_H + 2 y_H₂) σ_H + y_He σ_He] (3.2 times the H-only depth
  at 300 eV in atomic gas).
- Output (only with `-DARCHE_XRAY=ON` and ζ_X > 0): T is higher by up to ~0.7 dex in
  primordial gas (ζ_X = 10⁻²²–10⁻¹⁹ s⁻¹, E_X = 300 eV) and ~0.2 dex at Z = 10⁻³ Z☉,
  with y(e) and y(H₂) lower by up to ~0.8 dex.
- `PRIM_ZETA_X` ([parameters](parameters.md)): the valid range ζ_X < 10⁻¹⁸ s⁻¹
  is replaced by the checked range ζ_X ≤ 10⁻¹⁶ s⁻¹, where the primordial free fall
  reaches n_H = 10²³ cm⁻³ without a jump in T.

### Reaction rates

#### Endothermic fits and H₂⁺ + He

- Endothermic rate fits are held at their threshold below the temperature T_h
  where the fit's activation temperature falls under |ΔE|/k_B − 1.5 T, the lower
  bound that energy conservation sets (Tolman 1920). Below T_h the rate keeps its
  prefactor k exp(|ΔE|/kT), so the reverse rate from detailed balance no longer
  grows exponentially towards low temperature. This replaces cutoffs that set
  rates to zero without a stated reason. See
  [physics, Chapter 3 §3.2.3](physics/03_primordial_network.md#323-temperature-limits)
  and [Chapter 4 §4.2.3](physics/04_metal_network.md#423-temperature-limits).
  - H⁻ + e and D⁻ + e (rows 14, 79): zero at T ≤ 464 K in `Nakauchi2019` and at
    T ≤ 40 K in the metal models; now held below 112.2 K in all models.
  - H⁻ + H and D⁻ + H (rows 38, 80): zero below T_e = 0.1 eV (1160 K); now held
    below 2816.3 K.
  - Collisional ionization of H, D, He and He⁺ (rows 1, 69, 3, 5): zero below
    1000 K and held below 11959, 15512 and 85254 K; now held below 7496.5,
    9354.9 and 32914.8 K, with no 1000 K limit. Rows 69, 79 and 80 are held with
    their own ΔE.
  - Reverse rates of 14 metal rows, zero at T ≤ 300 K: the collisional
    dissociations 102, 107, 109, 114, 134, 138, 139 and 142 are held below the
    lower end of their RATE12 range (1340–1763 K); rows 141, 175, 182 and 603 need
    no limit. For rows 230 and 540 see "Rows 230 and 540" below.
- `Nakauchi2019` evaluates H₂⁺ + He ⇌ H + HeH⁺ in the exothermic direction, row 31
  (Glover & Savin 2009, TR37), as the metal models do. The endothermic fit of row
  25 made the reverse 8e-6 cm³ s⁻¹ at 300 K and underestimated y(HeH⁺) by
  many orders of magnitude in cold gas.
- Output: T changes by ≲ 0.06 dex in the primordial networks (largest with J_LW21 = 10³,
  where H₂ cooling starts slightly earlier) and ≲ 0.01 dex in `Nakauchi2021`, whose y(e)
  changes by up to ~0.5 dex (Z ~ 10⁻⁶ Z☉, n_H ~ 10⁹ cm⁻³). `Nakauchi2021_Minimal` is
  unchanged.

#### Rows 230 and 540: rate pairs instead of the 300 K reverse cutoff (result change, metal models)

- The reverse rates of H⁻ + CO ⇌ HCO + e⁻ (row 230) and H⁺ + H₂CO ⇌ H + H₂ + CO⁺
  (row 540) were zero at T ≤ 300 K and switched on at 300 K. In a collapse that
  crosses 300 K at high density this made y(H⁻) jump by more than 3 dex in one step
  (strong ionization, ζ₀ ~ 10⁻¹⁵ s⁻¹). Both pairs are now continuous at
  all temperatures and obey detailed balance.
- Row 230: the reverse e⁻ + HCO → H⁻ + CO is capped by the spin-allowed s-wave
  capture limit k_s/4 and the forward follows by detailed balance. The forward
  equals the measured 2.0e-11 cm³ s⁻¹ (Martinez et al. 2010) above about 1185 K and
  is about 1/60 of it at 300 K.
- Row 540: the endothermic CO⁺ branch (Sen et al. 1992) gets the threshold
  exp(−3802 K/T); the reverse follows by detailed balance.
- See [Chapter 4, §4.2.3](physics/04_metal_network.md).

#### Metal rates outside the range of their fits, and rows 616 and 643 (result change, metal models)

- Outside its temperature range a two-body fit is extrapolated, unless the
  extrapolated form is unphysical. These rows now keep the value at the end of
  their range instead:
  - below the lower end: rows 178 (200 K), 187, 191, 195, 263, 346 and 507 (10 K)
    and 367 (15 K). Their fits grow as exp(+a/T). H₂ + CH₄⁺ (row 367) had
    4 × 10⁴ times the Langevin rate at 2.7 K.
  - above the upper end: rows 130 and 160 (2500 K), which passed
    1 × 10⁻⁹ cm³ s⁻¹ at 5700 K and 4700 K.

- H₂ + CH → CH₃ + γ (row 643) follows the values that Brownsword et al. (1997)
  recommend, 5–15 times the former ones at 10–80 K. The row uses
  1.13 × 10⁻¹⁷ (T/300 K)^−1.372 exp(−16.16 K/T) cm³ s⁻¹, held below 10 K.
- HCO + O₂ → CO₂ + OH (row 616) has zero rate; it was 7.6 × 10⁻¹³ cm³ s⁻¹. Baulch
  et al. (2005) expect CO + O₂H (row 178) as the products, and the measured yield of
  CO₂ + OH is below 4 × 10⁻³ at 298 K.
- Of these rows the minimal metal network has 191, 263, 346 and 507. The primordial
  network is unchanged.
- Output: T changes by ≲ 0.02 dex in the full network (cold gas, ~10 K) and by
  ≲ 0.002 dex in the minimal one. In the full network the share of C in CH₃ rises by up
  to ~0.2 (Z ~ 10⁻³ Z☉, n_H ~ 10⁹ cm⁻³), and y(e⁻) falls by up to ~2 dex where atomic C
  is used up (Z ~ 10⁻² Z☉, ζ₀ = 0).
- See [Chapter 4, §4.2.3 and §4.2.4](physics/04_metal_network.md#424-special-rows).

#### High-temperature holds of six rate coefficients (result change above 10⁴ K)

- Row 57, D⁺ + H₂ → H⁺ + HD, with the default `dplus_h2_rate = ga08` (every
  network that has the row): the GA08 No. 39 polynomial is held at its
  10⁴ K value, 1.609 × 10⁻⁹ cm³ s⁻¹, above 10⁴ K and floored at zero.
  Earlier versions gave 1.222 × 10⁻⁹ cm³ s⁻¹ at 10⁵ K,
  5.61 × 10⁻¹⁰ cm³ s⁻¹ at 10⁶ K and negative values above 4.31 × 10⁶ K.
- Five fits A (T/300 K)^b exp(T/T₀) of the full networks grew without bound
  at high temperature. Each is now held at its minimum, T = −bT₀: rows 29
  and 89 (He⁺ + H⁻, He⁺ + D⁻) at 11,648 K, row 33 (H₂⁺ + H⁻ → H₃⁺ + e) at
  15,132 K, and rows 123 and 124 (D⁻ + Li⁺, D⁺ + Li⁻; metal rows 823 and
  824) at 22,491 K. Row 29, for example, is now 5.82 × 10⁻⁸ cm³ s⁻¹ above
  11,648 K; it was 9.83 × 10⁻⁷ cm³ s⁻¹ at 10⁵ K and 8.35 × 10¹⁰ cm³ s⁻¹ at
  10⁶ K, and the five rates overflowed to infinity at 10⁸ K.
- The reverse rates follow from the held forward rates by detailed balance.
  Below each hold temperature every forward and reverse rate expression is
  unchanged.
- C API: a 1 s step of a cell at n_H = 100 cm⁻³ and 10⁷ K now completes in
  `Nakauchi2019`, `Nakauchi2021` and `Nakauchi2021_Minimal`; it ended with
  `solver_failed` before, as did `Nakauchi2021` at 4.4 × 10⁶ K
  (`tests/high_temperature_rates.cc`). The holds are numerical measures and
  make no physical prediction outside the source ranges; see
  [Gas temperature and density](api_reference.md#gas-temperature-and-density)
  and [physics §3.2.3](physics/03_primordial_network.md#323-temperature-limits).
- Output: collapse runs are unchanged up to rounding. They exceed 10⁴ K only in the
  Saha branch.

#### HD + H → 2H + D (row 50) and three-body HD formation

- The three-body HD formation 2H + D → HD + H (the reverse of row 50) is taken
  equal to three-body H₂ formation 3H → H₂ + H (k₁₉, row 19); no dedicated
  rate was found in the literature, so this is an assumption. Before, it was the H₂ + H → 3H
  LTE rate times the equilibrium constant of row 50, which through the larger
  binding energy of HD made it 94 times k₁₉ at 106 K (10.8 at 224 K, 2.6 at
  1000 K).
- The LTE value of the forward rate of row 50 (HD + H → 2H + D) follows from
  that formation by detailed balance, k₁₉/K_eq,₅₀ with K_eq,₅₀ = k_rev/k_fwd in
  equilibrium, so the pair is in detailed balance in the LTE limit. The GA08
  LTE fit used before, 3.52e-9 exp(−43900 K/T) cm³ s⁻¹, was 472 times (1000 K)
  and 8.0 times (2000 K) the value detailed balance gave with the reverse of
  then. The low-density limit is unchanged. Changes `Nakauchi2019`,
  `Nakauchi2021` and `Nakauchi2021_Minimal` (`Nakauchi2019_Minimal` has no row 50).
  See [`physics/03_primordial_network.md`](physics/03_primordial_network.md).

#### O + H₂CO after Baulch et al. (2005) (result change, full metal model)

- Rows 129 and 613 now follow the evaluation of O + H₂CO by Baulch et al.
  (2005, p. 846), which has the single channel OH + HCO.
  - Row 613, O + H₂CO → H + OH + CO, now has zero rate in both directions.
    It was 1.00 × 10⁻¹⁰ cm³ s⁻¹ at all temperatures (RATE06 entry 338), 580
    times the evaluated total at 300 K and 3.8 times at 2000 K.
  - Row 129, O + H₂CO → OH + HCO, takes their preferred coefficient,
    1.78 × 10⁻¹¹ (T/300 K)^0.57 exp(−1390 K/T) cm³ s⁻¹, in place of the
    RATE12 fit 1.07 × 10⁻¹¹ (T/300 K)^1.17 exp(−1242 K/T) cm³ s⁻¹. The
    rate is 2 % higher at 300 K, 1.4 times lower at 1000 K and 2.0 times
    lower at 2000 K.
  - O + H₂CO is 8.7 × 10⁻¹⁸ cm³ s⁻¹ at 100 K (it was 1.0 × 10⁻¹⁰), so
    atomic O no longer destroys H₂CO in cold gas.
- The minimal metal network has neither row and is unchanged, as is the
  primordial network.
- Output: T changes by ≲ 0.004 dex. Where the H₂CO ice evaporates (80–100 K) y(H₂CO)
  is higher by up to ~0.3 dex at Z = 1 Z☉ and ~1 dex at Z = 0.01 Z☉, and y(CO₂) lower
  by ~0.1 dex.
- See [Chapter 4, §4.2.4](physics/04_metal_network.md#424-special-rows).

#### CH + O₂ → OH + CO below 300 K (result change, full metal model)

- Row 604 now follows the RATE12 fit 7.60 × 10⁻¹² (T/300 K)^−0.48 cm³ s⁻¹
  below 300 K and is held at its 10 K value, 3.89 × 10⁻¹¹ cm³ s⁻¹, below
  10 K. It was 7.60 × 10⁻¹² cm³ s⁻¹ at all temperatures. The rate is 1.69
  times larger at 100 K and 5.12 times at 10 K, and unchanged at and above
  300 K. Row 151 (CH + O₂ → HCO + O) already used the same law.
- The minimal metal network has no row 604 and is unchanged.
- Output: T changes by ≲ 0.002 dex. The carbon chemistry changes most at Z = 1 Z☉ with
  ζ₀ = 10⁻¹⁷ s⁻¹ (n_H ~ 10¹²–10¹⁵ cm⁻³): y(CH₄) is lower and y(CO₂) higher by
  ~0.1 dex, and the H₂CO ice changes by up to ~0.3 dex.
- See [Chapter 4, §4.2.3](physics/04_metal_network.md#423-temperature-limits)
  and Table 4.3.

#### H⁻ + H₃O⁺ and H⁻ + HCO⁺ with the RATE12 channels (result change, full metal model)

- Rows 427, 428 and 459 now have the products that RATE12 gives with their
  rate coefficients. They had the products of RATE06 (entries 4603–4605) with
  the coefficients of RATE12.
  - H⁻ + H₃O⁺ → 2H + H₂O (row 427), 7.51 × 10⁻⁸ (T/300 K)^−0.5 cm³ s⁻¹, is
    the only channel. The two former channels, → H + H₂ + OH and → H₂ + H₂O,
    had this coefficient each, so the total is halved.
  - H⁻ + HCO⁺ → 2H + CO (row 459) and → H + HCO (row 428) have
    3.76 × 10⁻⁸ (T/300 K)^−0.5 cm³ s⁻¹ each. The former single channel,
    → H₂ + CO, had this coefficient, so the total is doubled.
  - Row 428 belonged to H⁻ + H₃O⁺. The table keeps its 821 rows, and no other
    row changes.
- The minimal metal network has none of these rows and is unchanged, as is the
  primordial network.
- Output: T and the abundances above 10⁻⁶ change by ≲ 10⁻⁴ dex. With ζ₀ = 10⁻¹⁷ s⁻¹
  the trace ions H₃O⁺, H⁻ and HCO⁺ change by ≲ 0.1 dex.
- See [Chapter 4, §4.2.4](physics/04_metal_network.md#424-special-rows).

### Grains and ionization in the metal models

#### Adsorption sites on grains

- **Result change (full metal model, bug fix).** The density of adsorption
  sites on grains, n_s = 4 α_gr n_H / d_pp² (Nakauchi et al. 2021, eq. B5),
  now follows the grain cross-section used for adsorption, including the
  metallicity Z and grain evaporation V/V₀. It was fixed at its value for cold
  solar grains, so at Z < 1 the sites were 1/Z times too many: the surface
  two-body coefficients, which divide by n_s, were Z times too small, and so
  were the coverage fractions of the ice and of the chemisorbed H and D.
  T changes by ≲ 0.1 dex, most at Z ~ 10⁻⁴ Z☉. Results at Z = 1 before the grains
  evaporate and the minimal metal network are unchanged.
- Chemisorption into empty sites uses max(0, 1 − f_chem). The fraction f_chem
  of filled chemisorption sites exceeds 1 when the sites shrink with
  evaporating grains faster than H(c) and D(c) leave, at trial states of the
  solver, or in a state given by the caller; the coefficients then stay
  nonnegative instead of turning negative. Results with f_chem ≤ 1 are
  unchanged. In metal collapse runs this acts only near complete grain evaporation
  and does not change T.
- Evaluating surface rates now raises an error for nonpositive or nonfinite
  hydrogen number density or negative or nonfinite metallicity. Invalid input
  could previously lead to division by zero or NaN. C callers receive
  `ARCHE_ERR_INVALID_ARGUMENT`.

#### Grain chemisorption and charging (result change, full and minimal metal models)

- Direct chemisorption from the gas (surface rows 2, 118, 121 and 122): the
  thermal crossing of the 1000 K barrier now uses the gas temperature, the
  energy the incoming atom brings, instead of the grain temperature. Atoms
  that have cooled to the grain temperature are physisorbed and reach
  chemisorption sites through rows 117 and 120, as before. In warm gas over
  cold grains H₂ forms earlier on grains, and T is lower by up to ~0.1 dex
  (Z ~ 10⁻⁴ Z☉, n_H ~ 10¹¹ cm⁻³). The minimal network has no such rows and is
  unchanged by this item.
- Thermionic emission (rows 983–986): the exponent is W + (Z + ½)e²/a with Z
  the grain charge before the emission, the work to take an electron off a
  conducting sphere; it was the charge after the emission. Emission is 1.2–3.1
  times faster at T_gr = 1000 K. Near grain evaporation y(e⁻) and y(Gr±) change by
  ≲ 0.1 dex; T does not change.
- Grain–grain neutralization (rows 987–990) takes the grain masses from the
  mean bulk density of the dust, 1.76 g cm⁻³ with all components and
  3.81 g cm⁻³ after the organics and troilite have evaporated, instead of a
  fixed 3 g cm⁻³. The rates change by −11 % to +31 %, and y(Gr±) is lower by
  ≲ 0.06 dex.
- O(p) + CO(p) → CO₂ (surface rows 57 and 73): the thermal term is
  exp(−650 K/T_gr); it was exp(−6.5 + 2/T_gr), a transcription error of the
  original code. The effect on collapse results is negligible.
- See [Chapter 5, §5.1.1–§5.1.3](physics/05_grains.md#51-governing-equations).

#### Bound of the grain temperature, and steps across T_rad (bug fix, metal models)

- The grain temperature is bounded by max(T_gas, T_rad); it was bounded by T_gas, so grains
  in gas colder than the CMB did not satisfy their energy balance. Where the bound T_rad
  acts, the gas gains the collisional heat transfer.
- A step whose ends lie on opposite sides of T_rad takes the radiative terms at its end, so
  that radiation alone does not carry T across T_rad.
- The evaporation temperature of orthopyroxene at ρ = 10⁻¹⁸ g cm⁻³ is 920 K (Pollack et al.
  1994, Table 3); it was 902 K.
- Grain evaporation moves the same amount out of the solid and into the gas in every step.
- Output: T changes by ≲ 3 × 10⁻⁴ dex (z ≥ 10, Z = 1 Z☉).

#### Grain evaporation from an unset `Gr_v`, and grain charge beyond the neutral K (bug fix, metal models)

- A cell with grains and `Gr_v` = 0 (not yet set) that starts at a grain temperature
  T_gr ≥ 0.975 T_pyr (T_pyr: the vaporization temperature of pyroxene) now releases
  its grains and locked metals. The first call set `Gr_v` to the volume at T_gr and
  released nothing, in that call or later ones; where the dust evaporates completely,
  the grains stayed for ever.
  - `Gr_v` starts from the volume at 0.975 T_pyr: the grains and the locked metals
    of the input are taken as those at the onset of the release. If the input is
    what is left at T_gr, set `Gr_v` to that volume before the first call.
  - Below 0.975 T_pyr the first call is unchanged.
- `Nakauchi2021`: where positively charged grains evaporate with less neutral K than
  their charge, the part that K cannot supply goes to the electrons. The whole charge
  was taken from K, and the call needed up to ~50 times the internal steps or did not
  finish.
- C++: `GrainRelease::charge_to_k` (bool) is replaced by `k_share`, the share of the
  charge that goes to K⁺.
- The collapse applications set `Gr_v` themselves.

#### Grain opacity below 5 K

- The grain Planck mean opacity κ_gr (`kp_gr`) is continued below 5 K, the
  lower end of the temperatures of Semenov et al. (2003), as
  κ_gr(ρ, 5 K)(T_gr/5 K)², the long-wavelength slope β = 2 of grains small
  against the wavelength. Before, the polynomial of the lowest temperature
  range was used at every T: 0.148 dex below the T² form at 2.725 K, and
  negative below 1.21 K. Nothing changes where T_gr ≥ 5 K, i.e. with T_rad
  above about 5 K (z ≳ 0.84). No option keeps the earlier form. See
  [physics, Chapter 5 §5.1.1](physics/05_grains.md).
- Output: only where T_gr < 5 K. T_gr is lower by ≲ 0.01 dex, and so is T at
  Z ≳ 0.1 Z☉.
- Library: no interface change (`detail::kp_gr` keeps its signature).

#### Metal cosmic-ray and radionuclide ionization

- With `METAL_ZETA0=0` and the default radionuclide settings, metal collapse
  runs at positive metallicity now include long-lived radionuclide ionization
  at 1.4 × 10⁻²² Z s⁻¹. At Z = 1 Z☉ this raises y(e⁻) at n_H = 10 cm⁻³ from ~10⁻¹¹
  to ~10⁻⁹ and changes T by ≲ 0.004 dex.
  Nakauchi et al. (2021) run ζ_ion = 0 with no ionization source; add
  `METAL_LRA_RATE=0` to reproduce those runs, as the
  `examples/nakauchi2021` scripts now do.
- At zero unattenuated CR rate, the radionuclide contribution now triggers
  the Saha nonthermal check. Collapses still switch to Saha at 10¹⁸ cm⁻³ (from 2000 K on); above it T
  and y(e⁻) change by ≲ 10⁻⁴ dex.
- In `metal_collapse` (including the minimal network) and `metal_chem`,
  `METAL_SRA_RATE` and `METAL_LRA_RATE` override the corresponding default
  contribution. With positive `METAL_ZETA0`, the app previously added the
  explicit contribution to the default. For example, at
  `METAL_ZETA0=1e-17` s⁻¹, `Z=1` and `METAL_SRA_RATE=1`, the short-lived
  contribution decreases from 1.52 × 10⁻¹⁸ to 7.6 × 10⁻¹⁹ s⁻¹. Leave both
  scales unset for the defaults or set both to zero with `METAL_ZETA0=0` for
  a run with all three sources off. A scale set together with the coefficient
  of the same term (`METAL_SRA_RATE` with `METAL_CR_ATTEN_SECOND_FRAC`,
  `METAL_LRA_RATE` with `METAL_CR_METAL_BKGND`) stops the run with exit
  status 1.
- Collapse HDF5 files use schema version 3. Metal files expose the effective
  rates in s⁻¹ as `zeta_sra_cgs` and `zeta_lra_cgs`, with metallicity
  included in the long-lived rate. These replace the version 2 attributes
  `sra_rate` and `lra_rate`, which recorded the additive input scales.
- With `METAL_ZETA0=1e-17` s⁻¹ and both radionuclide scales unset the results are
  unchanged.

### Solver and speed

#### Conservation projection, Newton convergence and BDF option

- The conservation projection applies a repair that moves a species by at most
  1e-16 per H nucleus even where the move exceeds 1e-2 of that species, provided the
  species stays non-negative. Before, a state whose only charge carriers were far
  below `atol` declined every repair and the call ran out of its attempt budget. The
  output changes negligibly.
- The Newton iterations measure their correction before the positivity clamp (a
  component the correction would make negative goes to 0.1 of its value). Before, a
  clamped update could end a solve on a state that is not a root: a component at 0
  stays at 0 under the clamp, so its update looked converged although the root was
  positive, and T then depended on `rtol`. T changes by ≲ 0.004 dex in
  `Nakauchi2021_Minimal` (Z ≥ 0.1 Z☉, n_H ~ 10¹⁶ cm⁻³) and negligibly elsewhere.
  See [API reference §8](api_reference.md#8-what-chem_full_step_-does-internally).
- When the line search of the coupled backward-Euler Newton stalls (no damped update
  reduces the residual), the unmoved iterate is accepted as the solution only if the
  full correction at it is at most `kNewtonKappa` (0.1) in weighted RMS, as for every
  other Newton iterate. Before, 0.1 < RMS <= 1 was accepted too. Such an iterate is
  not a root: the full and the half step of the error control then returned the same
  point, the error estimate was exactly 0, and the step grew instead of shrinking. At
  the last monolayer of the water-ice coverage (`Nakauchi2021`) the call could then end
  with `solver_failed`. Now the step is retried without the guess and then by the
  fixed-temperature solve, and shortened only when that fails too. T changes by
  ≲ 0.05 dex in primordial gas (J_LW21 = 10⁴, n_H ~ 10¹¹ cm⁻³) and ≲ 0.004 dex in metal
  gas; most runs do not change.
- New option `ChemParams::integrator = Integrator::BackwardEulerBDF2` (C ABI
  `ArcheChemParams::integrator = ARCHE_INTEGRATOR_BE_BDF2`; collapse applications
  `PRIM_INTEGRATOR` / `METAL_INTEGRATOR` = `bdf2`). A call that backward Euler does not finish in three
  attempts continues with variable-step BDF of order 1–2 (`solve/bdf.h`); the default
  `BackwardEuler` is unchanged. For calls that need many steps, e.g. after a fluid
  step that moved T by a few per cent. `SolveStatus` counts the hand-over and the BDF
  steps (`bdf_handovers`, `bdf_steps`, `bdf_order1_steps`, `bdf_returns`,
  `bdf_newton_evaluations`; C++ only).
  See [API reference §5](api_reference.md#chemparams--read-only-environment-one-per-thread)
  and §8.

#### Charge neutralisation (bug fix)

- A gas whose only charge carriers are traces (at most 1e-16 per H nucleus) no longer
  makes the call fail with `no_progress`. Neutralising it can require removing ions
  entirely, which the projection refused depending on rounding, and always where doubly
  charged ions or grains were present. Such species are now set to zero.
- An input whose net charge is at most `atol` but not small against its charge carriers,
  e.g. 1e-17 electrons without ions, is neutralised before the first internal step.
  The results of one-zone collapses do not change.
- An input whose net charge is at most `atol` is no longer rejected where the charge is an
  excess of negative ions or grains, nor by the `float` host interface
  (`model_cell_set_y_float`), which accepted at most 1e-16.

#### Newton convergence at the monolayer kinks (result change, full metal model)

- The grain-surface rate coefficients of `Nakauchi2021` change slope where H₂O,
  H₂ or H + D on the grains reaches one monolayer. A Newton solve could end on a
  correction that crosses such a kink. That correction looked short with the matrix
  of the side it came from, but the iterate was not a root. Such a correction no
  longer converges a solve: the matrix is built again at its end, and a second
  crossing fails the solve. The rule holds for backward Euler, its
  fixed-temperature fallback and `Integrator::BackwardEulerBDF2`. See
  [API reference §8](api_reference.md#8-what-chem_full_step_-does-internally).
- Before, the last monolayer of H₂O ice could stay on the grains after its
  evaporation, up to about twice the density where it should leave (Z = 10⁻⁶ Z☉,
  f_ret = 10, n_H ~ 10¹¹ cm⁻³), at a density that depended on rounding.
- Output: T changes by ≲ 0.004 dex there, and those runs are several times faster.
  Elsewhere T changes by ≲ 10⁻⁴ dex. The primordial and minimal metal networks are
  unchanged.

#### Cost of a chemistry call

- The rate coefficients, the cooling and the step solver no longer repeat work
  whose result they already have; every result is the same bit for bit.
  Math-library calls with the same arguments are made once (the powers
  T₃₀₀^±½ of the metal rate laws, log₁₀ ρ of the vaporization temperatures and
  the evaporation steps shared by κ_gr and the grain volume, log₁₀ T of the
  BC16 partition functions, the continuum term exp(−τ_C) and (c/ν)³ of the
  fine-structure escape probabilities, the photon escape weight and ln C_mass
  of the detailed-balance reverses, the barrier factors of the grain-surface
  reactions, the MRN averages of the ion–grain rates that share their charges'
  focusing and the ions' thermal speeds); the arguments for which exp
  underflows to 0 (x < −745.2) or overflows (x > 709.79, the evaporation
  steps) are answered without the library (`core/exp_range.h`;
  `tests/exp_range.cc` checks on the machine that the library returns the same
  values); the photo reverses at the grain temperature evaluate the forward
  laws and partition functions of the photon rows alone; the full step and the
  first half step share their start state's radiative terms and the line
  cooling of their first Newton matrix; the evaluation records are not zeroed
  or copied in full; and in the full metal network the coverage part of the
  Jacobian re-evaluates the grain-surface coefficients alone.
- A metal collapse takes 25–30 % less time (`METAL_INTEGRATOR=bdf2`).
- Chemistry calls reuse the H₂ and HD cooling fits and the gas continuum factors at
  repeated temperatures within each thread, and the minimal metal network visits only
  its own rows for the reverse rates. A call takes 5–7 % less time in the primordial
  networks and 3–7 % less in the minimal metal network; the full metal network gains
  at most 3 % ([timing](benchmark_timing.md#kept-temperature-fits-and-the-minimal-metal-networks-own-rows)).
  The output is the same bit for bit, except with g++ and FMA (`ARCHE_MARCH=native`):
  there the gas continuum from the abundances rounds differently (T by ≤ 6 × 10⁻⁸ dex).
- Library: no interface change.

#### Temperature root in the Saha regime

- The root of the energy equation above the Saha threshold is bracketed from a first step
  of the size of its residual and closed by secant steps, with about 30 % fewer
  evaluations. The bracket width (1e-14) does not change. In one-zone collapses to
  1e23 cm⁻³ the change is confined to n_H above 1e18 cm⁻³ and is at most 3e-10 in T
  and 1e-8 (relative) in the abundances.

#### Cost of the gas continuum opacity

- The factors of the 64 frequency nodes that depend on the temperature alone, and the
  tabulated functions of the temperature, are kept per thread for the last temperatures,
  and the sums over the nodes are vectorised. The opacities do not change. With fused
  multiply-add (e.g. `-march=native`) the compiler contracts other expressions
  differently, and one-zone collapses differ by rounding: by up to ~1e-5 in T in the full
  metal network (Z = 10⁻⁵ Z☉, n_H ~ 5 × 10¹⁰ cm⁻³, g++ 11.4) and ≲ 1e-7 in the others.
  On builds without fused multiply-add the outputs are bit-identical.

#### Chemistry integrator options

- New `ChemParams::solver` (`ChemSolver`) chooses the time integrator of
  `chem_full_step`: `backward_euler_adaptive` (default, unchanged output; the
  error-controlled backward Euler of earlier versions),
  `backward_euler_one_step_checked` (one backward-Euler step per call, redone
  with `backward_euler_adaptive` when y(H₂), y(e), y(HD) or T changed by more
  than the bounds `check_dlog_y`, `check_dlog_y_HD`, `check_dlog_T`,
  `check_dlog_T_cold` with `check_T_min`, or when the step fails;
  `SolveStatus::check_fallbacks`, `check_fallbacks_failed` count it; primordial
  models only), `per_species_substep` (per-species first-order backward
  differences of Anninos et al. 1997 in sub-steps `substep_eps` × the shortest
  of the cooling and abundance times, `backward_euler_adaptive` above
  ρ/m_H = `substep_max_n_nuclei`; no error estimate) and `rosenbrock_rodas3`
  (RODAS3, order 3 with an embedded order-2 error estimate, on (y, e)). The last
  two are refused for the grain models, and `per_species_substep` also with
  J_LW21 > 0; `Integrator::BackwardEulerBDF2` needs `backward_euler_adaptive`.
  `prim_collapse` reads `PRIM_SOLVER`, `PRIM_SUBSTEP_EPS`, `PRIM_SUBSTEP_MAX_NNUC`,
  `PRIM_CHECK_DLOG_Y`, `PRIM_CHECK_DLOG_T`, `PRIM_CHECK_T_MIN`,
  `PRIM_CHECK_DLOG_T_COLD` and `PRIM_CHECK_DLOG_Y_HD` (environment only). See
  [parameters](parameters.md) (`PRIM_SOLVER`).
- `rosenbrock_rodas3` agrees with `backward_euler_adaptive` to ≲ 0.005 dex in T and
  ~0.01 dex in y(H₂) on the primordial free fall with J_LW21 ≤ 100. Where its
  steps stall at a jump of the right-hand side (the edge of the gas opacity table at
  log₁₀ R = −5, for example), the rest of the call is integrated with the step pair of
  `backward_euler_adaptive`.
- C ABI: `ArcheChemParams::solver` (`ARCHE_SOLVER_BACKWARD_EULER_ADAPTIVE` = 0,
  `_PER_SPECIES_SUBSTEP` = 2, `_ROSENBROCK_RODAS3` = 3,
  `_BACKWARD_EULER_ONE_STEP_CHECKED` = 4; another value fails with
  `ARCHE_ERR_INVALID_ARGUMENT`) and the seven `double`s above;
  `ArcheChemFullRates::check_fallbacks`, `check_fallbacks_failed`.
  `arche_chem_params_init()` sets the C++ defaults. ABI change: `solver` takes
  the tail padding after `h2heat_ncr` (offset 172 on the 64-bit ABIs) and the
  `double`s follow (176–224); with the six `int`s of the continuum, LW, photon-reverse,
  HD cooling and D⁺ + H₂ options (232–252), `ArcheChemParams` has 256 bytes; `ArcheChemFullRates` grows from 368 to 376 bytes.

### New options

#### H₂ formation heating: critical density

- New `ChemParams::h2heat_ncr` chooses the critical density n_cr in the
  fraction f = 1 / (1 + n_cr/nH) of the H₂ formation energy that heats the gas
  below nH = 1e13 cm⁻³: `Cascade` (the default, see the model defaults above;
  f of each formation channel from a 15-level vibrational cascade solved at run
  time, with the sub-options `ChemParams::h2heat_cascade`), `Omukai2000`
  (Omukai 2000 eq. 23, the expression of earlier versions), `Lique2015` (the
  H-collision term from the v = 2 de-excitation rate coefficients of Lique
  2015), or the sensitivity options `Lique2015Extrap` and `Lique2015L20`. Read
  by every model with either `integrator`.
- The collapse applications (`prim_collapse`, `metal_collapse` and their
  minimal variants) read `PRIM_H2HEAT_NCR` / `METAL_H2HEAT_NCR` and the
  sub-options `*_H2HEAT_CASCADE_{SPLIT, GRAIN, GRAIN_WEIGHTS, HIGHV, ROT, XROT,
  LOWT}` (`run_collapse.sh`: `--common-h2heat-ncr`,
  `--common-h2heat-cascade-*` and the `--prim-` / `--metal-` forms), and write
  the root attributes `h2heat_ncr` / `h2heat_cascade` for every value but
  `omukai2000`, the default `cascade` included. `prim_chem` and `metal_chem`
  keep `omukai2000` and stop on any other value. C ABI:
  `ArcheChemParams::h2heat_ncr` (see below). See
  [parameters](parameters.md#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr).
- `tools/python/gen_h2heat_lique_table.py` rebuilds the Lique 2015 tables from
  the supplementary file (not shipped); the CTest `h2heat_lique_table` runs its
  check when CMake is given `-DARCHE_LIQUE2015_RATES=<path>`.

#### Grain energy balance and photon reverse field

- New `ChemParams::grain_balance` chooses the energy balance that sets the grain
  temperature: `EmitterField` (the default, see the model defaults above; a
  field made by the gas and the grains, diluted by 1 − β) or `TgasField` (the
  balance of earlier versions: the grains also absorb a radiation field at the
  gas temperature, Nakauchi et al. 2021 eq. 10). The grain cooling of the gas
  keeps its expression for both.
- New `ChemParams::photo_reverse_field` chooses the radiation field in the
  detailed-balance reverse of the 43 photon-emitting reactions of the metal
  table: `Mix` (the default, see the model defaults above; the source function
  of the gas and the grains, the grain term capped by the `Tgas` value where
  T_gr < T_gas) or `Tgas` (the field of earlier versions, (1 − e^−τ)
  B_ν(T_gas)).
- Both are read by `Nakauchi2021` and `Nakauchi2021_Minimal` with either
  `integrator`. `metal_collapse` and `arche_collapse_metal_minimal` read
  `METAL_GRAIN_BALANCE` = `tgas_field` / `emitter_field` and
  `METAL_PHOTO_REVERSE_FIELD` = `tgas` / `mix` (`run_collapse.sh`:
  `--metal-grain-balance`, `--metal-photo-reverse-field`), and write the root
  attributes `grain_balance` for every value but `tgas_field` and
  `photo_reverse_field` for `mix`, the defaults included. `metal_chem` keeps
  `tgas_field` and `tgas` and stops on any other value. C ABI:
  `ArcheChemParams::grain_balance` and `::photo_reverse_field` (see below). See
  [parameters](parameters.md#grain-energy-balance-metal_grain_balance) and
  [parameters](parameters.md#photon-reverse-field-metal_photo_reverse_field).

#### Species-based gas continuum in metal models

- `METAL_CONT_EMISSION=abundances_tau` enables a gas and grey-dust continuum
  for both metal networks. The same state supplies the grain balance, H₂ and
  HD line attenuation, and internal photo-reverse field. The selection is
  available through `ChemParams::cont_emission` in C++ and
  `ArcheChemParams.cont_emission` in C. The default remains `lte_table`.
  `METAL_CONT_ESCAPE` selects `step` or `smooth` for the mixture.
  Opt-in tracks are reproducible per executable. Rebuilds can differ at
  the solver's numerical tolerances.

#### Mass per H nucleus

- New `ChemParams::mass_per_h` (C ABI: `ArcheChemParams::mass_per_h`, after
  `saha_nonthermal_tol`; hosts built against the 2.0.1 header must be rebuilt,
  see the API reference for what fails otherwise) chooses the mass
  per H nucleus m_H, ρ = n_H m_H: `Constant` (default, (1 + 4 × 8.33e-2) m_p,
  unchanged output) or `Composition`, m_p Σ_i A_i y_i of the cell's y, so that
  the per-mass quantities follow the cell's He/H, D/H, Li and metals. The
  registry thermo queries take the same choice (`model_mass_per_h`,
  `model_mu_from_y`, `model_gamma_from_y`, `model_T_from_e`; C ABI
  `arche_model_*_mass_per_h`). The collapse applications read
  `PRIM_MASS_PER_H` / `METAL_MASS_PER_H` and the initial He/H `PRIM_YHE` /
  `METAL_YHE` (a He/H off 8.33e-2 needs `composition`). Z_metal fixes the
  metals and the dust per H nucleus with either choice; with `Composition` the
  per-gram grain opacity is the table's times m_H,const / m_H. The gas opacity
  table and the gas–grain heat exchange coefficient keep their one composition;
  the default gas continuum of the models without grains no longer reads the
  table (`ContEmission::abundances_tau`, above). See
  [parameters](parameters.md#mass-per-h-nucleus-prim_mass_per_h-metal_mass_per_h).

#### D⁺ + H₂ → H⁺ + HD: selectable rate coefficient (`dplus_h2_rate`, default unchanged)

- New `ChemParams::dplus_h2_rate` (`DplusH2Rate`) selects the rate coefficient of row 57,
  D⁺ + H₂ → H⁺ + HD, in the four networks that have the row (primordial and metal_grain,
  full and Minimal): `ga08` (default; Glover & Abel 2008 No. 39, the expression of earlier
  versions), `constant` (1.6e-9 cm³ s⁻¹ at every T; AREPO
  `CHEMISTRY_SC` with `CHEM_HIRANO`), `langevin` (2.1e-9; Smith, Adams & Alge 1982, Galli &
  Palla 1998 D8, KROME, the original `CHEMISTRY_SC`) and `faure2024` (1.5e-9; Faure et al.
  2024 Table 1 D5).
  `PRIM_DPLUS_H2_RATE` / `METAL_DPLUS_H2_RATE` in the collapse applications; a choice other than
  `ga08` is written as the root attribute `dplus_h2_rate`. The sources, with the table and
  equation numbers read, are in [physics §3.2.9](physics/03_primordial_network.md).
- The default keeps the rate law. Its output changes at most through the compiler's
  rounding (≲ 10⁻⁴ dex in T).
- The reverse, HD + H⁺ → D⁺ + H₂, is the detailed-balance reverse of row 57 in every network
  (the separate fit of GA08 No. 41 has no forward rate), so it follows the chosen forward
  rate and the pair stays in detailed balance. `prim_chem` and `metal_chem` follow the default.
- Effect of the options against `ga08`: negligible (≲ 0.001 dex) on the primordial free
  fall. In collapses cooled by HD (25–140 K) `langevin` changes T by up to ~0.04 dex and
  y(HD) by up to ~0.1 dex; `constant` and `faure2024` change them by ≲ 0.006 and
  ≲ 0.03 dex. Ionised and hot gas were not run.
- C ABI: `ArcheChemParams::dplus_h2_rate` (offset 252; `ARCHE_DPLUS_H2_RATE_GA08` = 0, `_CONSTANT` = 1, `_LANGEVIN` = 2,
  `_FAURE2024` = 3). `arche_chem_params_init()` writes `GA08`, and 0 is `GA08`, so a zeroed
  struct gives the default. A host that neither calls
  `arche_chem_params_init()` nor zeroes the struct must set the field.

#### Water-chain ion reactions

- New `ChemParams::water_chain_rate22` (default `false`, unchanged output)
  replaces the coefficients of reactions 348 (H₂ + O⁺ → OH⁺ + H), 377
  (H₂ + OH⁺ → H₂O⁺ + H) and 410 (H₂ + H₂O⁺ → H₃O⁺ + H) with the UMIST RATE22
  values (entries #3281, #3284, #3257: 1.35e-9, 1.27e-9 (T/300)^0.18 and
  9.70e-10 cm³ s⁻¹ in place of 1.70e-9, 1.01e-9 and 6.40e-10 cm³ s⁻¹), applied
  at every temperature; the detailed-balance reverses follow. Read by
  `Nakauchi2021` and `Nakauchi2021_Minimal`. `metal_collapse` and
  `arche_collapse_metal_minimal` read `METAL_WATER_CHAIN_RATES` = `default` /
  `rate22` (`run_collapse.sh`: `--metal-water-chain-rates`) and write the root
  attribute `water_chain_rates` for `rate22` only. `metal_chem` stops on a
  non-default value. Not in the C ABI: a C host gets `default`. See
  [parameters](parameters.md#water-chain-ion-reactions-metal_water_chain_rates).

#### O I and C I fine-structure collision coefficients

- New `ChemParams::fs_coef` (`FsCollisionCoef`, defaults unchanged output)
  chooses the collision coefficients of the O I and C I fine-structure cooling:
  O + H `abrahamsson2007` (default), `lique2018` (Lique et al. 2018, Table 2),
  `lique2018_lamda` (the corrected Lique et al. 2018 set of the LAMDA file
  `oatom@lique.dat`; the correction is not published) or `vieira2017` (Vieira &
  Krems 2017); C + H `abrahamsson2007` (default) or `yan2023` (Yan & Babb 2023);
  H₂ `rule` (default, 0.5 or 0.05 times the H coefficient) or `quantum` (Jaquet et
  al. 1992, Schröder et al. 1991, ortho:para = 3); electrons `proton` (default,
  constants) or `quantum` (Bell et al. 1998, Johnson et al. 1987); He `off`
  (default) or `on` (Monteiro & Flower 1987, Staemmler & Flower 1991). Tables are
  interpolated in (ln T, ln k), held below and continued as a power law above.
  Read by `Nakauchi2021` and `Nakauchi2021_Minimal`. `metal_collapse` and
  `arche_collapse_metal_minimal` read `METAL_OI_H_COEF`, `METAL_CI_H_COEF`,
  `METAL_FS_H2_COEF`, `METAL_FS_ELECTRON_COEF`, `METAL_FS_HE` (`run_collapse.sh`:
  `--metal-oi-h-coef`, `--metal-ci-h-coef`, `--metal-fs-h2-coef`,
  `--metal-fs-electron-coef`, `--metal-fs-he`) and write the root attribute
  `fs_collision_coef` only when a choice is not the default. `metal_chem` stops
  on a non-default value. Not in the C ABI: a C host gets the defaults. See
  [parameters](parameters.md#o-i-and-c-i-fine-structure-collision-coefficients).

### Library

#### Abundances stored in single precision

- New registry calls for a host that keeps `y[]` in `float` between steps:
  `model_cell_element_totals`, `model_cell_set_y_float`,
  `model_cell_get_y_float` (C: `arche_model_cell_element_totals`,
  `arche_model_cell_set_y_float`, `arche_model_cell_get_y_float`,
  `ARCHE_N_ELEMENT_TOTALS`). The kernel still computes in `double`.
  `model_cell_set_y_float` moves the float `y` onto element totals that the
  host keeps next to it, also in `float` (H, He, D, Li, C, O, K, Na, Mg, number
  of grains), and onto zero net charge, so that the totals do not drift with the
  number of steps; `model_cell_get_y_float` returns `y` in `float` and the
  totals of the `double` state after the step, rounded to `float` (the element
  totals come back as the same floats), the grains scaled with the rounding of the
  grain volume `Gr_v` so that the next evaporation is that of the `double`
  state. The totals are kept per cell, so the cells may differ in composition.
  See [API reference §7.6](api_reference.md).
- Host cells in the host's type: `HostCell<Real>` (y, element totals, n_H, T, mu,
  gamma in `float` or `double`), `model_step(m, c, HostCell<Real>&, dt, ...)`
  returning `ChemFullRatesOf<Real>` (`ChemFullRatesF` for `float`),
  `model_element_totals` (C: `ArcheHostCellF` / `ArcheHostCellD`,
  `ArcheChemFullRatesF`, `arche_model_step_host_f` / `_d`,
  `arche_model_element_totals_f` / `_d`). The overload follows the type, so the
  same host code builds in `float` and in `double`. In `double` the step is the
  registry calls (copy, `model_step`, copy), bit for bit; in `float` it goes
  through `model_cell_set_y_float` / `get_y_float`. The step does not reset the
  registry cell; `dt`, `ChemParams` and `ChemShielding` stay `double` (a `float`
  time step converts exactly).
- `model_cell_matches(m, c)` (C: `arche_model_cell_matches`): whether a registry
  cell was created from a runtime of the same model. The calls above check it
  before they read or write the cell's `y`.
- Abundances that change slowly lose accuracy in `float`: a change below half
  the float spacing per step is lost (r ≲ 3e-8 of the abundance per step), and
  one of a few spacings is rounded systematically (within 1 % for r ≳ 1e-6). See
  [API reference §7.6](api_reference.md).
- Library: additive; the existing calls and their results are unchanged (a host
  that keeps `y[]` in `double` does not call these).

#### Hall diffusivity

- `arche::MagneticDiffusivities` and the C `ArcheMagneticDiffusivities` carry the
  signed Hall diffusivity `eta_H` [cm² s⁻¹] after `eta_A`; `model_resistivity` /
  `arche_model_resistivity` fill it (η_H = (c²/4π) σ_H / (σ_P² + σ_H²), 0 for
  B = 0 and for a cell without charged particles; NaN where η_O, η_A are NaN).
  η_O and η_A are bit-identical to before. The C struct grew from 16 to 24
  bytes (an ABI change): rebuild header and library together. See
  [`physics/09_magnetic_diffusivity.md`](physics/09_magnetic_diffusivity.md).

#### C ABI: H⁻ photodetachment factor

- `ArcheChemShielding::Hm_photodetach` (new last field, after `E_X_eV`) mirrors
  `ChemShielding::Hm_photodetach`, so a C host can give the H⁻ photodetachment
  rate of its own spectrum (`k_H⁻ = 1.1e-10 J_LW21 Hm_photodetach`);
  `arche_chem_shielding_init()` sets 1, the value the C API used before.  The
  struct grew by one double: rebuild header and library together.

#### C ABI: model choices

- `ArcheChemParams` carries `grain_balance`, `photo_reverse_field` and
  `h2heat_ncr` as `int`s with the values `ARCHE_GRAIN_BALANCE_*`,
  `ARCHE_PHOTO_REVERSE_FIELD_*` and `ARCHE_H2HEAT_NCR_*` (the numeric values of
  the C++ enumerations). `arche_chem_params_init()` sets the C++ defaults
  (`EMITTER_FIELD`, `MIX`, `CASCADE`); a C host that wants the earlier model
  sets `TGAS_FIELD`, `TGAS` and `OMUKAI2000`. Another value makes a step fail with
  `ARCHE_ERR_INVALID_ARGUMENT` for every model. `h2heat_cascade` is not
  mirrored: `ARCHE_H2HEAT_NCR_CASCADE` uses its default sub-options.
- ABI change: the three fields follow `integrator` (offsets 160, 164, 168 on the
  64-bit ABIs). With the other fields of this release `ArcheChemParams` grows from 152 to
  256 bytes, and no offset of 2.0.1 moves. C hosts built against an earlier header must
  be rebuilt (see the API reference for what fails otherwise).

#### NaN and Inf checks with fast floating-point flags (bug fix, host code)

- Headers warn about unsupported fast-math flags. NaN and Inf checks use bit tests
  under fast-math or finite-math-only and `<cmath>` otherwise. See [host flags](getting_started.md#floating-point-flags-of-the-host--ffast-math-icx).

#### Unused constants of `core/state.h`

- Removed: the namespace `arche::numerics` with `eps_gaussj`, `eps_it_prim`,
  `eps_it_metal`, `eps_y` and `nH_eq`. Nothing in ARCHE used them. The default Saha
  threshold is `ChemParams::saha_threshold_nH`.

### Collapse applications

#### Default stop density of 10²¹ cm⁻³ (default change, collapse applications)

- `PRIM_XNH_STOP` and `METAL_XNH_STOP`, and `COMMON_XNH_STOP` in
  `params/default.conf`, now default to 10²¹ cm⁻³. To restore the previous limit, set
  `PRIM_XNH_STOP=1e23` or `METAL_XNH_STOP=1e23`, or give `run_collapse.sh`
  `--common-xnh-stop 1e23`. `COMMON_XNH_STOP` is a key of the parameter file and is not
  read from the environment.
  See [Chapter 1, §1.2.4](physics/01_collapse_dynamics.md#124-end-of-a-run) for the
  limits of the one-zone model.
- Output: The run stops when n_H > 10²¹ cm⁻³. Earlier rows are unchanged, but
  the last row and the final T, abundances and Jeans mass differ.
- The n_H axis of the figures of `analyze_collapse.py` ends at 10²¹ cm⁻³, or at the decade
  in which a run that goes further ends.
- The [resampling guide](../tools/resample_collapse.md) corrects the default
  grid size to 250 bins of 0.1 dex.

#### Invalid settings of the collapse applications (bug fix)

- `prim_collapse`, `metal_collapse` and their minimal variants end with an `ERROR` line and
  exit code 1 on every invalid setting. Some values aborted the process (exit code 134):
  the tolerances, the Saha and the solver settings, a combination that `chem_full_step`
  rejects, a missing chemistry table, an output directory that cannot be created.
- `nan` and `inf` are refused, except `inf` for `*_CR_ATTEN_COL_DENS`,
  `PRIM_SUBSTEP_MAX_NNUC` and `*_SAHA_NT_TOL`. They ran to an abnormal end with exit code 0,
  aborted, or never finished (`PRIM_ZETA0=inf`).
- Integers may be written in exponent notation: `PRIM_MAX_ITER=1e6` ran 1 step, and
  `run_collapse.sh` refused it for `--prim-n-init-steps` and `--metal-n-init-steps`.
- Values that were read in part are refused: `PRIM_RTOL=1e-4x` ran with 1e-4, and
  `PRIM_OUTPUT_STRIDE=2.5` with 2.
- `*_FRET_TABLE`: a line that is not two numbers was skipped, and f_ret ≤ 0 or a descending
  nH was accepted. Each now stops the run. Start a header line with `#`.
- With valid settings the results are unchanged.

#### Runs that failed or were reported as normal (bug fix)

- A step that changes log₁₀ T or log₁₀ e by more than 0.5 dex, or gives T ≤ 0, ends the run
  with the new `exit_code` 6 (`NonPhysical`). The stop density was tested first, so a run
  whose last step jumped by decades in T ended as normal. An abnormal end records the states before and after the last step in root
  attributes ([`output_schema.md`](output_schema.md)).
- `prim_collapse` and `metal_collapse` exit with code 1 when they cannot create the output
  file; they exited with 0.
- Runs with ζ₀ > 0 and f_ret ≤ 0.03 (Z ~ 10⁻⁷–3 × 10⁻⁵ Z☉) no longer stop with
  `solver_failed` at T ~ 5 × 10⁶ K, where a critical-density ratio overflowed. The CO, OH and
  H₂O cooling is finite for an input with y(H₂) > 1; it was NaN.
- Runs that ended normally are unchanged.

#### Jeans mass and critical field (output change)

- The `M_J` dataset of `prim_collapse` and `metal_collapse` is the mass of a
  uniform sphere of diameter λ_J, (π/6) ρ λ_J³, and `B_cr` is Nakauchi et al.
  (2021) eq. 43 with this M_J, (4π G M_J ρ / λ_J)^½. Both used the sphere of
  radius λ_J, (4π/3) ρ λ_J³, before: `M_J` is now 8 times (0.903 dex) and
  `B_cr` √8 = 2.83 times (0.452 dex) smaller. No other dataset changes; neither
  quantity feeds back on the evolution. In the
  Nakauchi et al. (2021) Fig. 11 example the white B_crit curve moves down by
  0.452 dex, and the density from which Rm(B_crit) < 1 (ζ_ion = 0) rises by up to
  ~0.4 dex. See
  [`output_schema.md`](output_schema.md#definition-of-m_j-and-b_cr) and
  [`physics/01_collapse_dynamics.md`](physics/01_collapse_dynamics.md) §1.1.5.

#### Initial D/H

- `prim_collapse` reads the initial D/H number ratio `PRIM_YD` (default
  2.58e-5, the abundance set's; D in all its species) and writes the root
  attribute `ic_y_D` for a value off the default. A value that leaves
  y(D) = y_D − y(D⁺) − y(HD) < 0 stops the run before the first step (exit
  code 1); `PRIM_YD=0` with `PRIM_YHD=0` runs without deuterium. Environment
  only.

#### γ of the gamma-dependent collapse factor

- New `PRIM_FF_GAMMA_SOURCE` / `METAL_FF_GAMMA_SOURCE` (and `--*-ff-gamma-source` of
  `run_collapse.sh`) choose the γ of the gamma-dependent collapse factor: `adiabatic`
  (default, unchanged output) or `effective`, the dlnP/dlnρ of the trajectory that
  Higuchi, Machida & Susa (2018) and Omukai et al. (2005) use. See
  [parameters](parameters.md#gamma-dependent-collapse-factor-prim_ff_gamma-metal_ff_gamma).

### Documentation and tests

#### Documentation of the numerical methods

- New: `docs/numerics/`, the time integration, the Newton iteration, the linear systems,
  the step-size control and the conservation of the elements and the charge, with their
  sources. The details of the solver in `docs/api_reference.md` §8 moved there.

#### H + OH, grain cross section and H₂ formation heat (documentation, no result change)

- Chapter 4 §4.2.4 explains how Field, Adams & Smith (1980, Table 1) estimated
  the H + OH → H₂O + γ rate at 20–300 K from three-body data at 230–300 K, and that
  the KIDA value is up to 110 times lower (at 28 K).
- Chapter 5 §5.1.2 derives the grain cross section from N21 and compares it with the
  H₂ formation rates of Hollenbach & McKee (1979) and Omukai (2000). The [parameter
  guide](parameters.md) gives the 0.672–4.03 eV range of the grain H₂ formation
  heat with `cascade`.

#### Source of the LTE gas opacity at 1000–7000 K (documentation and test, no result change)

- The `k_prm` entries at 1000–7000 K come from Lenzuni, Chernoff & Salpeter
  (1991, Table 11A; X = 0.72). Their values fit a Planck mean without the Lyman
  continuum but with H bound-free absorption from n ≥ 2. This explains the excess
  of the abundance-based mean where the Lyman continuum dominates.
- The opacity test in `tests/gas_mean_opacity.cc` now covers the
  excited levels at 4000–7000 K. The model still uses only the ground level.

#### Example figures

- The scripts and figures of `examples/nakauchi2019` and `examples/nakauchi2021` and the
  Quick Start figures use the default model choices of this version. The scripts of
  `nakauchi2021` hold the choices of the paper as commented lines.

#### Continuous integration

- The jobs of `.github/workflows/collapse-tests.yml` run on pull requests to the
  public repository `astro-sim-lab/arche`. In other repositories a pull request
  skips them (no runner starts); a start by hand (`workflow_dispatch`) runs them
  anywhere.

## 2.0.1

ARCHE 2.0.1 fixes the switch of the grain reactions, the Newton iteration of the
metal network, the HD line cooling above T ≈ 6.8e3 K and the start of a Saha step
of the grain evaporation, and builds with Intel `icpx` on AMD processors. The
library API and ABI are those of 2.0.0. Numerical output is not bit-identical to
2.0.0; each fix below states how much the results change.

### Fixes

- The grain reactions of the metal networks (grain charge transfer and
  grain-surface reactions) are switched off when the grain volume falls below
  1e-10 of the volume of the cold grains, instead of at a grain temperature of
  1.025 max(T_ir, T_pyr, T_ol). The old switch is where an earlier, linear
  grain-volume law reached zero; with the current law about 2% of the grains
  remain there, and the step in the chemical cooling held the gas temperature at
  the switch: a metal Minimal collapse with Z = 1 Z☉, ζ = 1e-15 s⁻¹ and
  f_ret = 10 took 124 s and now takes 21 s. The rates already scale with the
  remaining grains, so the new switch is a negligible step. While grains remain
  they keep capturing electrons, which removes a jump of the electron abundance
  by up to 4 dex at the old switch. T changes by at most 2.8e-3 dex (metal
  Minimal, Z = 1 Z☉) and 2.8e-6 dex (metal full); the abundances of e⁻, Mg⁺ and
  the charged grains change within 0.1–0.7 dex of n_H around the grain
  evaporation (n_H ≈ 1e15–1e17 cm⁻³). The primordial networks are unchanged.
- The Newton iterations of the metal network (`Nakauchi2021`) include how the
  grain-surface rate coefficients depend on the physisorbed H2 and H2O and on the
  chemisorbed H and D (surface coverage). Without it the iteration for the
  physisorbed H2 oscillated where its desorption depends on its own coverage, and
  every step fell back to the slower fixed-temperature solve: a metal collapse with
  Z = 1 Z☉ and ζ = 1e-15 s⁻¹ took up to 24 min and now takes under 2 min. The
  equations are unchanged; the results change within the solver tolerance (T by
  less than 1e-3 dex, abundances above 1e-10 by less than 1e-2 dex, except where a
  steep front moves by at most 0.005 dex in n_H). The minimal networks and the
  primordial networks are unchanged.
- The HD line escape fraction is bounded by 1. Its α(T) fit turns negative above
  T ≈ 6.8e3 K, where the formula gives an escape fraction above 1 and, for a large
  HD column, overflows. Where the continuum is optically thick enough that
  exp(−τ_cnt) underflows to 0, the HD cooling is now 0 instead of 0 · ∞ = NaN. The
  NaN had stopped metal collapses with `solver_failed` (exit code 5) near
  n_H ≈ 2.6e22 cm⁻³ and T ≈ 1.7e4 K, for example Z = 1e-5 Z☉ with f_ret = 10.
  In collapses that did not stop, T changes by at most 9e-13 dex.
- A step of the grain evaporation in its Saha regime (n_H > 1e18 cm⁻³) starts
  from non-negative amounts of the metals still locked in the grains. On the last
  step of a complete evaporation, an amount that the release drains could start a
  rounding error below 0; the step was then rejected and the collapse stopped with
  `solver_failed` (exit code 5). Whether this happened depended on whether the
  build fuses multiply-adds: with `g++ -march=native` it stopped the metal
  collapses with f_ret = 10, Z = 1e-3, 1e-4 and 1e-6 Z☉ and ζ = 1e-19, 1e-17 and
  1e-15 s⁻¹, which now reach n_H = 1e20 cm⁻³. Only the start of that step
  changes; collapses that did not stop change by less than 1e-9 (relative).

### Build

- With Intel `icpx`, ARCHE compiles with `-march=native` instead of `-xHost`.
  The `-x` options embed an Intel-only processor check, so a binary built with
  `-xHost` aborts on AMD processors. On an Intel processor the two flags gave
  bit-identical output in the four collapses compared (primordial and metal,
  full and minimal networks).
- New CMake cache variable `ARCHE_MARCH` (default `native`) sets the
  `-march=<value>` flag; an empty value adds none. See
  [Getting Started](getting_started.md#target-cpu-arche_march).
- The CPU and floating-point flags (`-march`, and `-fp-model=precise` with
  `icpx`) are applied in every build type, not only `Release`. An unset
  `CMAKE_BUILD_TYPE` defaults to `Release` when ARCHE is the top-level project.
- These flags are no longer part of the usage requirements of `arche::arche`.
  A project that links libarche (installed, or through `add_subdirectory`)
  keeps its own CPU and floating-point flags; before, it received `-march=native`
  (GNU) or `-xHost -fp-model=precise` (`icpx`) in its `Release` build.

### Tests

- New collapse tests in [`tests/collapse/`](../tests/collapse/README.md): 160
  one-zone collapses over the four networks, ζ, f_ret, Z and J_LW21, each of which
  must reach n_H = 1e23 cm⁻³ normally within a wall-time gate, and a comparison of
  the temperature tracks of 16 of them across builds (`icpx`, and `g++` without
  `-march`). `tools/ci/run_local.sh` builds ARCHE and runs them on a local machine.
- The GitHub Actions workflow `.github/workflows/collapse-tests.yml` runs them,
  together with an `ARCHE_XRAY=ON` build and the
  [`integration/`](../integration/README.md) consumers of an installed ARCHE, on
  pull requests that change the code, the data, the build or the tests (`src/`,
  `data/`, `CMakeLists.txt`, `cmake/`, `tests/`, `tools/ci/`, `integration/`,
  `params/`, `run_collapse.sh`, `.github/workflows/`), and on demand. A pull
  request that changes only documentation does not run it.

## 2.0.0

ARCHE 2.0.0 solves every model with one error-controlled integrator, moves the
grain evaporation into the library, and adds Ohmic and ambipolar magnetic
diffusivities. The library API and ABI change incompatibly: code written against
1.x must be updated and rebuilt (see [Migrating from 1.x](#migrating-from-1x)).
Numerical output is not bit-identical to 1.1.0.

### Breaking changes

**Library API (C++ and C)**

- `chem_step_prim`, `chem_step_prim_minimal`, `chem_step_metal_minimal`,
  `chem_step_metal` and their return type `ChemRates` are removed. Use
  `chem_full_step_*` or the registry entry point `model_step`.
- `ChemShielding::tau_cnt` and `ChemShielding::esc_cnt` (C: the same fields of
  `ArcheChemShielding`) are removed. Pass the continuum shielding column
  `cnt_column = rho*L` [g cm⁻²] instead (0 = optically thin). The kernel derives
  the continuum depth from it at every state it evaluates and returns the end
  state's `tau_cnt` and `esc_cnt` in `ChemFullRates`.
- `ChemFullRates` changes meaning: the cooling and heating rates are means over
  the requested interval, and the opacities, continuum depth and grain
  temperature are those of the interval's end state. The new field `status`
  (`SolveStatus`) reports the internal steps and the failure reason.
- The metal networks carry the metals locked in the dust as species:
  - `Nakauchi2021`: 89 → 95 species (`C_s`, `O_s`, `Mg_s`, `Na_s`, `K_s`, `Gr_v`
    at indices 89–94; indices 0–88 are unchanged). `ARCHE_METAL_NSP` is 95.
  - `Nakauchi2021_Minimal`: 40 → 44 species (`C_s`, `O_s`, `Mg_s`, `Gr_v` at
    40–43). `ChemStateMetalMinimal` is `ChemState<44>`.
- The C structs `ArcheChemParams`, `ArcheChemShielding` and
  `ArcheChemFullRates` change layout.

**Build**

- The CMake option `ARCHE_SUBCYCLE` is removed.
- The installed package version is 2.0.0 with `SameMajorVersion` compatibility:
  `find_package(arche 1.x)` does not accept it. Request `find_package(arche 2)`
  or no version.

**Collapse applications**

- There is no temperature ceiling (1.x stopped at T > 10⁵ K). `exit_code` `2` is
  unused, and `5` now means that `chem_full_step` returned `solver_failed`.
- The metal output dataset `y` has 95 columns (44 for the minimal network).
  `schema_version` stays `2`: no dataset name changes.

### New features

- **Error-controlled integrator** (`solve/integrator.h`). Every model advances
  through backward-Euler Newton steps on the abundances and the internal energy,
  with the local error controlled by step doubling, a fixed-temperature fallback
  with a bracketed temperature root, and a Saha regime above
  `saha_threshold_nH`. New `ChemParams` fields: `rtol`, `atol`, `rtol_T`
  (defaults `1e-4`, `1e-14`, `1e-4`), `internal_max_steps`, `internal_max_step`,
  `use_saha`, `saha_threshold_nH`, `saha_nonthermal_tol`. The collapse
  applications read them from `PRIM_*` / `METAL_*` environment variables
  ([`parameters.md`](parameters.md)).
- **Step-size hint.** A call starts from the step size the previous call of the
  same cell proposed, when its conditions changed by at most 10%.
  `model_cell_reset` clears it.
- **Grain evaporation in the library** (`solve/grain_evaporation.h`). The metals
  locked in the dust return to the gas inside the call as the grains evaporate,
  and the conservation projection counts them toward their elements.
- **Magnetic diffusivities.** `arche::model_resistivity` / C
  `arche_model_resistivity` return the Ohmic and ambipolar diffusivities of a cell
  for all four models ([`physics/09_magnetic_diffusivity.md`](physics/09_magnetic_diffusivity.md)). The
  application `magnetic_reynolds` evaluates the magnetic Reynolds number along a
  collapse output, and `examples/nakauchi2021` reproduces Figure 11 of Nakauchi,
  Omukai & Susa (2021).
- **C API.** `ArcheChemParams` carries the integrator fields above;
  `ArcheChemFullRates` adds `tau_cnt`, `esc_cnt`, the `SolveStatus` counters,
  `saha_nonthermal_shift`, `input_charge_imbalance` and `input_neutralized`. The outcome codes in `failure_reason` and
  `last_failure` are named `ARCHE_SOLVE_*` ([`api_reference.md`](api_reference.md)
  §6).

### Fixes and behaviour changes

- Lyman-Werner photodissociation of H₂ and HD and photodetachment of H⁻ enter the
  implicit right-hand side and Jacobian of the network steps instead of being
  applied after each step.
- The H₂ self-shielding exponent α of Wolcott-Green & Haiman (2019, eqs. 7–8),
  fitted for T ≤ 8000 K, keeps its 8000 K value above 8000 K, so the shielding
  factor stays ≤ 1.
- Carriers of an element whose total is exactly zero are reset to zero before the
  conservation projection, so a rounding residue no longer blocks it (metal
  networks at Z = 0).
- The temperature inversion `model_T_from_e` uses secant iteration in log T with a
  bisection fallback; `T -> e -> T` round trips stay within 1.6e-12 relative for
  T ≥ 10 K.
- A charged input state is neutralised once, element totals kept, before the
  first internal step when its imbalance exceeds the error weights, and rejected
  with `std::invalid_argument` when that would shift a species by more than 1e-2
  of itself, unless the net charge is at most `atol`: such an imbalance is moved
  onto the electrons instead. `SolveStatus` reports `input_charge_imbalance` and
  `input_neutralized` (C: the same fields of `ArcheChemFullRates`). 1.1.0 repaired
  such a state at every step without reporting it.
- The metals locked in the dust are released when the grain temperature reaches
  0.975 T_pyr; 1.1.0 compared the gas temperature. Where the gas is much hotter
  than the grains the release moves to higher density: with
  `Nakauchi2021_Minimal` at ζ = 1e-17 s⁻¹ and Z = 1e-6, half of the Mg is back in
  the gas at n_H = 2.0e16 cm⁻³ instead of 4.8e11 cm⁻³ (where 1.1.0 had T = 1274 K
  and T_gr = 429 K). At Z = 1e-5 and 1e-3 the density changes by ≤ 1.1%.
- Outside its table the gas continuum opacity takes the table's edge value: the
  row's last tabulated value above the tabulated density range, and the 750 K value
  below 750 K. 1.1.0 returned 1e5 cm² g⁻¹ and 0 there; at n_H = 1e19 cm⁻³ the
  former is 8 decades above the edge value for T < 1310 K. Below log R = −5
  (R = ρ / T₆³) the opacity is still 0.
- The grain temperature solver keeps an initial guess that is already an exact
  root; it set T_gr = T_gas whenever the residual vanished at the guess (as in
  1.1.0). Warm-started from its own previous result, the solver hits an exact root
  most often in builds without FMA contraction (e.g. clang without
  `-march=native`), where the jump in grain cooling stopped metal collapses with
  e ≤ 0 before this fix.
- Collisional ionisation of H, He and He⁺ (`r0`, `r2`, `r4`): below
  T* = 11959 K, 15512 K and 85254 K the fit's prefactor k exp(ΔE/kT) is held at its
  value at T*. The eighth-order fits otherwise grow without bound below T* (by
  1e17, 1e28 and 1e112 at 1000 K), and so do the three-body recombinations derived
  from them by detailed balance.
- H + Li → LiH + γ (Bovino et al. 2011, reaction 3) is held at its value at its
  minimum, T* = 13722 K, above T*. The fit otherwise overflows near 1.2e5 K.
- Primordial reaction table: the detailed-balance constants (delE, Cmass) of 111
  of the 139 rows are the values implied by the Saha formation reactions, to six
  significant digits instead of three, so the network's equilibrium coincides with
  the Saha branch. delE changes by ≤ 1.2% and Cmass by ≤ 0.6%; at 866 K the reverse
  rates of the H, He and H₂ rows change by up to a factor 1.51
  (e + H₃⁺ → H + H₂).
- A call whose attempts keep being rejected for a cause other than the local
  error stops once those rejections shorten the step below the interval's
  resolution 8ε·dt, after at most ~25 shortenings, with
  `SolveFailure::no_progress`; `last_failure` is then the cause of the narrowest
  refused attempt. The error control itself may take the step below 8ε·dt (a
  stiff start). `SolveStatus` adds `rejections_by_reason`,
  `last_failure_run` and `last_failure_run_h` (C: the same fields, sized by
  `ARCHE_SOLVE_COUNT`).
- README Quick Start case 3 uses `J_LW21 = 1e5`.
- The HDF5 `description` attribute of the collapse outputs reads
  `"zero-metal one-zone collapse CR<tag>"` and
  `"metal_grain one-zone collapse CR<tag> Z<tag>"`.

### Known limitations

- Without the 1.x ceiling the temperature can exceed 1e6 K, where the gas
  opacity is extrapolated beyond its table and the rate coefficients and cooling
  functions are used above 1e5 K, the limit to which 1.x was run. With
  `J_LW21 = 1e5` (README case 3) T passes 1e6 K at n_H = 8.1e22 cm⁻³
  (`Nakauchi2019`; 5.5e22 cm⁻³ for `Nakauchi2019_Minimal`) and reaches 1.16e6 K
  (1.49e6 K) at 1e23 cm⁻³.
- `rtol`, `atol` and `rtol_T` bound the local error of each internal step, not the
  accuracy of a call: the error accumulated over a call falls only as about
  `rtol`^½ ([`api_reference.md`](api_reference.md) §8).
- Abundances below `atol` are not error-controlled. Where every charged particle
  lies below it, the ambipolar diffusivity depends on `atol` by several decades
  ([`physics/09_magnetic_diffusivity.md`](physics/09_magnetic_diffusivity.md)).

### Migrating from 1.x

1. Replace calls of `chem_step_*` by `chem_full_step_*` (or `model_step`) and read
   the scalar rates from `ChemFullRates`.
2. Stop computing `tau_cnt` / `esc_cnt` from the previous step's opacities: set
   `ChemShielding::cnt_column = rho*L` every call.
3. Size metal abundance vectors by `ARCHE_METAL_NSP` / `model_n_species()` (95 and
   44), and initialise the dust species as described in
   [`api_reference.md`](api_reference.md) §2 (grain evaporation). Look species up
   by name rather than by literal index (§4).
4. Initialise every C struct with `arche_chem_params_init` /
   `arche_chem_shielding_init` before setting fields, and rebuild against the 2.0
   headers and `libarche.a`.
5. Pass charge-neutral states; check `status.input_neutralized` to find where the
   caller produces charged ones.
6. On `solver_failed` the cell is unchanged and `status.reason` gives the cause.
   The kernel has already shortened its internal steps; a `no_progress` failure
   can still succeed when the interval is split into shorter calls
   ([`api_reference.md`](api_reference.md) §6).
7. Re-generate any stored reference outputs: results change at the level of the
   integrator tolerances.
