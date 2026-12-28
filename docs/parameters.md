# Environment Variable Reference

For direct binary execution (`prim_collapse`, `metal_collapse`, `prim_chem`, `metal_chem`,
`magnetic_reynolds`),
parameters are set as environment variables before invoking a binary.
Unset (or empty) optional variables fall back to their listed defaults.

`prim_collapse` and `metal_collapse` (and their minimal variants) check the settings
they read.  A numeric value must be a number as a whole (`1e-4x` is refused), finite and in the
listed range; an integer may be written as `1000000` or `1e6`, not `2.5`.  `inf` is accepted only by
`*_CR_ATTEN_COL_DENS` (no attenuation), `PRIM_SUBSTEP_MAX_NNUC` and `*_SAHA_NT_TOL` (no
limit).  An invalid setting, or a combination the library rejects, prints an `ERROR` line on
stderr and ends the run with exit code 1 before the first step.

For `run_collapse.sh`, parameters can be provided by:
- `params/default.conf` (loaded by default; required unless `--no-config`)
- `--config <file>` (custom parameter file)
- environment variables
- CLI options (`--prim-*`, `--metal-*`, ...)

Precedence in `run_collapse.sh` is:
1. CLI options
2. environment variables
3. config file

---

## `prim_collapse` — zero-metal one-zone collapse

| Variable | Required | Default | Description |
|---|---|---|---|
| `PRIM_ZETA0` | **yes** | — | CR ionization rate ζ₀ [s⁻¹].  Example: `1e-17` |
| `PRIM_OUTDIR` | no | `results/prim/h5` | Output directory for HDF5 files |
| `PRIM_FF_RET` | no | `1.0` | Free-fall retardation factor f_ret.  `1.0` = standard free-fall; `> 1` slows collapse.  Ignored when `PRIM_FRET_TABLE` or `PRIM_FF_GAMMA` is set |
| `PRIM_FRET_TABLE` | no | *(unset)* | Path to a 2-column ASCII table `nH [cm⁻³]  f_ret` (step-function, ratchet-forward).  Rows in ascending nH with f_ret > 0; blank lines and lines starting with `#` are skipped, any other line stops the run.  When set, overrides `PRIM_FF_RET`; filename gets `_fret-step` suffix.  Ignored when `PRIM_FF_GAMMA` is set |
| `PRIM_FF_GAMMA` | no | *(unset)* | Enable gamma-dependent collapse factor (flag; set to `1`).  Uses `t_eff = t_ff / sqrt(1−f(γ))` (Higuchi+2018 Eq.5-7), with γ chosen by `PRIM_FF_GAMMA_SOURCE`; see [Gamma-dependent collapse factor](#gamma-dependent-collapse-factor-prim_ff_gamma-metal_ff_gamma).  Overrides `PRIM_FF_RET` and `PRIM_FRET_TABLE`; filename gets `_fret-gamma` suffix |
| `PRIM_FF_GAMMA_SOURCE` | no | `adiabatic` | γ passed to f(γ) in the `PRIM_FF_GAMMA` mode (case-insensitive): `adiabatic` = the adiabatic index of the equation of state, f not limited (the behaviour of earlier versions); `effective` = γ_eff ≡ dlnP/dlnρ of the trajectory, f ≤ 0.95, free fall until γ_eff first falls below 1.  An unknown name, or `effective` without `PRIM_FF_GAMMA`, stops the run before the first step (exit code 1) |
| `PRIM_XNH0` | no | `0.1` | Initial H number density [cm⁻³] |
| `PRIM_TK0` | no | `100.0` | Initial gas temperature [K] |
| `PRIM_YE0` | no | `1e-4` | Initial electron fraction y(e⁻) = y(H⁺).  Must be in [0, 1) |
| `PRIM_YH2` | no | `6e-7` | Initial H₂ fraction.  Must be in [0, 0.5) |
| `PRIM_YHD` | no | `4e-10` | Initial HD fraction.  Must be ≥ 0.  y(H) = 1 − y(H⁺) − 2·y(H₂) − y(HD) must remain > 0 |
| `PRIM_ABUNDANCE_SET` | no | `solar` | Abundance preset (`solar`, `default`, `alpha-enhanced`).  For primordial species, all presets currently use identical values |
| `PRIM_YHE` | no | `8.33e-2` (the preset's) | Initial He/H number ratio y(He).  Must be finite and ≥ 0.  A value other than the preset's adds the root attribute `ic_y_He` and needs `PRIM_MASS_PER_H=composition`: with `constant` (which assumes He/H = 8.33e-2) the run stops before the first step (exit code 1) |
| `PRIM_YD` | no | `2.58e-5` (the preset's) | Initial D/H number ratio, D in all its species (`collapse_primordial` only).  Must be finite and ≥ 0, and leave y(D) = y_D − y(HD) ≥ 0 (otherwise the run stops before the first step, exit code 1); `PRIM_YD=0 PRIM_YHD=0` runs without deuterium.  A value other than the preset's adds the root attribute `ic_y_D`.  The constant mass per H nucleus ignores D, so no `PRIM_MASS_PER_H` check |
| `PRIM_MASS_PER_H` | no | `constant` | Mass per H nucleus m_H (ρ = n_H m_H), case-insensitive: `constant` = (1 + 4 × 8.33e-2) m_p (the behaviour of earlier versions, bit for bit); `composition` = m_p Σ_i A_i y_i of the cell's y.  See [Mass per H nucleus](#mass-per-h-nucleus-prim_mass_per_h-metal_mass_per_h).  `composition` adds the root attribute `mass_per_h`; an unknown name stops the run before the first step (exit code 1) |
| `PRIM_H2HEAT_NCR` | no | `cascade` | Critical density of the H₂ formation heating, case-insensitive: `cascade` (the default), `omukai2000` (the default before; the expression of earlier versions, bit for bit), `lique2015`, `lique2015_extrap`, `lique2015_l20`.  See [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr).  A value other than `omukai2000`, the default `cascade` included, adds the root attribute `h2heat_ncr`; an unknown name stops the run before the first step (exit code 1) |
| `PRIM_H2HEAT_CASCADE_SPLIT`, `_HIGHV`, `_ROT`, `_XROT`, `_LOWT` | no | see the section | Sub-options of `PRIM_H2HEAT_NCR=cascade` (case-insensitive).  See [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr).  An unknown name, or a non-default value without `PRIM_H2HEAT_NCR=cascade`, stops the run with exit code 1 |
| `PRIM_LW_CROSS_SHIELD` | no | `wg11` | Lyman-Werner cross-shielding (`ChemParams::lw_cross_shield`): `wg11` = H I shields H₂ and HD, H₂ shields HD: the factors of Wolcott-Green & Haiman (2011, eq. 12, Table 1) multiply ARCHE's self-shielding as in their eqs. 11 and 13 (for H₂ the self-shielding is WG19's, not their eq. 8, so their factor-of-two accuracy is not established for the product), with the app's columns N(H I) = y(H) n_H L_sh,H and N(H₂); `none` = each molecule by its own column only (the rates before the option).  No effect for `PRIM_JLW21` = 0.  `none` adds the root attribute `lw_cross_shield = none`; an unknown name stops the run before the first step (exit code 1).  Read by `collapse_primordial` only (the `prim_chem` application always uses `wg11`).  Docs/physics chapter 7, §7.1.1 |
| `PRIM_PHOTO_REVERSE_LEVELS` | no | `populations` | Entrance levels of the photon reverse of case-B recombination, H + γ → H⁺ + e (`ChemParams::photo_reverse_levels`): `populations` = photoionization from n ≥ 2 weighted by the H(n) populations of the local excitation solve, k_rev × W, W = b₂[4s f₂ₛ + (4/3)(1 − s) f₂ₚ] + f₃ b₃ + f₄ b₄ + (f₅ + f₍>5₎) b₅, bₙ = xₙ/xₙ^LTE, fₙ = αₙ/α_B (W = 1 in LTE); `lte` = every level at LTE (W = 1).  `lte` adds the root attribute `photo_reverse_levels = lte`; an unknown name stops the run before the first step (exit code 1).  Read by `collapse_primordial` only (the `prim_chem` application always uses `populations`).  Docs/physics chapter 3, §3.1.2 |
| `PRIM_HD_COOLING` | no | `ncr` | HD line cooling coefficient (`ChemParams::hd_cooling`): `ncr` = L_LTE [1 + (n_cr/n_H)^0.55]^(−1/0.55), n_cr = L_LTE/L_low, between the LTE fit of Coppola, Lodi & Tennyson (2011, eq. 7, Table 1) and the low-density limit (Lipovka et al. 2005 eq. 5 above 181.87 K, Galli & Palla 1998 eq. A.8 below), the exponent fitted to Lipovka et al. (2005) eq. 4 at 100–10³ K; never above L_LTE; `lipovka2005` = Lipovka et al. (2005) eq. 4 at every temperature, n_H held at 10⁸ cm⁻³ above, ∝ n_H below 1 cm⁻³ (the coefficient of earlier versions, bit for bit).  The root attribute `hd_cooling` records the choice in every output file (absent in files written before the option, which used `lipovka2005`); an unknown name stops the run before the first step (exit code 1).  Read by `collapse_primordial` only (the `prim_chem` application always uses `ncr`).  Docs/physics chapter 6, §6.1.4 |
| `PRIM_DPLUS_H2_RATE` | no | `ga08` | Rate coefficient of D⁺ + H₂ → H⁺ + HD (`ChemParams::dplus_h2_rate`): `ga08` = Glover & Abel (2008) No. 39, (0.417 + 0.846 log₁₀T − 0.137 log₁₀²T) × 10⁻⁹ cm³ s⁻¹, extrapolated beyond the 600 K source upper limit through 10,000 K, held at its 10,000 K value above that temperature, and floored at zero; `constant` = 1.6e-9 cm³ s⁻¹ at every T (AREPO `CHEMISTRY_SC` with `CHEM_HIRANO`; inside the scatter of the quantum, QCT and RPMD calculations at 20–100 K); `langevin` = 2.1e-9 cm³ s⁻¹ (the Langevin rate: Smith, Adams & Alge 1982, Galli & Palla 1998 D8, KROME, the original AREPO `CHEMISTRY_SC`); `faure2024` = 1.5e-9 cm³ s⁻¹ (Faure et al. 2024 Table 1 D5).  Sources: [physics §3.2.9](physics/03_primordial_network.md).  The reverse HD + H⁺ → D⁺ + H₂ follows from detailed balance with the chosen forward rate.  Another value stops the run with exit code 1; a choice other than `ga08` is announced on stdout and written as the root attribute `dplus_h2_rate` ([output_schema.md](output_schema.md)) |
| `PRIM_LW_SPECTRUM` | no | `flat` | Spectral shape below 13.6 eV for the H⁻ photodetachment, case-insensitive: `flat` (the rate of earlier versions, bit for bit), `powerlaw` (J_ν ∝ ν⁻¹), `blackbody` (with `PRIM_LW_TBB`).  `PRIM_JLW21` stays the intensity at 12.4 eV.  See [LW spectrum](#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum).  A value other than `flat` adds the root attributes `lw_spectrum` and `Hm_photodetach`; an unknown name stops the run before the first step (exit code 1) |
| `PRIM_LW_TBB` | with `blackbody` | — | Black-body temperature [K], 1e3–1e7.  Required with `PRIM_LW_SPECTRUM=blackbody` and rejected without it (exit code 1) |
| `PRIM_H2HEAT_CASCADE_GRAIN`, `_GRAIN_WEIGHTS` | no | *(unset)* | Not read (the primordial model has no grains); a value other than `silicate`, or any weights, stops the run with exit code 1 |
| `PRIM_INTEGRATOR` | no | `be` | Time discretisation of the chemistry's network steps (`ChemParams::integrator`), case-insensitive: `be` (or `backward_euler`) = backward Euler, the default; `bdf2` = backward Euler, continued with BDF of order 1–2 in a call that backward Euler does not finish in three attempts (see `docs/api_reference.md`, `ChemParams`; the method: [numerics, §5.1.1](numerics/05_optional_integrators.md)).  `bdf2` is announced on stdout; an unknown name stops the run before the first step (exit code 1) |
| `PRIM_OUTPUT_STRIDE` | no | `10` | Write one HDF5 row every N integration steps |
| `PRIM_MAX_ITER` | no | `1000000` | Maximum number of integration steps |
| `PRIM_DT_FACTOR` | no | `1e-3` | Timestep factor for regular steps (> 0) |
| `PRIM_DT_FACTOR_INIT` | no | `1e-8` | Timestep factor for the first `PRIM_N_INIT_STEPS` steps (> 0) |
| `PRIM_N_INIT_STEPS` | no | `10` | Number of initial short-timestep steps (integer, ≥ 0) |
| `PRIM_DT_FACTOR_CHEM` | no | `1e50` | Timestep fraction of the chemistry timescale: dt = min(`PRIM_DT_FACTOR`·min(t_cool, t_eff), `PRIM_DT_FACTOR_CHEM`·t_chem).  The default `1e50` disables the t_chem limit |
| `PRIM_SOLVER` | no | `backward_euler_adaptive` | Time integrator of the chemistry (`ChemParams::solver`; the methods and their sources: [numerics, Chapter 5](numerics/05_optional_integrators.md)): `backward_euler_adaptive` = error-controlled backward Euler (local error from one step of h against two of h/2); `backward_euler_one_step_checked` = one backward-Euler step over the whole host step without an error estimate (a failed solve shortens the step by a factor 4, `kShrinkFail` = 0.25), then an a-posteriori check of the call: if y(H₂), y(e) or y(HD) (each as max(y, 10⁻¹⁴ per H nucleus)) changed by more than `PRIM_CHECK_DLOG_Y` dex (y(HD): `PRIM_CHECK_DLOG_Y_HD`), or T by more than `PRIM_CHECK_DLOG_T` dex where the larger of the start and end T is at least `PRIM_CHECK_T_MIN` K (below it: `PRIM_CHECK_DLOG_T_COLD`), or if the one step fails, the result is discarded and the whole call is redone from its input with `backward_euler_adaptive` (`SolveStatus::check_fallbacks` = 1, and `check_fallbacks_failed` = 1 for a failure); otherwise it is the one step bit for bit, and the fallback is `backward_euler_adaptive` bit for bit. The check screens calls by the change of the end state against the start; it is an empirical safety check of the error of one call, not an error estimate; it does not remove the splitting error of the host step that accumulates over a compression track (`solve/chemistry.h`; primordial models only, refused for the grain models and with `PRIM_INTEGRATOR=bdf2`); `rosenbrock_rodas3` = 4-stage L-stable Rosenbrock method RODAS3 (order 3, embedded order 2) on the rate form of (y, e) with T from the EOS, step size from the embedded error, max(RMS over the abundances with `PRIM_RTOL`, `PRIM_ATOL`; temperature error alone with `PRIM_RTOL_T`) (`solve/rosenbrock.h`; Saha attempts keep the Saha step; Lyman–Werner channels (`PRIM_JLW21` > 0) as first-order sinks in the rate form; not for grain models); `per_species_substep` = per-species first-order backward differences (Anninos et al. 1997) in a fixed order at fixed T with an explicit energy update, sub-steps `PRIM_SUBSTEP_EPS` × min(\|t_rad\|, \|t_chem\|, y/\|ẏ\| of e, H, and H₂ above ρ/m_p = 10⁷ cm⁻³), no error estimate (`solve/per_species_substep.h`; not for grain models or J_LW21 > 0) |
| `PRIM_CHECK_DLOG_Y` | no | `0.05` | `backward_euler_one_step_checked`: the call falls back to `backward_euler_adaptive` when y(H₂) or y(e) changed by more than this [dex, log₁₀] (`ChemParams::check_dlog_y`; finite and > 0). It does not act on y(HD), which is held to `PRIM_CHECK_DLOG_Y_HD` alone (also when that is larger than this value) |
| `PRIM_CHECK_DLOG_T` | no | `0.005` | `backward_euler_one_step_checked`: the call falls back to `backward_euler_adaptive` when T changed by more than this [dex, log₁₀] over the call (`ChemParams::check_dlog_T`; finite and > 0), where max(T at the start, T at the end of the call) ≥ `PRIM_CHECK_T_MIN` |
| `PRIM_CHECK_T_MIN` | no | `1000` | `backward_euler_one_step_checked`: the T bound is `PRIM_CHECK_DLOG_T` where max(T at the start, T at the end of the call) ≥ this [K] (`ChemParams::check_T_min`; finite and ≥ 0; `0` = at every T) and the looser `PRIM_CHECK_DLOG_T_COLD` below it. The y criterion and the fallback on a failure of the one step do not depend on it. Below it, a call in which H₂ and HD cooling lowers T by more than `PRIM_CHECK_DLOG_T` but not more than `PRIM_CHECK_DLOG_T_COLD` keeps the one step; the 0.005 dex bound was set for the Arrhenius error of the end temperature at 2000–5000 K |
| `PRIM_CHECK_DLOG_T_COLD` | no | `0.02` | `backward_euler_one_step_checked`: the call falls back to `backward_euler_adaptive` when T changed by more than this [dex, log₁₀] over the call where max(T at the start, T at the end) < `PRIM_CHECK_T_MIN` (`ChemParams::check_dlog_T_cold`; finite and > 0). `1e30` = no T bound below `PRIM_CHECK_T_MIN` (an end T that is not finite and positive still falls back) |
| `PRIM_CHECK_DLOG_Y_HD` | no | `0.025` | `backward_euler_one_step_checked`: the bound of the change of y(HD) [dex, log₁₀] (`ChemParams::check_dlog_y_HD`; finite and > 0); y(H₂) and y(e) keep `PRIM_CHECK_DLOG_Y` |
| `PRIM_SUBSTEP_EPS` | no | `0.05` | Sub-step factor ε of `per_species_substep` (`ChemParams::substep_eps`; > 0) [-] |
| `PRIM_SUBSTEP_MAX_NNUC` | no | `1e14` | Above n_H × (mass per H nucleus / m_p) = ρ/m_p of this value [cm⁻³] `per_species_substep` hands the call to `backward_euler_adaptive` (`ChemParams::substep_max_n_nuclei`; > 0).  The mass per H nucleus is that of the run (`PRIM_MASS_PER_H`) |
| `PRIM_CONT_EMISSION` | no | `abundances_tau` | Gas continuum emission and depth (`ChemParams::cont_emission`): `abundances_tau` (the default, `ContEmission::model_default`) = the optically thin emissivities of H free–bound, H⁻ free–bound, H⁻ free–free, H free–free and H₂–H₂ / H₂–He collision-induced emission at the cell's abundances (Matsukoba et al. 2019, Appendix A.1), times (1 − T_rad⁴/T⁴) β_cont, with the depth τ_cont = (κ_P κ_R)^½ ρλ_J/2 from the Planck and Rosseland means at the cell's abundances (their Appendix A.2; 0 where the bound (κ_P κ_A)^½ ρλ_J/2 is below 10⁻⁵, weighted smoothly up to 10⁻⁴, §6.1.7), used also for the H₂/HD line attenuation and, through the source function, for the photo reverses (docs/physics chapter 6, §6.1.7); `abundances` = the same emission with τ_cont from the table's κ_gas; `lte_table` = 4σ(T⁴ − T_rad⁴) κ_gas β_cont with the tabulated LTE-composition opacity κ_gas for emission and depth (the default before `abundances_tau`; gives the earlier results bit for bit).  The run records the choice in the root attribute `cont_emission` (always written; files from before the change carry it only for `abundances`, absent there = `lte_table`).  An unknown name stops the run before the first step (exit code 1) |
| `PRIM_CONT_ESCAPE` | no | `smooth` | Continuum escape fraction β_cont (`ChemParams::cont_escape`; models without grains): `smooth` = 1/[(1 + τ_cont)(1 + τ_cont/10)] (Hirano & Yoshida 2013, eq. 6; the default, `ContEscape::model_default`); `step` = 1 for τ_cont ≤ 1, τ_cont⁻² above, on the same τ_cont (docs/physics chapter 6, §6.1.2).  `step` was the default before `smooth`; the choice matters where τ_cont passes through 1 (n_H ~ 10¹⁶ cm⁻³), most in fast compression.  The run records the law in the root attribute `cont_escape` (always written since the change; in older files absent = `step`).  An unknown name stops the run before the first step (exit code 1) |
| `PRIM_RTOL` | no | `1e-4` | Relative tolerance of the error-controlled chemistry integrator (`ChemParams::rtol`) |
| `PRIM_ATOL` | no | `1e-14` | Absolute tolerance per H nucleus, the same for every species (`ChemParams::atol`) |
| `PRIM_RTOL_T` | no | `1e-4` | Relative tolerance of the temperature (`ChemParams::rtol_T`) |
| `PRIM_USE_SAHA` | no | on | `0` solves the kinetic network at every density; any other value (or unset) takes the Saha regime above `PRIM_SAHA_NH` (`ChemParams::use_saha`) |
| `PRIM_SAHA_NH` | no | `1e18` | Density [cm⁻³] above which the Saha regime is used (`ChemParams::saha_threshold_nH`).  The Saha solvers are built for nH > 1e18 cm⁻³; a lower value is outside that range |
| `PRIM_SAHA_NT_TOL` | no | `1e-3` | With ζ > 0 (or ζ_X > 0), the Saha regime is used only where the non-thermal ionization shifts y(e⁻) at the Saha state by at most this fraction; `0` = never with non-thermal ionization (`ChemParams::saha_nonthermal_tol`) |
| `PRIM_BENCH` | no | off | Any value other than `0` writes the wall time of every `chem_full_step` call to `<PRIM_OUTDIR>/bench_CR<cr_tag>[_min].csv` (columns `step,nH_cm3,wall_us`) |
| `PRIM_XNH_STOP` | no | `1e21` | Stop threshold for H number density [cm⁻³] (> 0).  Set `1e23` to run to that density (range of validity: [physics/01_collapse_dynamics.md §1.2.4](physics/01_collapse_dynamics.md#124-end-of-a-run)) |
| `PRIM_CR_ATTEN_COL_DENS` | no | `96.0` | CR attenuation column density scale [g cm⁻²] (> 0): ζ = ζ₀ exp(−ρ λ_J/2 / value), with the one-sided column ρ λ_J/2 |
| `PRIM_CHEM_TABLE` | no | compile-time `PRIM_CHEM_TABLE` | Path to primordial.h5 chemistry table |
| `PRIM_JLW21` | no | `0.0` | Lyman-Werner intensity J₂₁ [10⁻²¹ erg/s/cm²/Hz/sr].  `0.0` = no LW field.  Activates H₂/HD photodissociation and H⁻ photodetachment (first-order sinks in the implicit chemistry step).  H₂ self-shielding uses Wolcott-Green & Haiman (2019) eq. 7–8 with density/temperature-dependent exponent α(n,T), fitted for T ≤ 8000 K; above 8000 K α keeps its 8000 K value (α ≥ 0.1298, so f_sh ≤ 1); HD uses Wolcott-Green & Haiman (2011) eq. 8; by default H I also shields H₂ and HD and H₂ shields HD (`PRIM_LW_CROSS_SHIELD`); H⁻ has no self-shielding |
| `PRIM_ZETA_X` | no | `0.0` | X-ray primary HI photoionization rate ζ_X [s⁻¹].  `0.0` = no X-ray field.  **Requires binary compiled with `-DARCHE_XRAY=ON`** (default: OFF).  Beer-Lambert shielding applied: ζ_X_eff = ζ_X · exp(−τ_X), τ_X = [(y_HI + 2·y_H₂)·σ_HI(E_X) + y_HeI·σ_HeI(E_X)]·n_H·L_sh,H with L_sh,H = min(λ_J/2, 3 v_D,H t_eff) (v_D,H the H Doppler velocity, t_eff the collapse time) [Inayoshi & Omukai 2011].  **Checked range: ζ_X ≤ 1e-16 s⁻¹.**  With ζ_X = 1e-18, 1e-17 and 1e-16 s⁻¹ (E_X = 300 eV; `PRIM_REDSHIFT` = 0 and 15; `PRIM_ZETA0` = 0 and 1e-17 s⁻¹; the other parameters from `params/default.conf`) every run reaches n_H = 1e23 cm⁻³, y(H₂) stays ≥ 4.8e-3 at n_H = 1e8–1e12 cm⁻³, and \|dlog T/dlog n_H\| ≤ 0.61 above n_H = 1e2 cm⁻³ (the same maximum as with ζ_X = 1e-20 s⁻¹).  Larger ζ_X has not been checked. |
| `PRIM_E_X_EV` | no | `300.0` | Representative X-ray photon energy E_X [eV] used for the cross sections σ_HI(E_X), σ_HeI(E_X) in Beer-Lambert shielding and the secondary ionization (> 13.6 eV).  Effective only when `PRIM_ZETA_X` > 0 and binary compiled with `-DARCHE_XRAY=ON` |
| `PRIM_REDSHIFT` | no | `0.0` | Cosmological redshift z.  Sets T_rad = 2.725 × (1+z) K |

**Example — scalar f_ret**

```bash
PRIM_ZETA0=1e-17 \
PRIM_FF_RET=2.0 \
PRIM_XNH0=0.1 \
./build/src/apps/collapse_primordial/prim_collapse
```

Output file: `results/prim/h5/collapse_CR1e-17.h5`
(with f_ret=2.0: `collapse_CR1e-17_fret2p0.h5`)

**Example — step-function f_ret table**

```bash
PRIM_ZETA0=1e-17 \
PRIM_FRET_TABLE=data/fret_table/fret_step_sample.dat \
./build/src/apps/collapse_primordial/prim_collapse
```

Output file: `results/prim/h5/collapse_CR1e-17_fret-step.h5`

**Example — gamma-dependent collapse factor**

```bash
PRIM_ZETA0=1e-17 \
PRIM_FF_GAMMA=1 \
./build/src/apps/collapse_primordial/prim_collapse
```

Output file: `results/prim/h5/collapse_CR1e-17_fret-gamma.h5`.  Add `PRIM_FF_GAMMA_SOURCE=effective`
for the effective γ; the file name is the same, and the root attribute `ff_gamma_source` tells the two
apart.

Table file format (`data/fret_table/fret_step_sample.dat`):

```
# nH [cm^-3]   f_ret
1e-2            3.0
1e6             1.0
```

Lines beginning with `#` are comments.  Rows must be in ascending `nH` order.
`f_ret` is held constant until `nH` reaches the next row's threshold (ratchet-forward, never backward).

### Mass per H nucleus (`PRIM_MASS_PER_H`, `METAL_MASS_PER_H`)

The kernel converts between the per-volume rates and the per-mass quantities (the
specific internal energy e, every Λ and Γ in erg g⁻¹ s⁻¹, the mean molecular
weight μ) with the mass per H nucleus m_H, ρ = n_H m_H.  The collapse
applications also use it for n_H = ρ / m_H after each density update.
`ChemParams::mass_per_h` (C ABI: `ArcheChemParams::mass_per_h`) chooses it:

| Choice | m_H | Notes |
|---|---|---|
| `constant` (default) | (1 + 4 y_He,ref) m_p = 1.3332 m_p, y_He,ref = 8.33 × 10⁻² | Independent of the cell's y.  The value of earlier versions |
| `composition` | m_p Σ_i A_i y_i | A_i = nucleons of species i (H 1, He 4, D 2, Li 7, C 12, O 16, Na 23, Mg 24, K 39 per nucleus).  The electron, the grain charge states and the grain-volume tracer count 0 |

- **Where it applies**: the equation of state (e, μ, γ) and the thermo queries
  of the facade, the line and continuum cooling, CR and X-ray heating, the
  chemistry heat, the grain temperature and grain cooling, the grain-surface
  rates, the grain evaporation, the Jeans length inside the rate kernel, and the
  integrator.  With `composition` the X-ray channel's electron fraction is
  x_e = y_e / (1 + y_He,nuclei), y_He,nuclei the He nuclei of y, instead of
  y_e / (1 + y_He,ref).
- **When it is computed**: once at the start of each `chem_full_step`, from the
  input y.  Every reaction, the conservation projection, the grain release and
  the photo channels conserve the elements, so it holds over the call; the
  Jacobian has no row for it.
- **Mass numbers, not atomic masses**: m_p A_i is the mass the constant
  assigns as well (1 per H, 4 per He).  The atomic masses of ¹H and ⁴He
  (1.007825 u and 4.002603 u, 1 u = 0.992776 m_p) give an m_H 0.124 % below
  the mass-number value at He/H = 8.33 × 10⁻² (0.116 % at 0.0789, 0.122 % at
  0.0822): H is 0.05 % above 1 m_p and He 0.66 % below 4 m_p.  These are the
  neutral atomic masses; counting the bare nuclei (fully ionised gas, electrons
  0) gives 0.171 % below at 8.33 × 10⁻².  The constant
  carries the same difference.  A host whose ρ is built from atomic masses
  differs by this much at the same n_H, i.e. T by about 1.2 × 10⁻³ relative
  (5 × 10⁻⁴ dex) at the same e.
- **The electron counts 0**, as in the constant.  Counting it would add
  y_e m_e / m_p ≤ 5.4 × 10⁻⁴ per H nucleus (fully ionised gas), and it would
  not be conserved by the reactions.
- **What `composition` adds at the reference composition**: D (y_D = 2.58 ×
  10⁻⁵) adds 2 y_D = 5.16 × 10⁻⁵ and Li (4.65 × 10⁻¹⁰) 3.3 × 10⁻⁹, so m_H is
  3.87 × 10⁻⁵ above the constant for primordial gas; the metal models add the
  metals, 1.21 × 10⁻² Z_metal m_p per H nucleus at the solar abundances of
  the presets (at Z_metal = 10⁻³, 1.21 × 10⁻⁵ m_p, 9.05 × 10⁻⁶ of m_H).
  He/H = 0.0789 (X = 0.76) gives m_H 1.32 % below the constant, He/H = 0.0822
  0.33 % below.
- **The opacity table keeps its own composition**: the gas opacity table κ(T, ρ)
  (`k_prm`, kinetics/rates.h) was tabulated at fixed He/H: 0.0972 (X = 0.72) at
  1000–7000 K and 0.107 (X = 0.70) in its OPAL part from 8000 K
  ([§6.2.5](physics/06_cooling_heating.md#625-gas-opacity-table)).  With
  `composition` it is read at ρ = n_H m_H of the cell, but the table itself does
  not depend on He/H.  The table serves the
  grain models and `PRIM_CONT_EMISSION=lte_table` (with `abundances`, the
  depth only); the default of the models without grains, `abundances_tau`,
  builds the gas emission and opacity from the cell's abundances instead
  (`PRIM_CONT_EMISSION`).
- **The gas–grain heat exchange stays at one mixture**: its coefficient
  (4.9 × 10⁻² in cooling/grain.h, 1.11 × 10⁻⁵ erg s⁻¹ K⁻¹ in docs/physics
  chapter 6, §6.1.7) carries the accommodation averaged over H, H₂ and He
  for n_He = 0.1 n_H and atomic hydrogen (Hollenbach & McKee 1979, eq. 3.25;
  Burke & Hollenbach 1983, eq. 9).  The sources give that average only for
  the mixture, not per species, so with `composition` the coefficient
  follows neither y_He nor the H₂ fraction of the cell.
- **The particles of the EOS are those of H and He only**: μ = m_H / N and γ
  count the free particles of H, H₂, e⁻, H⁺, He, He⁺ and He²⁺ (N, docs/physics
  chapter 2), with either choice.  With `composition`, D, HD, Li, the molecular
  ions and the gas-phase metals enter m_H but not N, so μ is high by their
  particle share (2.4–4.4 × 10⁻⁵ for D in atomic to molecular primordial gas; of order 10⁻³
  for gas-phase metals at Z = Z☉).  The constant leaves out both their mass
  and their particles; the error of μ is not larger with `composition`.
  Solids and ices count 0 particles, as they should.
- **Z_metal and the dust per H nucleus**: Z_metal is the factor on the solar
  abundances per H nucleus (X/H), for the metals and for the dust alike, with
  either choice.  The gas-phase and locked metals are y_X = Z_metal (X/H)☉,
  and the dust per H nucleus is Z_metal times that of the reference gas.  The
  dust tables are per gram of gas of the reference composition (m_H,const =
  1.3332 m_p), so a quantity per gram of the cell's gas is the table's times
  m_H,const / m_H (`dust_per_gram_factor`, cooling/grain.h); it is exactly 1
  with `constant`.  m_H,const counts H and He only, while m_H of
  `composition` includes the metals of y (1.21 × 10⁻² Z_metal m_p): at
  Z_metal = 0.1 m_H is 0.09 % above its Z_metal = 10⁻³ value, at Z_metal = 1
  0.91 %, so the factor is lower by that much
  (the same choice of basis as `constant`, which leaves the metals out of
  the gram of gas).  With `composition` the dust amounts are:

  | Where | Quantity | Source and basis of the table | Basis used | Factor with `composition` |
  |---|---|---|---|---|
  | grain cooling, continuum depth (also inside the rate kernel), `ChemFullRates::k_gr` | κ_gr = Z kp_gr(ρ, T_gr) m_H,const / m_H [cm² g⁻¹] | kp_gr: Semenov et al. (2003) polynomials as in Nakauchi et al. (2021, §2, eq. 10), per gram of gas at Z☉; below 5 K, the lower end of their temperatures, kp_gr(ρ, 5 K)(T_gr/5 K)² (docs/physics chapter 5, §5.1.1) | per H nucleus | m_H,const / m_H on the per-gram value |
  | gas–grain collisional transfer to the gas where T_gr is at the bound T_rad (T_gas < T_rad; `grain_term`, cooling/cooling_grain.h) | Λ_gr = 4σ_SB Z n_H 4.9 × 10⁻² vol_gr(ρ, T_gr) (T/10³ K)^{1/2} [1 − 0.8 e^{−75 K/T}] (T − T_gr) m_H,const / m_H [erg g⁻¹ s⁻¹] | vol_gr as below, per gram of gas at Z☉; the coefficient as in docs/physics chapter 6 (Omukai 2000, eq. 19) | per H nucleus | m_H,const / m_H on the per-gram value |
  | grain temperature balance | kp_gr and vol_gr together | as above; vol_gr: the Pollack et al. (1994) dust of Nakauchi et al. (2021, §2; dust-to-gas mass ratio 9.4 × 10⁻³ with y_He = 8.3 × 10⁻²), per gram of gas at Z☉ | the dust amount cancels | none |
  | grain-surface rates | α = 10⁻²¹ Z [vol_gr(ρ, T_gr)/vol_gr(ρ, 2.725 K)] [cm² per H nucleus] | y_gr σ_gr of Nakauchi et al. (2021, eq. B1, y_gr = n_gr / n_H): per H nucleus | per H nucleus | none |
  | photoelectric heating (`phelectr`, not called by the kernel) | D = Z vol_gr(ρ, T)/vol_gr(ρ, 0), Γ per H nucleus / m_H | Bakes & Tielens (1994) fit; its prefactor 0.60 = 10⁻²⁴ erg s⁻¹ / m_p makes it per H nucleus | per H nucleus | none |
  | collapse application (metal), initial grains | y_Gr = Z kGrNorm m_H,const / ⟨V⟩ | kGrNorm = vol_gr(ρ, 0) = 5.333 × 10⁻³ cm³ g⁻¹, per gram of gas at Z☉ (core/species_index.h; docs/physics chapter 5) | per H nucleus | none on y_Gr |
  | grain evaporation and release | vol_gr(ρ, T_gr) / vol_gr(ρ, 0), vaptemp(ρ) | ratios; Pollack et al. 1994 sublimation table | independent of the amount | none (ρ = n_H m_H) |
  | grain-surface sites | n_site = 4 × 10⁻⁵ n_H / 9 | Nakauchi et al. (2021, eq. B5) with n_gr σ_gr = 10⁻²¹ n_H cm⁻¹: per H nucleus, independent of Z | per H nucleus | none |
  | metals in the gas and locked in the dust (C_s, O_s, Mg_s, Na_s, K_s) | y_X = Z (X/H)☉ (split by the gas fractions) | per H nucleus | per H nucleus | none |

  Sources in Nakauchi et al. (2021): §2, p. 3395 (the dust-to-gas mass ratio
  9.4 × 10⁻³, κ_gr from Semenov et al. 2003, eq. 10), p. 3396 (y_He = 8.3 × 10⁻²),
  eq. B1 (p. 3411, y_gr = n_gr / n_H) and eq. B5 (p. 3413).  Semenov et al. (2003,
  §2.1.1 and §2.2) do not state the He/H of the gas of their tables; their
  reference composition is taken as that of Nakauchi et al. (2021),
  y_He = 8.3 × 10⁻², which is also what `constant` assumes.

  So the dust per H nucleus and the ratio of the locked metals to the grains
  do not depend on He/H.  Per gram of gas the dust is larger by m_H,const / m_H
  when He/H is lower (1.34 % at He/H = 0.0789).  Every ρ in the tables
  (sublimation temperatures) is the cell's ρ = n_H m_H.
- **Initial state of the applications**: ρ₀ = n_H,0 m_H, μ₀ and γ₀ of the
  initial y with the chosen m_H, and, for the metal model, the number of
  grains per H nucleus y_Gr = Z kGrNorm m_H,const / ⟨V⟩, which does not
  depend on the choice.  The initial pressure
  keeps its (1 + y_He) n_H k_B T form.
- **Hosts**: pass the same choice to the thermo queries
  (`model_mu_from_y(c, m)`, `model_gamma_from_y(c, T, m)`,
  `model_T_from_e(c, e, m)`, `model_e_from_T(c, T, m)`,
  `model_mass_per_h(c, m)`; C ABI
  `arche_model_*_mass_per_h`), so that e, μ and ρ = n_H m_H are those of the
  kernel (docs/api_reference.md).  Build n_H for the step from the host's ρ as
  n_H = ρ / (m_p · `arche_model_mass_per_h`) with the y the step receives.  The
  y are per H nucleus (the H nuclei of y sum to 1); a y whose H nuclei sum to
  1 + ε gives an m_H high by about ε relative.  A host whose y carries no solid
  species (e.g. `Nakauchi2019_Minimal`, or a host that represents the dust by
  Z_metal alone) leaves the dust mass out of m_H (about 1 % of the gas mass at
  Z = Z☉); to include it, give the solids C_s, O_s, Mg_s in y.  With
  `composition`, the Composition maps return NaN for a cell whose
  Σ_i A_i y_i is not finite and positive (the step rejects such a cell).

### Gamma-dependent collapse factor (`PRIM_FF_GAMMA`, `METAL_FF_GAMMA`)

With either flag set, the density follows dρ/dt = ρ / t_eff with

t_eff = t_ff / sqrt(1 − f),  t_ff = sqrt(3π / (32 G ρ)),

f = 0 (γ < 0.83);  0.6 + 2.5(γ−1) − 6.0(γ−1)² (0.83 < γ < 1);  1.0 + 0.2(γ−4/3) − 2.9(γ−4/3)² (γ > 1).

This is Higuchi, Machida & Susa 2018, MNRAS 475, 3331, eqs. (5)–(7) (p. 3333), the same fit as
Omukai et al. 2005, ApJ 626, 627, eqs. (6)–(9) (p. 629).  f is the ratio of the pressure-gradient
force to gravity at the cloud centre.

**Source of γ (`PRIM_FF_GAMMA_SOURCE`, `METAL_FF_GAMMA_SOURCE`).**  Two choices; the default is
`adiabatic`.

| Value | γ passed to f | Limits on f | Extra outputs |
|---|---|---|---|
| `adiabatic` (default) | γ_ad, the adiabatic index of the equation of state at the start of the step | none: t_eff = t_ff / sqrt(max(1 − f, 10⁻¹⁰)) | root attribute `ff_gamma_source` only |
| `effective` | γ_eff ≡ dlnP/dlnρ along the trajectory, estimated from past steps (below) | f ∈ [0, 0.95]; free fall until γ_eff first falls below 1 | datasets and attributes listed under **Outputs** below |

- `adiabatic` is the behaviour of earlier versions.  The fit reaches f ≥ 1 for 4/3 ≤ γ_ad ≤ 1.40, where
  the floor holds t_eff at 10⁵ t_ff, and f < 0 (t_eff < t_ff) for γ_ad > 1.956.
- `effective` follows the definition of both papers, where γ is dlnP/dlnρ along the trajectory, not
  γ_ad.  The rest of this section up to **Adiabatic versus effective** describes it; none of it
  applies to `adiabatic`.
- An unknown name, or `effective` without the flag, stops the run before the first step (exit
  code 1).  `adiabatic` without the flag is accepted; it is the default.
- The root attribute `ff_gamma_source` (`adiabatic` or `effective`) is written in the flag's mode
  only.  Files of earlier versions lack it; those runs used γ_ad.

**Effective source: estimate of γ_eff.**  P is the gas pressure p = ρkT/(μm_p) of the collapse loop.
The code estimates γ_eff as follows:

- **Causal.**  The estimate used in a step comes from states the loop has already produced.
- **Window.**  The last 0.1 dex in ρ.  At the default `*_DT_FACTOR = 1e-3` one step advances ln ρ by at
  most 10⁻³, so the window spans ≥ 230 steps.  The estimate lags the current density by about
  0.05 dex.  The effect of the window length on T and M_J has not been measured.
- **Sampling.**  A state is kept when ln ρ has advanced at least 0.005 dex past the last kept state.
  The window holds the kept states of the last 0.1 dex plus the newest one at or beyond its edge: about
  21 at the default step size, fewer when single steps are larger.
- **Robust slope.**  γ_eff is the median of all pairwise slopes Δln P / Δln ρ of the kept states
  (Theil–Sen).  An exact polytrope P ∝ ρ^γ gives γ to rounding.  A one-step spike in P, including one
  in the newest point, does not move the estimate.
- **Too few states.**  A new estimate needs at least 5 kept states in the window, so that one outlying
  state stays a minority among the pairs.  With fewer, the previous estimate is kept; before the first
  estimate the run is in its free-fall phase (below).  To keep the window filled, this mode limits the
  time step to dt ≤ 0.011513 t_eff, with the t_eff of the step itself (applied after f of that step is
  known).  ln ρ then advances at most 0.005 dex per step, and the window holds at least 11 kept
  states.  The limit is inactive at the default `*_DT_FACTOR = 1e-3`: t_eff falls at most 4.47 times
  from one step to the next (f from 0.95 to 0), so it can bind only for `*_DT_FACTOR` > 0.0026.

**Free-fall phase.**  f = 0 (free fall) from the start until γ_eff first falls below 1; from that step
on f = f(γ_eff), and the switch is never undone.  Omukai et al. 2005 p. 629 assume free fall "early in the
evolution, before the clouds experience the first fragmentation".

- Approximation: the paper gives no operational rule for that epoch.  The code ends the phase at the
  first γ_eff < 1, the start of the first temperature-decreasing phase.  Omukai et al. 2005 pp. 627–628
  place fragmentation itself at the end of such a phase, when γ rises back above 1.  In between,
  f(γ < 1) ≤ 0.6, and f = 0 below γ = 0.83.
- The phase includes the first 0.1 dex, before the γ_eff window has filled.
- A run whose γ_eff never falls below 1 stays in free fall throughout.

**Limits on f.**  f never exceeds 0.95, and f = 0.95 whenever γ_eff ≥ 4/3.

- The upper limit 0.95 is Omukai et al. 2005 p. 629.  At γ = 4/3 the fit reaches f = 1 and t_col
  diverges.  This marks the breakdown of the self-similar collapse, where a hydrostatic core forms.  The
  paper sets "an arbitrary upper limit of f = 0.95" and notes that the thermal evolution is insensitive
  to it unless it is ≳ 0.99.  With the limit, t_eff ≤ 4.47 t_ff.
- The fit exceeds 0.95 from γ = 1.232 on.
- For γ ≥ 4/3 f is held at 0.95.  Self-similar collapse solutions exist only for γ < 4/3.  There the
  fit itself would fall again: f = 0.744 at γ = 5/3, and f < 0 above γ = 1.956.
- A run can end on such a stretch, also at the default `*_XNH_STOP` = 10²¹ cm⁻³: γ_eff ≥ 4/3 from
  nH ~ 10²¹ cm⁻³ on, earlier at higher Z, with f held at 0.95.  That is the regime of a
  hydrostatic core.  Holding f there is an assumption of the model, and T there is not a prediction.

**Messages for γ_eff ≥ 4/3.**  The run reports every step with γ_eff ≥ 4/3, in two classes.

- Inside the free-fall phase, f = 0 regardless.  The first such step prints an `INFO:` line to stdout
  with γ_eff, nH and T, and the end of the run prints an `INFO:` line with the step count and the nH
  ranges.  Every run in the table below has one such stretch.  It is the adiabatic compression from
  T₀ = 100 K, with γ_eff ≈ 5/3 from nH = 0.13 cm⁻³ up to 1–3 cm⁻³.
- After the free-fall phase, f is held at 0.95.  The first such step prints a `WARNING:` line to stderr
  with γ_eff, nH and T.  The end of the run prints a `WARNING:` line with the step count and the nH
  ranges of the contiguous stretches.

**Outputs.**  With the effective source the HDF5 file also holds the datasets `t` (elapsed time [s]), `t_eff` [s],
`gamma_eff` (NaN before the window fills) and `f_gamma` (the f used).  The root attributes
`ff_gamma_window_dex`, `ff_gamma_samples_per_window` and `ff_gamma_f_max` record the settings.
Further root attributes record the run:

- `ff_gamma_n_steps`, `ff_gamma_n_unfilled` (before the first estimate), `ff_gamma_n_free_fall` and
  `ff_gamma_n_capped` count the steps in each regime.
- `ff_gamma_free_fall_end_nH` gives the nH [cm⁻³] where the free-fall phase ended (NaN if it never
  ended).
- `ff_gamma_n_above_4_3`, `ff_gamma_n_ranges_above_4_3` and `ff_gamma_ranges_above_4_3` give the steps
  and stretches with γ_eff ≥ 4/3 after the free-fall phase (the WARNING class).
- `ff_gamma_n_above_4_3_free_fall` and `ff_gamma_ranges_above_4_3_free_fall` give them inside it (the
  INFO class).
- `ff_gamma_n_nonfinite_skipped` counts non-finite (ln ρ, ln p) states left out of the estimate.

stdout prints the same counts.  The runs without the flag keep their output unchanged.

**Adiabatic versus effective.**  The two differ in where the collapse is slow.

- With `adiabatic`, f(γ_ad) is 0.744 for atomic gas (γ_ad = 5/3), i.e. t_eff = 1.98 t_ff, and close to
  or above 1 in molecular gas (γ_ad ≈ 1.3–1.4), so the collapse is slower than free fall at every
  density, also where the gas cools.  For 4/3 ≤ γ_ad ≤ 1.40 t_eff sticks at the 10⁵ t_ff floor; T there is not meaningful
  as a reference for `effective`.
- With `effective`, the collapse is free fall during the free-fall phase and wherever the gas cools
  (γ_eff < 0.83), and f = 0.95 on the stiff stretches.
- `adiabatic` takes about twice the total collapse time, most of it at the lowest densities, and mostly
  gives a lower T, by a factor of up to a few (primordial gas at high density, Z ~ 10⁻⁴ Z☉).

---

### LW spectrum (`PRIM_LW_SPECTRUM`, `METAL_LW_SPECTRUM`)

`*_JLW21` is the intensity of the external field at 12.4 eV, in the LW band.
The H₂ and HD photodissociation rates follow it directly.  The H⁻
photodetachment is driven mostly by photons of 1–3 eV, so its rate at fixed
`*_JLW21` depends on the spectral shape below 13.6 eV:

k_H⁻ = 1.1×10⁻¹⁰ J₂₁ F  [s⁻¹],

with F the rate relative to a spectrum flat in J_ν from 0.74 to 13.6 eV
(physics, [Chapter 7 §7.1.1](physics/07_external_irradiation.md#711-lymanwerner-photodissociation-and-photodetachment), Table 7.1).

| `*_LW_SPECTRUM` | J_ν below 13.6 eV | F |
|---|---|---|
| `flat` (default) | independent of ν | 1 |
| `powerlaw` | ∝ ν⁻¹ | 6.760 |
| `blackbody` | ∝ B_ν(`*_LW_TBB`) | 594.6 at 10⁴ K, 2.609 at 2×10⁴ K, 0.1172 at 10⁵ K |

- F is computed once, before the first step, by integrating the cross section
  of Tegmark et al. (1997) over the shape (relative error below 10⁻⁷).
- Read by `prim_collapse`, `arche_collapse_prim_minimal`
  (`PRIM_LW_SPECTRUM`); `metal_collapse`, `arche_collapse_metal_minimal`
  (`METAL_LW_SPECTRUM`).  The library takes F as
  `ChemShielding::Hm_photodetach` (default 1).
- A shape other than `flat` adds the root attributes `lw_spectrum` (the
  shape, T_bb and F) and `Hm_photodetach` (F).
- `*_LW_TBB` is accepted from 10³ to 10⁷ K and only with `blackbody`.
- With `*_JLW21=0` the shape has no effect.

### H2 formation heating (`PRIM_H2HEAT_NCR`, `METAL_H2HEAT_NCR`)

**Critical density.**
H₂ forms in excited levels.  Below nH = 10¹³ cm⁻³ the fraction of the
formation energy that heats the gas, rather than being radiated, is
f = 1 / (1 + n_cr/nH), with the critical density

n_cr = A / [y(H) γ^H(T) + y(H₂) γ^H₂(T)]  cm⁻³,

where y(i) is the abundance per hydrogen nucleus, γ the collisional
de-excitation rate coefficients [cm³ s⁻¹] and A = 10⁻⁶ s⁻¹ the radiative
decay rate.  The variable selects n_cr; the H₂ term, the nH < 10¹³ cm⁻³
condition and the formation energies are the same for every value.  The
integrator evaluates n_cr at the temperature and abundances of each step
evaluation (the energy equation and its Jacobian row).

| Value | n_cr [cm⁻³] |
|---|---|
| `omukai2000` (the default before `cascade`) | 10⁶ T^−1/2 / [1.6 y(H) exp(−(400/T)²) + 1.4 y(H₂) exp(−12000/(T+1200))]: Omukai 2000 (ApJ 534, 809) eq. 23, which is Hollenbach & McKee 1979 (ApJS 41, 555) eq. 6.45 with γ₂₀^H and γ₁₀^H₂ of their eq. 6.29 |
| `lique2015` | 10⁻⁶ / [y(H) L_eff(T) + y(H₂) 1.4 × 10⁻¹² T^1/2 exp(−12000/(T+1200))], with L_eff = ⟨S2⟩ + ⟨S1⟩/2 from the rate coefficients of Lique 2015 (MNRAS 453, 810); held at its 100 K value below 100 K and at its 5000 K value above 5000 K |
| `lique2015_extrap` | sensitivity option: as `lique2015`, but below 100 K L_eff is extrapolated as a power law with the slope between 100 and 200 K (d ln L_eff / d ln T = 3.02) |
| `lique2015_l20` | sensitivity option: as `lique2015` with L20 = ⟨S2⟩ (the Δv = 2 rate alone, the definition of γ₂₀^H) in place of L_eff |
| `cascade` (default) | no single n_cr: f of each formation channel from a 15-level vibrational cascade solved at run time.  See **Vibrational cascade** below |

The default is `cascade`.  `omukai2000`, the default before, stays
selectable (`*_H2HEAT_NCR=omukai2000`, or `COMMON_H2HEAT_NCR=omukai2000` in
`params/default.conf`): with it a run gives the output, attribute set included,
that it gave before `cascade` became the default, bit for bit.  Other changes of
the same release change the output as well (see the [release notes](release_notes.md)).

* The rest of this list is about the single-step values (all but
  `cascade`).
* `omukai2000` is the expression of earlier versions of this code.  It is
  the expression of the one-zone model of Omukai (2000).  Chiaki et al. 2015 (MNRAS 446, 2659,
  §2.1, p. 2660) follow that one-zone model; their text does not state the
  n_cr they use.
* In `omukai2000`, A = 10⁻⁶ s⁻¹ is the value of Hollenbach & McKee (1979,
  p. 586) for one radiative step with Δv = 2.  They state that their fit of
  the H coefficient γ₂₀^H is good to 20 % above 500 K and to 50 % above
  300 K (p. 584); they state no accuracy below 300 K.
* `lique2015` is the value built on Lique (2015).  `lique2015_extrap` and
  `lique2015_l20` are sensitivity options, each changing one ingredient of
  it: the treatment below 100 K, and the Δv = 1 term (dropped).
* Lique (2015) is a quantum calculation of the state-to-state rate
  coefficients k for de-excitation of H₂ by H that includes the reactive
  channel; its supplementary data give k at T = 100, 200, …, 5000 K.  For
  each initial level (v = 2, j), S2_j = Σ_j′ k(2, j → 0, j′) and S1_j =
  Σ_j′ k(2, j → 1, j′), summed over every final j′ in the data.  ⟨S2⟩ and
  ⟨S1⟩ average them over the initial j = 0–11 of v = 2 (all of v = 2 in the
  data) with rotational-LTE weights (2j + 1) w_j exp(−[E(2,j) − E(2,0)]/T),
  w_j = 1 for even j and 3 for odd j, as in Lique (2015) eq. 5.  L_eff
  weights a Δv = 1 collision by one half: it removes half of the v = 2
  vibrational energy.
* The Lique choices keep A = 10⁻⁶ s⁻¹.  With the level parameters of
  Hollenbach & McKee (1979, p. 583), A₂₀ + A₂₁/2 = 4.1 × 10⁻⁷ + 5.5 × 10⁻⁷
  = 9.6 × 10⁻⁷ s⁻¹ is the energy-weighted radiative loss rate of v = 2 that
  pairs with L_eff.  This pairing is our reading; Hollenbach & McKee do not
  state it.  The pair is self-consistent if the energy left in v = 1 (after
  an A₂₁ decay or a Δv = 1 collision) is split between heat and radiation in
  the same proportion f as that of v = 2: then f = n L_eff / (n L_eff + A₂₀
  + A₂₁/2) follows exactly, with n the collider density.
* The H₂ term of every value is γ₁₀^H₂ of Hollenbach & McKee (1979, eq.
  6.29), as in eq. 23.  It is not re-weighted like L_eff.
* **One-stage model.**  Every value keeps the single radiative step of
  Hollenbach & McKee (1979; A = 10⁻⁶ s⁻¹, Δv = 2), with v = 2 standing for
  all vibrational levels of the newly formed H₂.  In the same data, the
  thermally averaged rate at which collisions remove vibrational energy from
  v = 3 is 20, 4.6 and 2.1 times that from v = 2 at 100, 300 and 1000 K.  A
  model that follows each v (which needs the radiative rates of each v) is
  not implemented, and the sign of its effect on f is not established.
* **Between 277 K and 1673 K `lique2015` gives less heating than the
  default.**  There L_eff is smaller than the default's H term γ₂₀^H; below
  277 K and above 1673 K it is larger.  L20 is smaller than γ₂₀^H above
  226 K.

  | T [K] | 200 | 300 | 500 | 1000 | 2000 | 5000 |
  |---|---|---|---|---|---|---|
  | L_eff [cm³ s⁻¹] | 1.35 × 10⁻¹² | 4.12 × 10⁻¹² | 1.19 × 10⁻¹¹ | 3.34 × 10⁻¹¹ | 7.52 × 10⁻¹¹ | 1.75 × 10⁻¹⁰ |
  | L_eff / γ₂₀^H | 3.26 | 0.88 | 0.63 | 0.78 | 1.09 | 1.55 |
  | L20 / γ₂₀^H | 1.80 | 0.49 | 0.34 | 0.41 | 0.59 | 0.92 |

  The ratio L_eff / γ₂₀^H is smallest, 0.63, at 480 K.  Above 300 K the
  default fit has a stated accuracy (see above).
* The average assumes rotational LTE within v = 2 (Hollenbach & McKee 1979,
  p. 584, take the J levels of v = 1 as thermal above 10⁴ cm⁻³).  The
  rotational distribution of newly formed H₂ need not be thermal: per
  initial j, L_eff at 100 K ranges from 1.6 × 10⁻¹³ to 5.4 × 10⁻¹³ cm³ s⁻¹.
  The levels j = 0–11 hold ≥ 99 % of the v = 2 rotational partition function
  up to 2000 K and 84 % at 5000 K.
* Weighting a Δv = 1 collision by one half counts the rotational energy of
  the product as heat.  Vibrational relaxation preferentially forms
  rotationally excited H₂ (Lique 2015, p. 813).  Counting only the energy
  that leaves the molecule gives 0.77–0.88 times L_eff.
* **Lique (2015) gives no data below 100 K.**  Below 100 K both the held
  value (`lique2015`, `lique2015_l20`) and the power law (`lique2015_extrap`)
  are assumptions; comparing the two shows the sensitivity to that choice.
  Every v = 2 → v′ < 2 rate coefficient grows from 100 to 200 K, so the held
  value is the upper side.  The power law with the 100–200 K slope 3.02
  gives 0.12 times the held L_eff at 50 K and 0.026 times at 30 K.  Above
  5000 K the value is held.
* The tables (log₁₀ γ [cm³ s⁻¹] at T = 100, 200, …, 5000 K) are in
  `src/include/cooling/h2_formation_heating.h`; log₁₀ γ is interpolated
  linearly in log₁₀ T between them.  `tools/python/gen_h2heat_lique_table.py`
  rebuilds them from the supplementary file `Rates_H_H2.dat` of Lique
  (2015), which is not shipped; its `--check` mode compares them with the
  header, and the CTest `h2heat_lique_table` runs that check when CMake is
  given `-DARCHE_LIQUE2015_RATES=<path to Rates_H_H2.dat>`.  Its `--report`
  mode writes the derived numbers quoted in this section (slopes, crossings
  with γ₂₀^H, ratios, the per-j range, the partition-function fraction, the
  energy-weighted ratio and the v = 3 / v = 2 ratio).
* For atomic gas (y(H) = 0.95, y(H₂) = 0.02) at nH = 10⁸ cm⁻³, f at
  100 / 130 / 150 / 200 K is 0.0029 / 0.121 / 0.604 / 0.975 with
  `omukai2000` and 0.941 / 0.972 / 0.982 / 0.992 with `lique2015`.  The
  sharp rise with `omukai2000` comes from γ₂₀^H, a fit above 300 K that is
  extrapolated below 300 K.  With y(H) = 0 the H term vanishes and every value
  gives the same f.
* Builds that read it: `prim_collapse` and `arche_collapse_prim_minimal`
  (`PRIM_H2HEAT_NCR`); `metal_collapse` and `arche_collapse_metal_minimal`
  (`METAL_H2HEAT_NCR`).  Any other value stops the run with exit code 1
  before the first step and writes no output file.  `prim_chem` and
  `metal_chem` do not read it: they always use `omukai2000` and stop with
  exit code 1 when the variable holds any other value, valid or not.
* The HDF5 root attribute `h2heat_ncr` records a value other than
  `omukai2000` with its formula and source.
  It is not written for `omukai2000`, so a run with `omukai2000` keeps the
  attribute set of earlier versions; a missing attribute means `omukai2000`.
  A run with the default `cascade` writes it.
  For any other value, if writing the attribute or closing the file fails,
  the run removes the file and exits with code 1, since the file would
  otherwise read as an `omukai2000` run.  For `omukai2000` nothing is
  written, and a failed close is not checked.
  The output file name does not change.

**Vibrational cascade (`*_H2HEAT_NCR=cascade`).**
The single-step values above use one f for every formation channel.
`cascade` computes f separately for the four channels (grain surface,
H⁻ + H, H₂⁺ + H, three-body) from the steady state of a cascade over the
vibrational levels v = 0–14 of H₂, with rotational LTE at the gas
temperature inside each v.

* **Model.**  Formation at rate R_c into the nascent distribution p_v
  perturbs the level populations by δn_v around the background n0 (the
  null vector of the same rate matrix):
  R_c (p_v − n0_v) − δn_v Σ_w W_vw + Σ_w δn_w W_wv = 0, Σ_v δn_v = 0, with
  W_vw = A_vw + n(H) γ^H_vw + n(H₂) γ^H₂_vw.  Per unit formation rate,
  E_dep = Σ_v (p_v − n0_v) ε_v is the internal energy put in (ε_v the
  rotational-LTE mean energy of v above the background mean), and the
  steady state splits it exactly into collisional heat Γ, vibrational
  photons P and the rotational offset Rot that the photons leave in the
  lower level: Γ + P + Rot = E_dep.  Then
  f_c = (Γ + x_rot Rot) / E_dep, clipped to [0, 1].
* **Data** (tables in `src/include/cooling/h2_formation_cascade.h`, 35
  nodes uniform in log₁₀ T from 10 K to 5000 K, interpolated linearly in
  log₁₀ T):
  - radiative rates: the quadrupole lines of ExoMol 1H2 RACPPK (Roueff et
    al. 2019, A&A 630, A58), weighted with the rotational LTE of the upper
    v;
  - H–H₂ de-excitation for v ≤ 3: Lique (2015) supplementary data, every
    final j, averaged over the initial j of v in the data with
    rotational-LTE weights; interpolated linearly in log k − log T, held at
    5000 K above 5000 K; below 100 K (no data) held at 100 K or
    extrapolated (see `LOWT`).  The j in the data hold 0.92 of the v = 3
    rotational partition function at 2000 K and 0.61 at 5000 K;
  - H–H₂ for v ≥ 4: no data (see `HIGHV`);
  - H₂–H₂: γ₁₀^H₂ of Hollenbach & McKee (1979, p. 584, eq. 6.29) on every
    Δv = 1 step;
  - excitation from vibrational detailed balance;
  - nascent distributions: Takahashi & Uehara 2001 (ApJ 561, 843; TU01)
    Table 5 (silicate), Table 3 (icy), Table 4 (carbonaceous) for grain
    surfaces; Launay, Le Dourneuf & Zeippen 1991 (A&A 252, 842) Table 2
    (potential V(2), the rows below the H + H⁻ asymptote, whose sum gives
    their printed thermal rate, p. 846) for H⁻ + H; all in v = 3 for
    H₂⁺ + H and all in v = 14 for three-body (assumptions: no data).
* **Heat per formation q_c [eV]** (`SPLIT`; f is the channel's f):

  | Channel | `present` | `nascent` (default) | `nascent_xrot` |
  |---|---|---|---|
  | grain | 0.2 + 4.2 f | E_t + (E_v + E_r) f | E_t + E_v f + E_r x_rot |
  | H⁻ + H | 3.53 f | (3.72 − E_i) + E_i f | (3.72 − E_i) + E_iv f + E_ir x_rot |
  | H₂⁺ + H | 1.83 f | (1.83 − ε₃) + ε₃ f | as `nascent` |
  | three-body | 4.48 f | (4.48 − ε₁₄) + ε₁₄ f | as `nascent` |

  E_t, E_v, E_r: translational, vibrational and rotational energy of the
  nascent molecule, TU01 Table 1 (p. 844) for icy (0.53, 3.12, 0.63 eV)
  and carbonaceous (1.18, 0.88, 0.69 eV), and Table 2 (p. 846, X × 4.48 eV)
  for silicate (0.672, 2.688, 0.672 eV); the share given to the grain is
  excluded.  3.72 eV = 43218 K = |ε₀₀| of Launay et al. Table 2; E_i =
  E_iv + E_ir is the rate-weighted vibrational and rotational energy of the
  H⁻ product, and the rest (the electron's kinetic energy) is counted as
  heat, an upper side.  ε₃, ε₁₄: E_dep of the H₂⁺ and three-body sources.
  `present` keeps the energies of the single-step values, so its f → 1
  limit equals theirs; `nascent` changes the H⁻ limit from 3.53 eV to
  3.72 eV (+5.4 %).
* **Sub-options** (`PRIM_`/`METAL_H2HEAT_CASCADE_<KEY>`, case-insensitive;
  a non-default value without `*_H2HEAT_NCR=cascade` stops the run with
  exit code 1):

  | Key | Values (default first) | Meaning |
  |---|---|---|
  | `SPLIT` | `nascent`, `present`, `nascent_xrot` | the heat split above |
  | `GRAIN` | `silicate`, `icy`, `carbonaceous`, `mix` | nascent distribution of grain-surface formation (metal runs only; both metal networks); `mix` weights the heats q (not f) of the three with `GRAIN_WEIGHTS` |
  | `GRAIN_WEIGHTS` | *(none)* | required with `mix` and only with it: `silicate:W,icy:W,carbonaceous:W` (missing names 0, each W ≥ 0, sum 1 within 10⁻¹²) |
  | `HIGHV` | `copy_v3`, `scale_v` | H–H₂ coefficients of v ≥ 4: the v = 3 value of the same Δv (1, 2, 3), or that value times v/3.  Lique (2015, p. 812) reports coefficients that grow with v at fixed Δv, so `copy_v3` is likely the lower side |
  | `ROT` | `lte`, `jmax` | H–H₂ coefficients of v ≤ 3: rotational-LTE average, or the coefficients of the highest initial j in the data (j = 14, 11, 8 for v = 1, 2, 3), a one-sided stand-in for the high-J nascent molecules |
  | `XROT` | `cooling`, `zero`, `one` | x_rot = 1/(1 + L_LTE/L0), the low-density/LTE interpolation of the H₂ line cooling (colliders H, H₂, He, H⁺, e); or 0 or 1 |
  | `LOWT` | `fix`, `extrap` | H–H₂ coefficients below 100 K, where Lique (2015) gives no data: the 100 K value, or each of the six coefficients (v ≤ 3) extrapolated linearly in log k − log T with its own slope between 100 K and 200 K (the rule of `lique2015_extrap`, applied per pair; v ≥ 4 follow through `HIGHV`).  The slopes d log k / d log T are 0.31 (1 → 0) to 3.3 (2 → 0) with `ROT=lte` and 1.7–2.1 with `ROT=jmax`; at 50 K `extrap` gives 0.10–0.81 times the held value (`lte`).  Both are assumptions; `fix` gives the larger coefficients |

* **Assumptions and limits.**
  - Rotational LTE in each v; steady state; optically thin lines; no
    collisions of v with He, H⁺ or e; no dissociation from high v; no CMB.
  - x_rot (`cooling`) is a closure: the thermal interpolation coefficient
    of the H₂ cooling, not a derived thermalization rate of Rot.  It matters
    below about nH = 10⁴ cm⁻³, where f ≪ 1.  Before clipping f is linear in
    x_rot at each point, so `zero` and `one` bound f there; which of the two
    gives the larger f depends on the sign of Rot (where Rot < 0, `one`
    gives the smaller f and may clip it to 0).  The rotational energy of the
    nascent molecule under `nascent_xrot` uses the same low-J closure,
    although it sits at higher J (A ∝ J⁵): an upper side.
  - Rotational LTE in each v also puts the ortho/para ratio at its
    equilibrium at T (89 % para at 40 K).
  - For the three-body source (all in v = 14, which holds only J ≤ 4) the
    raw f is slightly negative in molecular gas at 1500–2000 K and
    nH ≲ 10⁴ cm⁻³; it is clipped to 0.
  - The three-body heating is multiplied by f, the collisional dissociation
    cooling (4.48 eV) is not, as for the single-step values; at balance a
    net cooling remains: rt3b (1 − f₃b) × 4.48 eV with `present`, and
    rt3b ε₁₄ (1 − f₃b) with `nascent`.  It is the internal energy of the
    nascent molecules that leaves as photons, a real loss in optically thin
    gas.
  - E_dep (so ε₃ and ε₁₄) is measured from the background mean energy
    ⟨E⟩_bg, the TU01 and Launay et al. energies from (v, J) = (0, 0); the
    two references give heats that differ by at most (1 − f) ⟨E⟩_bg
    (0.009 eV at 90 K).
  - Everything is evaluated at T clamped to 10–5000 K; abundances below 0
    are taken as 0.  A non-finite input (or a singular rate matrix, not met
    with the present tables) gives f = 0 and q = 0 for every channel.  As
    for every value, nothing is computed at nH ≥ 10¹³ cm⁻³.
  - Cost: one 15 × 15 LU solve per steady state.  The steady state depends
    on T, n(H), n(H₂), the formation channels solved and `GRAIN`,
    `GRAIN_WEIGHTS`, `HIGHV`, `ROT`, `LOWT` alone (x_rot and `SPLIT` act
    after it).  The Newton iteration repeats it for the abundance columns of
    the energy row that leave T, n(H) and n(H₂) unchanged; the last 16
    steady states are kept per thread and compared bit for bit, so a repeated
    one is not solved again and the output does not depend on the order of
    the calls.  `cascade` adds of order 10 % to the time of a collapse run
    with `omukai2000`.
  - The nascent distribution of grain-surface formation (`GRAIN`) is not
    tied to the grain model of the run.  With `SPLIT=nascent` the
    heat of a grain-surface molecule runs from E_t (f = 0) to E_t + E_v + E_r
    (f = 1): 0.672–4.03 eV (`silicate`), 0.53–4.28 eV (`icy`) and
    1.18–2.75 eV (`carbonaceous`).  T is lower with `carbonaceous` than with
    `silicate`, by up to about 0.1 dex at Z = 10⁻⁴–10⁻³ Z☉; `icy` is close
    to `silicate`.
* The tables were built from the ExoMol line list, the Lique (2015) file
  and transcriptions of the TU01 and Launay et al. tables by a generator
  script that is not distributed with arche, nor are its inputs;
  `kTablesSha256` in the header (the sha256 of the table block, also in the
  attribute `h2heat_cascade`) identifies them.  The CTest
  `h2heat_cascade_option` checks the C++ against values of an independent
  Python implementation of the model at 82 points, the limits, the energy
  identity and the wiring.
* The HDF5 root attribute `h2heat_ncr` holds `cascade` with its sources,
  and `h2heat_cascade` the sub-options and the sha256 of the tables (both
  written only for `cascade`).  `prim_chem` and `metal_chem` do not read
  `cascade` or the sub-options and stop with exit code 1 when any is set.

## `metal_collapse` — metal-grain one-zone collapse

| Variable | Required | Default | Description |
|---|---|---|---|
| `METAL_CONT_EMISSION` | no | `lte_table` | `abundances_tau` enables the species-based gas continuum with grey dust for both metal networks. Set `ChemParams::cont_emission = ContEmission::abundances_tau` in C++ or `ARCHE_CONT_EMISSION_ABUNDANCES_TAU` in C. The mixture uses `METAL_GRAIN_BALANCE=emitter_field` and `METAL_PHOTO_REVERSE_FIELD=mix`, both defaults. See [continuum cooling](physics/06_cooling_heating.md#627-gas-continuum-with-grey-dust). |
| `METAL_CONT_ESCAPE` | no | `smooth` for `abundances_tau`, `step` for `lte_table` | `step` gives β = 1 for τ ≤ 1 and τ⁻² above. `smooth` gives β = 1/[(1 + τ)(1 + τ/10)] and requires `abundances_tau`. C and C++ use `cont_escape`. |
| `METAL_ZETA0` | **yes** | — | Unattenuated CR ionization rate ζ₀ [s⁻¹]. Zero disables CR and the default CR-scaled SRA term. The default LRA term is independent of CR |
| `METAL_Z_METAL` | **yes** | — | Metallicity Z [Z☉]: the metals and the dust per H nucleus are Z times the solar values (see [Mass per H nucleus](#mass-per-h-nucleus-prim_mass_per_h-metal_mass_per_h)).  Example: `1e-3` |
| `METAL_OUTDIR` | no | `results/metal/h5` | Output directory for HDF5 files |
| `METAL_FF_RET` | no | `1.0` | Free-fall retardation factor.  Ignored when `METAL_FRET_TABLE` or `METAL_FF_GAMMA` is set |
| `METAL_FRET_TABLE` | no | *(unset)* | Path to a 2-column ASCII table `nH [cm⁻³]  f_ret` (step-function, ratchet-forward).  Rows in ascending nH with f_ret > 0; blank lines and lines starting with `#` are skipped, any other line stops the run.  When set, overrides `METAL_FF_RET`; filename gets `_fret-step` suffix.  Ignored when `METAL_FF_GAMMA` is set |
| `METAL_FF_GAMMA` | no | *(unset)* | Enable gamma-dependent collapse factor (flag; set to `1`).  Same definition as `PRIM_FF_GAMMA`; see [Gamma-dependent collapse factor](#gamma-dependent-collapse-factor-prim_ff_gamma-metal_ff_gamma).  Overrides `METAL_FF_RET` and `METAL_FRET_TABLE`; filename gets `_fret-gamma` suffix |
| `METAL_FF_GAMMA_SOURCE` | no | `adiabatic` | γ passed to f(γ) in the `METAL_FF_GAMMA` mode; same values and checks as `PRIM_FF_GAMMA_SOURCE` |
| `METAL_XNH0` | no | `0.1` | Initial H number density [cm⁻³], finite and positive |
| `METAL_TK0` | no | `100.0` | Initial gas temperature [K] |
| `METAL_YE0` | no | `1e-4` | Initial electron fraction y(e⁻) = y(H⁺).  Must be in [0, 1) |
| `METAL_YH2` | no | `6e-7` | Initial H₂ fraction.  Must be in [0, 0.5) |
| `METAL_YHD` | no | `4e-10` | Initial HD fraction.  Must be ≥ 0.  y(H) = 1 − y(H⁺) − 2·y(H₂) − y(HD) must remain > 0 |
| `METAL_ABUNDANCE_SET` | no | `solar` | Abundance preset (`solar`, `default`, `alpha-enhanced`).  `alpha-enhanced` is a sensitivity-scan sample: O and Mg are scaled by +0.4 dex, others unchanged |
| `METAL_YHE` | no | `8.33e-2` (the preset's) | Initial He/H number ratio; same checks, attribute and need of `METAL_MASS_PER_H=composition` as `PRIM_YHE` |
| `METAL_MASS_PER_H` | no | `constant` | Mass per H nucleus; same values as `PRIM_MASS_PER_H`.  `composition` counts the metals in the gas, in the ices and locked in the dust (C_s, O_s, Mg_s, Na_s, K_s) |
| `METAL_INTEGRATOR` | no | `be` | Time discretisation of the network steps; same values as `PRIM_INTEGRATOR` |
| `METAL_GRAIN_BALANCE` | no | `emitter_field` | Energy balance of the grain temperature (`ChemParams::grain_balance`), case-insensitive: `emitter_field` (the default) or `tgas_field` (the default before).  See [Grain energy balance](#grain-energy-balance-metal_grain_balance) below |
| `METAL_PHOTO_REVERSE_FIELD` | no | `mix` | Radiation field in the reverse of the photon-emitting reactions (`ChemParams::photo_reverse_field`), case-insensitive: `mix` (the default) or `tgas` (the default before).  See [Photon reverse field](#photon-reverse-field-metal_photo_reverse_field) below |
| `METAL_PHOTO_REVERSE_LEVELS` | no | `populations` | Entrance levels of the photon reverse of case-B recombination; same values, attribute and checks as `PRIM_PHOTO_REVERSE_LEVELS`.  With `METAL_PHOTO_REVERSE_FIELD=mix` the grain term is weighted with bₙ against LTE at T_gr |
| `METAL_WATER_CHAIN_RATES` | no | `default` | Coefficients of reactions 348, 377, 410 (`ChemParams::water_chain_rate22`), case-insensitive: `default` or `rate22`.  See [Water-chain ion reactions](#water-chain-ion-reactions-metal_water_chain_rates) below |
| `METAL_OI_H_COEF` | no | `abrahamsson2007` | O I fine-structure collision coefficients for H (`ChemParams::fs_coef.oi_h`): `abrahamsson2007`, `lique2018`, `lique2018_lamda` or `vieira2017`.  See [O I and C I fine-structure collision coefficients](#o-i-and-c-i-fine-structure-collision-coefficients) below |
| `METAL_CI_H_COEF` | no | `abrahamsson2007` | C I fine-structure collision coefficients for H (`fs_coef.ci_h`): `abrahamsson2007` or `yan2023`.  Same section |
| `METAL_FS_H2_COEF` | no | `rule` | O I and C I coefficients for H₂ (`fs_coef.h2`): `rule` or `quantum`.  Same section |
| `METAL_FS_ELECTRON_COEF` | no | `proton` | O I and C I coefficients for electrons (`fs_coef.electron`): `proton` or `quantum`.  Same section |
| `METAL_FS_HE` | no | `off` | O I and C I collisions with He (`fs_coef.he`): `off` or `on`.  Same section |
| `METAL_H2HEAT_NCR` | no | `cascade` | Critical density of the H₂ formation heating; same values, attribute and checks as `PRIM_H2HEAT_NCR`.  Read by both metal networks.  See [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr) |
| `METAL_H2HEAT_CASCADE_SPLIT`, `_GRAIN`, `_GRAIN_WEIGHTS`, `_HIGHV`, `_ROT`, `_XROT`, `_LOWT` | no | see the section | Sub-options of `METAL_H2HEAT_NCR=cascade`.  See [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr) |
| `METAL_LW_SPECTRUM`, `METAL_LW_TBB` | no | `flat` | Spectral shape of the H⁻ photodetachment and the black-body temperature [K]; same values, attributes and checks as `PRIM_LW_SPECTRUM`, `PRIM_LW_TBB`.  Read by both metal networks.  See [LW spectrum](#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum) |
| `METAL_OUTPUT_STRIDE` | no | `10` | Write one HDF5 row every N integration steps |
| `METAL_MAX_ITER` | no | `1000000` | Maximum number of integration steps |
| `METAL_DT_FACTOR` | no | `1e-3` | Timestep factor for regular steps (> 0) |
| `METAL_DT_FACTOR_INIT` | no | `1e-8` | Timestep factor for the first `METAL_N_INIT_STEPS` steps (> 0) |
| `METAL_N_INIT_STEPS` | no | `10` | Number of initial short-timestep steps (integer, ≥ 0) |
| `METAL_DT_FACTOR_CHEM` | no | `1e50` | Timestep fraction of the chemistry timescale: dt = min(`METAL_DT_FACTOR`·min(t_cool, t_eff), `METAL_DT_FACTOR_CHEM`·t_chem).  The default `1e50` disables the t_chem limit |
| `METAL_RTOL` | no | `1e-4` | Relative tolerance of the error-controlled chemistry integrator (`ChemParams::rtol`) |
| `METAL_ATOL` | no | `1e-14` | Absolute tolerance per H nucleus, the same for every species (`ChemParams::atol`) |
| `METAL_RTOL_T` | no | `1e-4` | Relative tolerance of the temperature (`ChemParams::rtol_T`) |
| `METAL_USE_SAHA` | no | on | `0` solves the kinetic network at every density; any other value (or unset) takes the Saha regime above `METAL_SAHA_NH` (`ChemParams::use_saha`) |
| `METAL_SAHA_NH` | no | `1e18` | Density [cm⁻³] above which the Saha regime is used (`ChemParams::saha_threshold_nH`).  The Saha solvers are built for nH > 1e18 cm⁻³; a lower value is outside that range |
| `METAL_SAHA_NT_TOL` | no | `1e-3` | With ζ > 0 (or ζ_X > 0), the Saha regime is used only where the non-thermal ionization shifts y(e⁻) at the Saha state by at most this fraction; `0` = never with non-thermal ionization (`ChemParams::saha_nonthermal_tol`) |
| `METAL_BENCH` | no | off | Any value other than `0` writes the wall time of every `chem_full_step` call to `<METAL_OUTDIR>/bench_CR<cr_tag>_Z<z_tag>.csv` (columns `step,nH_cm3,wall_us`) |
| `METAL_XNH_STOP` | no | `1e21` | Stop threshold for H number density [cm⁻³] (> 0).  Set `1e23` to run to that density (range of validity: [physics/01_collapse_dynamics.md §1.2.4](physics/01_collapse_dynamics.md#124-end-of-a-run)) |
| `METAL_CR_ATTEN_COL_DENS` | no | `96.0` | CR attenuation column density scale [g cm⁻²] (> 0), applied to the one-sided column ρ λ_J/2 |
| `METAL_CR_ATTEN_SECOND_FRAC` | no | `7.6e-2` | Dimensionless SRA fraction of the unattenuated CR rate (≥ 0). Not with `METAL_SRA_RATE` |
| `METAL_CR_METAL_BKGND` | no | `1.4e-22` | LRA coefficient [s⁻¹ per solar metallicity] (≥ 0). Not with `METAL_LRA_RATE` |
| `METAL_T_CR_DES` | no | `70.0` | Effective CR desorption spike temperature [K] (advanced, > 0) |
| `METAL_SRA_RATE` | no | unset | Dimensionless override for the full SRA term, ζ_SRA = scale × 7.6e-19 s⁻¹ (≥ 0). Zero disables SRA. Not with `METAL_CR_ATTEN_SECOND_FRAC` |
| `METAL_LRA_RATE` | no | unset | Dimensionless override for the full LRA term, ζ_LRA = scale × 1.4e-22 × Z s⁻¹ (≥ 0). Zero disables LRA. Not with `METAL_CR_METAL_BKGND` |
| `METAL_C_GAS_FRAC` | no | `0.28` | Initial C gas-phase fraction ([0, 1]) |
| `METAL_O_GAS_FRAC` | no | `0.54` | Initial O gas-phase fraction ([0, 1]) |
| `METAL_MG_GAS_FRAC` | no | `0.02` | Initial Mg gas-phase fraction ([0, 1]) |
| `METAL_CHEM_TABLE` | no | compile-time value | Path to metal_grain.h5 chemistry table |
| `PRIM_CHEM_TABLE` | no | compile-time value | Path to primordial.h5 chemistry table |
| `METAL_HD_COOLING` | no | `ncr` | HD line cooling coefficient; values and attribute as `PRIM_HD_COOLING` (`ncr` default, `lipovka2005` the coefficient of earlier versions).  Read by `collapse_metal_grain` only |
| `METAL_DPLUS_H2_RATE` | no | `ga08` | Rate coefficient of D⁺ + H₂ → H⁺ + HD; values and attribute as `PRIM_DPLUS_H2_RATE` (`ga08` default, `constant`, `langevin`, `faure2024`).  Read by `collapse_metal_grain` only |
| `METAL_JLW21` | no | `0.0` | Lyman-Werner intensity J₂₁ [10⁻²¹ erg/s/cm²/Hz/sr].  `0.0` = no LW field.  Same physics as `PRIM_JLW21` (WG2019 H₂ self-shielding with α held at its 8000 K value above 8000 K, WG2011 HD, cross-shielding by H I and H₂ by default (`METAL_LW_CROSS_SHIELD`, values as `PRIM_LW_CROSS_SHIELD`), no H⁻ shielding).  **The LW field adds no heating: photoelectric heating by electrons ejected from grains is not included** (`docs/physics/06_cooling_heating.md` §6.2.6) |
| `METAL_ZETA_X` | no | `0.0` | X-ray primary HI photoionization rate ζ_X [s⁻¹].  `0.0` = no X-ray field.  **Requires binary compiled with `-DARCHE_XRAY=ON`** (default: OFF).  Same shielding model as `PRIM_ZETA_X`.  **⚠️ High ζ_X (≥ 1e-18 s⁻¹) has not been verified for the metal model; avoid it.** |
| `METAL_E_X_EV` | no | `300.0` | Representative X-ray photon energy E_X [eV] used for the cross sections σ_HI(E_X), σ_HeI(E_X) in Beer-Lambert shielding and the secondary ionization (> 13.6 eV).  Effective only when `METAL_ZETA_X` > 0 and binary compiled with `-DARCHE_XRAY=ON` |
| `METAL_REDSHIFT` | no | `0.0` | Cosmological redshift z |

The metal applications sum attenuated CR, short-lived radionuclide (SRA),
and long-lived radionuclide (LRA) ionization. A scale set to zero disables
its term. Use `METAL_ZETA0=0 METAL_SRA_RATE=0 METAL_LRA_RATE=0` to turn off
all three sources. Use unset or empty scales to select the prescriptions
based on the unattenuated CR rate and metallicity. Each radionuclide term
takes one setting: the run stops (exit 1) when a scale and the coefficient of
the same term (`METAL_SRA_RATE` with `METAL_CR_ATTEN_SECOND_FRAC`, or
`METAL_LRA_RATE` with `METAL_CR_METAL_BKGND`) are both set. See
[External irradiation §7.1.2](physics/07_external_irradiation.md#712-cosmic-rays-and-radioactive-elements).

### Grain energy balance (`METAL_GRAIN_BALANCE`)

The grain temperature T_gr is the root of an energy balance of the grains.  The
variable selects the internal radiation field that the grains absorb besides the
CMB: a field at the gas temperature T_gas, or a field made by the gas and the
grains themselves.  Each term below is divided by 4σ_SB and by the grain amount Z:

| Value | Balance |
|---|---|
| `tgas_field` (the default before `emitter_field`) | κ T_gr⁴ β = n_H L(T_gr) + κ [T_gas⁴ (1 − e^−τ) + T_rad⁴ e^−τ] |
| `emitter_field` (default) | κ T_gr⁴ = n_H L(T_gr) + κ [S⁴ (1 − β) + T_rad⁴ β] |

<!-- omukai2005 disabled:
| `omukai2005` | κ T_gr⁴ β = n_H L(T_gr) + κ T_rad⁴ e^−τ |
-->

κ is the grain Planck-mean opacity [cm² g⁻¹ per unit Z], τ the continuum optical
depth over the Jeans length, β = min(1, τ⁻²) the continuum escape fraction, T_rad
the CMB temperature, Z the grain amount (`METAL_Z_METAL` in Z☉), and
4σ_SB Z n_H L(T_gr) the collisional heat transfer from the gas to the grains
[erg g⁻¹ s⁻¹] (Omukai 2000, ApJ 534, 809, eq. 19; its coefficient is printed there
as 1.1 × 10⁵ and corrected to 1.1 × 10⁻⁵ in Omukai et al. 2005, ApJ 626, 627,
footnote 6).  S⁴ = (κ_gas T_gas⁴ + κ_d T_gr⁴) / (κ_gas + κ_d) is the source
function of what emits in the model, with κ_d = κ Z and κ_gas the gas Planck-mean
opacity at T_gas [cm² g⁻¹] (the two opacities of τ).  T_gr, τ and β are solved
together: τ and β in the balance are those at the root, with τ = (κ_gas + κ_d)
times the column mass.  T_gr is bounded above by max(T_gas, T_rad): the bound is
T_gas for T_gas ≥ T_rad; for T_gas < T_rad, `emitter_field` returns
a root not above T_rad, and `tgas_field` at large τ (τ ≳ 3 for T_gas = 30–50 K,
T_rad = 57.2 K) has its root above T_rad and returns the bound T_rad, which does not
satisfy the balance.  "Clamped at T_gas" below means T_gas ≥ T_rad.

* Both values use the same grain cooling of the gas, the whole grain
  emission Λ_gr = 4σ_SB κ Z (T_gr⁴ − T_rad⁴) β [erg g⁻¹ s⁻¹].  Where the solver
  converges to a root of the balance without clamping T_gr at T_gas, substituting
  the balance of `tgas_field` gives

  Λ_gr / (4σ_SB Z) = n_H L(T_gr) + κ T_gas⁴ (1 − e^−τ) + κ T_rad⁴ (e^−τ − β).

  <!-- omukai2005 disabled:
  | `omukai2005` | n_H L(T_gr) + κ T_rad⁴ (e^−τ − β) |
  -->

  Where T_gr is clamped at T_gas, the decomposition does not hold and
  Λ_gr = 4σ_SB κ Z (T_gas⁴ − T_rad⁴) β with κ at T_gas.
* `tgas_field` is the grain energy balance of Nakauchi, Omukai & Susa 2021 (MNRAS
  502, 3394, eq. 10, p. 3396) and of earlier versions of this code.  **The gas also loses the radiation that the
  grains absorb from the field at T_gas**, Λ_J = 4σ_SB κ Z T_gas⁴ (1 − e^−τ).  No
  term of the model supplies that field: the gas continuum emission is Λ_gas,
  counted on its own, and the grains emit at T_gr.  Where β < 1 − e^−τ (τ > 1.197),
  `tgas_field` has no solution below T_gas and clamps T_gr at T_gas.
<!-- omukai2005 disabled:
* `omukai2005` has no radiation field at the gas temperature, as in Omukai 2000
  (ApJ 534, 809, eqs. 19–21, p. 811) and Omukai et al. 2005 (ApJ 626, 627, eq. 5,
  p. 629).  Λ_gr is then the collisional transfer plus a CMB remainder
  κ T_rad⁴ (e^−τ − β): the CMB heating carries e^−τ and the emission β, whereas
  Omukai et al. 2005 eq. 5 has neither factor.  The remainder is negative and grows
  with T_rad⁴: it heats the gas, also at T_gas = T_rad.  It is negligible at z = 0.
  **Do not use `omukai2005` at z ≳ 10**: there the remainder can exceed the cooling of
  low-density gas and heat it without a physical source (Z = 1 Z☉, ζ₀ = 10⁻¹⁷ s⁻¹,
  z = 20: T > 10⁶ K at n_H = 1–10² cm⁻³, against 60–80 K with `emitter_field`).  It
  keeps T_gr below T_gas when T_gas > T_rad (e^−τ / β)^1/4, the usual case.
-->
* **`emitter_field` builds the field from what emits in the model**, the gas
  (κ_gas at T_gas) and the grains (κ_d at T_gr), through S⁴, diluted by 1 − β, the
  fraction that the escape fraction β of the cooling keeps inside, with the CMB
  weighted by β.  Gas and grains are treated as one grey radiating medium: every
  opacity is a Planck mean at the temperature of its emitter, the grains absorb the
  gas emission with their own κ, and one escape fraction serves the whole
  continuum.  Within that approximation the gas loses exactly the collisional
  transfer plus the net radiative exchange with the grains:
  Λ_gr = 4σ_SB [Z n_H L(T_gr) + (1 − β) κ_gas κ_d (T_gas⁴ − T_gr⁴) / (κ_gas + κ_d)],
  and Λ_gas = 4σ_SB κ_gas (T_gas⁴ − T_rad⁴) β, with no CMB remainder.  It has a
  root below T_gas whenever T_gas > T_rad, so T_gr is not clamped.
* Conservation: with `emitter_field` the grains absorb κ_d (1 − β) w_gas T_gas⁴ ≤
  (1 − β) κ_gas T_gas⁴ of the gas emission (w_gas = κ_gas / (κ_gas + κ_d)), never
  more than the gas emits.  With `tgas_field` they absorb κ_d (1 − e^−τ) T_gas⁴,
  which exceeds the gas emission κ_gas T_gas⁴ wherever κ_d (1 − e^−τ) > κ_gas, the
  usual case where the grains dominate the opacity.
* The balance of Omukai 2000 (eqs. 19–21) and Omukai et al. 2005 (eq. 5) is the
  limit w_gas → 0, T_rad → 0 of `emitter_field`: the two root functions differ by
  κ (1 − β) w_gas (T_gas⁴ − T_gr⁴), zero at τ ≤ 1 (β = 1), and by the CMB weight (β
  against e^−τ).  With κ_gas = 0 `emitter_field` is κ β (T_gr⁴ − T_rad⁴) =
  n_H L(T_gr).
<!-- omukai2005 disabled:
* For the same gas state, `omukai2005` gives a T_gr no higher than `tgas_field`
  (it drops a heating term of the grains) where the balance has a single root,
  i.e. away from the evaporation steps of κ and of the grain volume.  Near those
  steps the balance can have several roots, and the root the solver finds depends
  on its starting value.
-->
* Builds that read it: `metal_collapse` and `arche_collapse_metal_minimal`, with
  either `METAL_INTEGRATOR`.  Any other value stops the run with exit code 1 before
  the first step and writes no output file.  `metal_chem` does not read it: it
  always uses `tgas_field` and stops with exit code 1 when the variable holds any
  other value, valid or not.  C ABI: `ArcheChemParams::grain_balance`
  (`ARCHE_GRAIN_BALANCE_*`, default `emitter_field`).
* The HDF5 root attribute `grain_balance` records a value other than `tgas_field`
  with its balance and source, the default `emitter_field` included.  It is not
  written for `tgas_field`, so a run with `tgas_field` keeps the attribute set of
  earlier versions; a missing attribute means `tgas_field`.  For any other value,
  if writing the attribute or closing the file fails, the run removes the file and
  exits with code 1.  The output file name does not change.
* The default is `emitter_field`.  `tgas_field`, the default before, stays
  selectable (`METAL_GRAIN_BALANCE=tgas_field`): with it a run gives the output
  that it gave before `emitter_field` became the default, bit for bit.  Other
  changes of the same release change the output as well (see the
  [release notes](release_notes.md)).

### Photon reverse field (`METAL_PHOTO_REVERSE_FIELD`)

The reverse of a reaction that emits a photon, A + B → AB + γ, is the
photodestruction AB + γ → A + B: photodetachment of H⁻, D⁻ and Li⁻, photoionisation
of atoms and ions and photodissociation of molecules and molecular ions; 43
reactions of the metal reaction table.  Its coefficient is the detailed-balance
reverse in an internal radiation field:

| Value | Reverse coefficient |
|---|---|
| `tgas` (the default before `mix`) | (1 − e^−τ) k_f(T_gas) K(T_gas) |
| `mix` (default) | (1 − e^−τ) [w_gas k_f(T_gas) K(T_gas) + w_gr R_gr], with R_gr = k_f(T_gr) K(T_gr) for T_gr ≥ T_gas and R_gr = min[k_f(T_gr) K(T_gr), k_f(T_gas) K(T_gas)] for T_gr < T_gas |

k_f is the forward coefficient, K the equilibrium constant, τ the continuum optical
depth over the Jeans length (gas plus grain Planck-mean opacity), and w_gr = κ_d /
(κ_gas + κ_d) = 1 − w_gas with the opacities of the grain energy balance above.  In
thin gas the reverse is proportional to τ with either value.

* `tgas` is a field (1 − e^−τ) B_ν(T_gas), as in Nakauchi, Omukai & Susa 2021
  (MNRAS 502, 3394, eq. 9, p. 3396), and the field of earlier versions.  Where the grains dominate the opacity no term of the
  model emits B_ν(T_gas).
* `mix` replaces B_ν(T_gas) by the source function of what emits,
  [κ_gas B_ν(T_gas) + κ_d B_ν(T_gr)] / (κ_gas + κ_d), the source function of the
  grain balance `emitter_field`.  It is not the same field as that of
  `emitter_field`: the photon reverses keep the dilution 1 − e^−τ (accurate in the
  optically thin limit), the grain balance uses 1 − β.  `mix` does not require
  `emitter_field`; either balance can be combined with either field.
* The weights w_gas, w_gr and τ use grey (Planck-mean) opacities, not the opacities
  at the frequencies where a cross-section acts (e.g. above the 0.75 eV threshold of
  H⁻ photodetachment); treat the result as an order-of-magnitude trend.  T_gr is
  the grain temperature solved at each rate evaluation, and κ_d and τ follow from
  it as in `tgas`.
* The photodestruction rate in a field B_ν(T_r) is taken as k_f(T_r) K(T_r).  This
  is exact when the cross-section does not depend on the gas state (photodetachment,
  photoionisation); for a molecular ion it puts the internal levels at T_r instead
  of T_gas.
* The forward laws are fits over a range of gas temperatures and are evaluated at
  T_gr here.  A term k_f(T_gr) K(T_gr) that is not finite and positive is taken as
  0.  Where T_gr < T_gas the term is also bounded by k_f(T_gas) K(T_gas):
  B_ν(T_gr) < B_ν(T_gas) at every frequency, so a rate whose cross-section does not
  depend on the gas state cannot be larger in the cooler field.  On the grid of
  `tests/radiation_field_options.cc` (n_H = 1–10¹⁶ cm⁻³, T_gas = 120–5000 K,
  T_gr = 2.73–1000 K) no forward photon coefficient is non-finite or negative, and
  the bound is never reached.
* Unchanged by `mix`: every coefficient where T_gr = T_gas or τ = 0, and every
  coefficient other than the photon reverses.  Where T_gr > T_gas (grains heated
  above the gas, e.g. by the CMB at high redshift) the same formula applies.  Only
  the photon reactions are evaluated at T_gr (their forward laws, the partition
  functions and the 43 equilibrium constants), not the whole rate set.
* Builds that read it: `metal_collapse` and `arche_collapse_metal_minimal` (the
  compact network evaluates its kept photon reactions with the full network's
  laws), with either `METAL_INTEGRATOR`.  Any other value stops the run with exit
  code 1 before the first step.  `metal_chem` does not read it: it always uses
  `tgas` and stops with exit code 1 on any other value.  C ABI:
  `ArcheChemParams::photo_reverse_field` (`ARCHE_PHOTO_REVERSE_FIELD_*`, default
  `mix`).
* The HDF5 root attribute `photo_reverse_field` is written only for `mix` (the
  default); a missing attribute means `tgas`.  If writing it or closing the file
  fails, the run removes the file and exits with code 1.
* The default is `mix`.  `tgas`, the default before, stays selectable
  (`METAL_PHOTO_REVERSE_FIELD=tgas`).  Other changes of the same release change the
  output as well (see the [release notes](release_notes.md)).

### Water-chain ion reactions (`METAL_WATER_CHAIN_RATES`)

`rate22` replaces the coefficients of the three H₂ + ion steps of the water chain
with the values of the UMIST RATE22 file; `default` keeps the earlier values.  The
names are case-insensitive; any other value stops the run with exit code 1 before
the first step.  `run_collapse.sh` checks the value only when it runs the metal
network: with `--no-metal` the variable is not read and not checked.

| Number | Reaction | `default` [cm³ s⁻¹] | `rate22` [cm³ s⁻¹] | RATE22 entry and its validity range |
|---|---|---|---|---|
| 348 | H₂ + O⁺ → OH⁺ + H | 1.70 × 10⁻⁹ | 1.35 × 10⁻⁹ | #3281, 10–41000 K |
| 377 | H₂ + OH⁺ → H₂O⁺ + H | 1.01 × 10⁻⁹ | 1.27 × 10⁻⁹ (T/300)^0.18 | #3284, 17–263 K |
| 410 | H₂ + H₂O⁺ → H₃O⁺ + H | 6.40 × 10⁻¹⁰ | 9.70 × 10⁻¹⁰ | #3257, 17–218 K |

* Each expression is applied at every temperature, also outside the range of
  its entry (no clamp).  This is an approximation.
* The reverse coefficients follow from detailed balance.  Every other
  coefficient is unchanged bit for bit; `default` leaves the output unchanged
  bit for bit.
* Builds that read it: `metal_collapse` and `arche_collapse_metal_minimal` (the
  compact network keeps the three reactions), with either `METAL_INTEGRATOR`.
  `metal_chem` does not read it: it always uses `default` and stops with exit code
  1 on any other value.  The C ABI does not carry the choice; a C host gets
  `default`.
* The HDF5 root attribute `water_chain_rates` is written only for `rate22`; a
  missing attribute means `default`.  A failed write or close removes the file
  and exits with code 1.

### O I and C I fine-structure collision coefficients

The three-level fine-structure cooling of O I (63, 145 and 44 µm) and C I (609, 370
and 230 µm) uses collision coefficients for H, H₂ and electrons.  Five variables
choose them (`ChemParams::fs_coef`, case-insensitive values; the first is the
default and keeps the earlier expressions bit for bit):

| Variable | Values | Coefficients |
|---|---|---|
| `METAL_OI_H_COEF` | `abrahamsson2007` | O + H: fit of Abrahamsson, Krems & Dalgarno 2007 (ApJ 654, 1171) |
| | `lique2018` | O + H: Lique et al. 2018 (MNRAS 474, 2313), Table 2 (50–1000 K); 10, 20 and 30 K read from the curves of their Fig. 2.  This is the table the authors printed; `lique2018_lamda` is the corrected version distributed in LAMDA |
| | `lique2018_lamda` | O + H: the corrected version of Lique et al. 2018 distributed in LAMDA, the O + H block of the LAMDA file `oatom@lique.dat` (19 points, 10–8000 K; the file's header: "Lique et al. 2018, MNRAS 474, 2313 corrected, transmitted by M. Wolfire").  What was corrected is not published: no paper or erratum describes it.  At 100–1000 K the three transitions are about 1.33–1.37 times Table 2 of the paper (the table has two to three significant figures); below 100 K the 63 µm coefficient has another shape (0.91 times the `lique2018` value at 10 K, 1.24 times at 50 K).  Yan & Babb 2022 (RNAAS 6, 145, p. 2) compare their own calculation with this set |
| | `vieira2017` | O + H: Vieira & Krems 2017 (ApJ 835, 255), Tables 1–3 (50–1000 K; excitation coefficients converted to de-excitation with the paper's level energies, 158 and 227 cm⁻¹) |
| `METAL_CI_H_COEF` | `abrahamsson2007` | C + H: fit of Abrahamsson et al. 2007 |
| | `yan2023` | C + H: Yan & Babb 2023 (MNRAS 518, 6004), Table 1 (10–10000 K).  Not a correction of the default: it agrees closely with the "Modified" column of Abrahamsson et al. 2007 Table 1 (p. 1172), so the difference from `abrahamsson2007` is the width of the uncertainty of the older coefficients (a factor of about 1.5), not a successor's revision |
| `METAL_FS_H2_COEF` | `rule` | H₂: 0.5 times the H coefficient chosen above, 0.05 for O ³P₀–³P₁ and C ³P₁–³P₀ (the rule of Hollenbach & McKee 1989, ApJ 342, 306, p. 335) |
| | `quantum` | O + H₂: Jaquet et al. 1992 (J. Phys. B 25, 285), Table 10(a) (20–1500 K); C + H₂: Schröder et al. 1991 (J. Phys. B 24, 2487), Table 10 (10–1200 K) |
| `METAL_FS_ELECTRON_COEF` | `proton` | constants: O 1.4 × 10⁻⁸, 1.4 × 10⁻⁸, 5.0 × 10⁻⁹; C 3.0 × 10⁻⁹, 5.0 × 10⁻⁹, 1.5 × 10⁻⁸ cm³ s⁻¹ (Hollenbach & McKee 1989, Table 8, whose footnote f gives proton coefficients for the neutral atoms) |
| | `quantum` | O + e: Bell, Berrington & Thomas 1998 (MNRAS 293, L83), Table 2 (effective collision strengths, 50–3000 K); C + e: Johnson, Burke & Kingston 1987 (J. Phys. B 20, 2553), eq. (2) and Table 5 (7.5–10000 K) |
| `METAL_FS_HE` | `off` | no collisions with He |
| | `on` | O + He: Monteiro & Flower 1987 (MNRAS 228, 101), Table 2 (100–1000 K), below 100 K the curves of Lique et al. 2018 Fig. 2; C + He: Staemmler & Flower 1991 (J. Phys. B 24, 2343), Table 4(a) (10–150 K) |

* Every coefficient is a de-excitation coefficient; the excitation follows from
  detailed balance with the level energies of the cooling function.  Electron
  coefficients are k = 8.629 × 10⁻⁶ Υ / (g_u T^1/2) cm³ s⁻¹ from the effective
  collision strength Υ.
* Between the tabulated temperatures the coefficients are interpolated linearly in
  (ln T, ln k) (electrons: ln Υ).  Below a table the first value is held
  (electrons: Υ, so k ∝ T^−1/2); above it the last interval is continued as a power
  law.  The C + e fit is used with Υ held outside 7.5–10000 K.  The O I cooling is
  computed only above 15 K, as before.
* H₂ (`quantum`): the papers give para- and ortho-H₂ separately; the code does not
  follow the ortho:para ratio and uses 0.75 k(ortho) + 0.25 k(para) (ratio 3, the
  high-temperature value).  This is an approximation: the thermal ratio is 3 × 10⁻³
  at 20 K.  For C I at 10 K and 10² cm⁻³ the cooling with para-H₂ only is 1.2 times
  that with ratio 3; for O I the two differ by less than 8 %.
* `rule` multiplies the H coefficient chosen by `METAL_OI_H_COEF` /
  `METAL_CI_H_COEF`, whichever table that is (`lique2018_lamda` included: 0.5 × its
  63 and 44 µm values and 0.05 × its 145 µm value).  With `lique2018`, the rule puts
  the O + H₂ 63 µm coefficient at 0.27–0.53 times the H₂ values that Lique et al.
  2018 computed themselves (their section 2.3; those values are not used here).
  With `lique2018_lamda` the rule gives 0.27–0.73 (63 µm), 0.39–0.72 (44 µm) and
  1.26–3.06 (145 µm) times the H₂ values of the same LAMDA file (ortho:para = 3,
  10–890 K).  The H₂ values of that file are not corrected, so with `rule` the
  O + H₂ coefficients take over the correction of the H values without a basis.
  Choose `quantum` with either.  The `quantum` H₂ values are of the previous
  generation (Jaquet et al. 1992 and Schröder et al. 1991, not the H₂ tables of
  Lique et al. 2018 or Kłos et al. 2018).
* The O + He values below 100 K and the O + H values at 10–30 K are read from the
  vector curves of Lique et al. 2018 Fig. 2 (which reproduce their Table 2 and
  Table 2 of Monteiro & Flower to 1 %).  The O + He 145 µm values below 100 K (about
  10⁻¹³ cm³ s⁻¹) are uncertain by tens of per cent.
* Above 1000 K no O + H value is backed by data: `lique2018` and `vieira2017`
  continue the last interval as a power law, and the `abrahamsson2007` fit is
  outside the range of its own paper.  `lique2018_lamda` uses the LAMDA points at
  1260–8000 K and continues the last interval (5010–8000 K) above 8000 K.  Lique et
  al. 2018 computed 10–1000 K; the file does not say how the points above 890 K were
  made (its header says only "T-points selected by E. Roueff").  They are kept so
  that the table is the LAMDA set as distributed.
* Interpolation between the nodes: the error of the (ln T, ln k) linear
  interpolation is a few per cent [estimate: leave-one-out over each table gives an
  upper bound of 5–8 % for most tables and 25 % for Vieira & Krems at 70 K, where
  the nodes are sparse and the curve is steep].  Vieira & Krems 2017 has no node
  below 50 K, so the value at 50 K is held there.
* The closed form of the three-level populations cancels digits at very low density
  (O I at 30 K and nH = 1e-5 cm⁻³: 9 %).  The default expression has the same
  property.  At nH ≥ 0.1 cm⁻³ the loss is below 1e-5.
* The successors of Abrahamsson et al. 2007 for O + H disagree with each other: at
  63 µm Lique et al. 2018 give 0.28–0.44 times and Vieira & Krems 2017 0.53–0.84
  times the Abrahamsson value (50–1000 K).  Lique et al. attribute the difference
  to the depth of the potential wells, Yan & Babb 2022 (RNAAS 6, 145) to the
  treatment of the off-diagonal couplings; the literature has not settled it.
* Builds that read them: `metal_collapse` and `arche_collapse_metal_minimal`, with
  either `METAL_INTEGRATOR`.  An unknown value stops the run with exit code 1 before
  the first step and writes no output file.  `metal_chem` does not read them: it
  always uses the defaults and stops with exit code 1 when one of the variables
  holds any other value, valid or not.  The C ABI does not carry the choices; a C
  host gets the defaults.
* The HDF5 root attribute `fs_collision_coef` records the five choices with their
  sources.  It is not written when all five are the defaults, so the default output
  keeps its attribute set; a missing attribute means the defaults.  A failed write
  or close for a non-default choice removes the file and exits with code 1.

**Example**

```bash
METAL_ZETA0=1e-17 METAL_Z_METAL=1e-3 \
./build/src/apps/collapse_metal_grain/metal_collapse
```

---

## `prim_chem` — zero-metal standalone chemistry demo

| Variable | Required | Default | Description |
|---|---|---|---|
| `PRIM_ZETA0` | **yes** | — | CR ionization rate ζ₀ [s⁻¹] |
| `PRIM_CHEM_TABLE` | no | compile-time `PRIM_CHEM_TABLE` | Path to primordial.h5 chemistry table |
| `PRIM_XNH` | no | `1e4` | Fixed H number density [cm⁻³] |
| `PRIM_T_K` | no | `100.0` | Fixed gas temperature [K] |
| `PRIM_YE0` | no | `1e-4` | Initial electron / H⁺ fraction.  Must be in [0, 1) |
| `PRIM_YH2` | no | `6e-7` | Initial H₂ fraction.  Must be in [0, 0.5) |
| `PRIM_YHD` | no | `4e-10` | Initial HD fraction.  Must be ≥ 0.  y(H) = 1 − y(H⁺) − 2·y(H₂) − y(HD) must remain > 0 |
| `PRIM_ABUNDANCE_SET` | no | `solar` | Abundance preset (`solar`, `default`, `alpha-enhanced`) |
| `PRIM_CR_ATTEN_COL_DENS` | no | `96.0` | CR attenuation column density scale [g cm⁻²] used in `zeta = zeta0 * exp(-rho * L / col)`, L = λ_J/2 (> 0) |
| `PRIM_REDSHIFT` | no | `0.0` | Cosmological redshift z.  Sets `T_rad = 2.725*(1+z)` K (≥ 0) |
| `PRIM_JLW21` | no | `0.0` | Lyman-Werner intensity J₂₁ for chemistry update (≥ 0) |
| `PRIM_ZETA_X` | no | `0.0` | X-ray primary HI photoionization rate ζ_X [s⁻¹].  Requires `-DARCHE_XRAY=ON` |
| `PRIM_E_X_EV` | no | `300.0` | Representative X-ray photon energy [eV] (> 13.6 eV).  Requires `-DARCHE_XRAY=ON` |
| `PRIM_NSTEPS` | no | `200` | Number of integration steps |
| `PRIM_DT` | no | `1e10` | Time step size [s] |
| `PRIM_H2HEAT_NCR` | no | `omukai2000` | Not read: the demo always uses `omukai2000` (see [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr)).  Any other value, valid or not, stops it with exit code 1; so does any `PRIM_H2HEAT_CASCADE_*` value |
| `PRIM_LW_SPECTRUM`, `PRIM_LW_TBB` | no | `flat` | Not read: the demo always uses `flat` (see [LW spectrum](#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum)).  Another shape, or any `PRIM_LW_TBB`, stops it with exit code 1 |

**Example**

```bash
PRIM_ZETA0=1e-17 PRIM_XNH=1e4 PRIM_T_K=100 \
./build/src/apps/chemistry_primordial/prim_chem
```

Output is written to stdout (step, t, species abundances, cooling rates).

> **Note — abundance preset intent**:
> `alpha-enhanced` is provided as a practical sensitivity-test sample,
> not as a uniquely recommended physical standard.

---

## `metal_chem` — metal-grain standalone chemistry demo

| Variable | Required | Default | Description |
|---|---|---|---|
| `METAL_ZETA0` | **yes** | — | Unattenuated CR ionization rate ζ₀ [s⁻¹]. Zero disables CR and the default CR-scaled SRA term. The default LRA term is independent of CR |
| `METAL_Z_METAL` | **yes** | — | Metallicity Z [Z☉] |
| `PRIM_CHEM_TABLE` | no | compile-time value | Path to primordial.h5 chemistry table |
| `METAL_CHEM_TABLE` | no | compile-time value | Path to metal_grain.h5 chemistry table |
| `METAL_XNH` | no | `1e4` | Fixed H number density [cm⁻³], finite and positive |
| `METAL_T_K` | no | `100.0` | Fixed gas temperature [K] |
| `METAL_YE0` | no | `1e-4` | Initial electron / H⁺ fraction.  Must be in [0, 1) |
| `METAL_YH2` | no | `6e-7` | Initial H₂ fraction.  Must be in [0, 0.5) |
| `METAL_YHD` | no | `4e-10` | Initial HD fraction.  Must be ≥ 0.  y(H) = 1 − y(H⁺) − 2·y(H₂) − y(HD) must remain > 0 |
| `METAL_ABUNDANCE_SET` | no | `solar` | Abundance preset (`solar`, `default`, `alpha-enhanced`) |
| `METAL_CR_ATTEN_COL_DENS` | no | `96.0` | CR attenuation column density scale [g cm⁻²] (> 0) |
| `METAL_CR_ATTEN_SECOND_FRAC` | no | `7.6e-2` | Dimensionless SRA fraction of the unattenuated CR rate (≥ 0). Not with `METAL_SRA_RATE` |
| `METAL_CR_METAL_BKGND` | no | `1.4e-22` | LRA coefficient [s⁻¹ per solar metallicity] (≥ 0). Not with `METAL_LRA_RATE` |
| `METAL_T_CR_DES` | no | `70.0` | Effective CR desorption spike temperature [K] used in CR desorption terms (advanced, > 0) |
| `METAL_SRA_RATE` | no | unset | Dimensionless override for the full SRA term, ζ_SRA = scale × 7.6e-19 s⁻¹ (≥ 0). Zero disables SRA. Not with `METAL_CR_ATTEN_SECOND_FRAC` |
| `METAL_LRA_RATE` | no | unset | Dimensionless override for the full LRA term, ζ_LRA = scale × 1.4e-22 × Z s⁻¹ (≥ 0). Zero disables LRA. Not with `METAL_CR_METAL_BKGND` |
| `METAL_C_GAS_FRAC` | no | `0.28` | Initial C gas-phase fraction ([0,1]) |
| `METAL_O_GAS_FRAC` | no | `0.54` | Initial O gas-phase fraction ([0,1]) |
| `METAL_MG_GAS_FRAC` | no | `0.02` | Initial Mg gas-phase fraction ([0,1]) |
| `METAL_REDSHIFT` | no | `0.0` | Cosmological redshift z.  Sets `T_rad = 2.725*(1+z)` K (≥ 0) |
| `METAL_JLW21` | no | `0.0` | Lyman-Werner intensity J₂₁ for chemistry update (≥ 0).  No grain photoelectric heating (see `METAL_JLW21` of `metal_collapse`) |
| `METAL_ZETA_X` | no | `0.0` | X-ray primary HI photoionization rate ζ_X [s⁻¹].  Requires `-DARCHE_XRAY=ON` |
| `METAL_E_X_EV` | no | `300.0` | Representative X-ray photon energy [eV] (> 13.6 eV).  Requires `-DARCHE_XRAY=ON` |
| `METAL_NSTEPS` | no | `200` | Number of integration steps |
| `METAL_DT` | no | `1e10` | Time step size [s] |
| `METAL_GRAIN_BALANCE` | no | `tgas_field` | Not read: the demo always uses `tgas_field` (see [Grain energy balance](#grain-energy-balance-metal_grain_balance)).  Any other value, valid or not, stops it with exit code 1 |
| `METAL_PHOTO_REVERSE_FIELD` | no | `tgas` | Not read: the demo always uses `tgas` (see [Photon reverse field](#photon-reverse-field-metal_photo_reverse_field)).  Any other value, valid or not, stops it with exit code 1 |
| `METAL_H2HEAT_NCR` | no | `omukai2000` | Not read: the demo always uses `omukai2000` (see [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr)).  Any other value, valid or not, stops it with exit code 1; so does any `METAL_H2HEAT_CASCADE_*` value |
| `METAL_WATER_CHAIN_RATES` | no | `default` | Not read: the demo always uses `default` (see [Water-chain ion reactions](#water-chain-ion-reactions-metal_water_chain_rates)).  Any other value, valid or not, stops it with exit code 1 |
| `METAL_OI_H_COEF`, `METAL_CI_H_COEF`, `METAL_FS_H2_COEF`, `METAL_FS_ELECTRON_COEF`, `METAL_FS_HE` | no | defaults | Not read: the demo always uses the default O I and C I collision coefficients (see [O I and C I fine-structure collision coefficients](#o-i-and-c-i-fine-structure-collision-coefficients)).  Any other value, valid or not, stops it with exit code 1 |
| `METAL_LW_SPECTRUM`, `METAL_LW_TBB` | no | `flat` | Not read: the demo always uses `flat` (see [LW spectrum](#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum)).  Another shape, or any `METAL_LW_TBB`, stops it with exit code 1 |

**Example**

```bash
METAL_ZETA0=1e-17 METAL_Z_METAL=1e-3 METAL_XNH=1e4 \
./build/src/apps/chemistry_metal_grain/metal_chem
```

---

## `magnetic_reynolds` — Ohmic/ambipolar diffusivities along a collapse track

Reads a collapse output file and evaluates, for every output row and every field
strength of a logarithmic grid, η_O, η_A [cm² s⁻¹] of the row's composition
(`arche::model_resistivity`, see [`physics/09_magnetic_diffusivity.md`](physics/09_magnetic_diffusivity.md))
and the magnetic Reynolds number at the Jeans scale
Rm(λ_J) = v_ff λ_J / (η_O + η_A) with v_ff = λ_J / (3 t_ff).

```bash
magnetic_reynolds <collapse.h5> <output.h5>
```

| Variable | Required | Default | Description |
|---|---|---|---|
| `MAGRE_MODEL` | no | `Nakauchi2021` | Registered model that wrote the input (`Nakauchi2019`, `Nakauchi2019_Minimal`, `Nakauchi2021`, `Nakauchi2021_Minimal`).  The input's `y` column count must equal the model's species count |
| `MAGRE_CHEM_TABLE` | no | compile-time `data/metal_grain.h5` | Reaction table of that model (`data/primordial.h5` for the primordial models) |
| `MAGRE_LOG10B_MIN` | no | `-10` | Lowest log₁₀(B/G) of the grid |
| `MAGRE_LOG10B_MAX` | no | `10` | Highest log₁₀(B/G) of the grid (> `MAGRE_LOG10B_MIN`) |
| `MAGRE_NB` | no | `401` | Number of grid points (integer in [2, 1e6]) |

Output datasets: `nH`, `T_K`, `rho`, `lambda_J`, `t_ff`, `B_cr` (N, copied from the
input), `log10_B` (N_B), `eta_O` (N) [cm² s⁻¹], `eta_A` and `Rm` (N, N_B).

**Example** (primordial track)

```bash
MAGRE_MODEL=Nakauchi2019 MAGRE_CHEM_TABLE=data/primordial.h5 \
./build/src/apps/magnetic_reynolds/magnetic_reynolds \
    results/prim/h5/collapse_CR1e-17.h5 results/prim/h5/rm_CR1e-17.h5
```

---

## `run_collapse.sh` — all-in-one wrapper

`run_collapse.sh` builds the binaries, runs both collapse simulations, and calls
`analyze_collapse.py`.
Both networks use the full model by default; pass `--minimal` to switch the
primordial run to `arche_collapse_prim_minimal`, and/or `--metal-minimal` to
switch the metal-grain run to `arche_collapse_metal_minimal`.

By default, `run_collapse.sh` loads `params/default.conf` and errors out if that
file is missing (unless `--no-config` is specified).

### Synopsis

```bash
bash run_collapse.sh [options]
```

Run from the project root.

### Options

| Option | Argument | Default | Description |
|---|---|---|---|
| `--common-zeta0` | VALUE | from config (`COMMON_ZETA0`) | Shared CR rate for primordial + metal-grain [s⁻¹] |
| `--common-ff-ret` | VALUE | from config (`COMMON_FF_RET`) | Shared free-fall retardation factor (> 0) |
| `--common-fret-table` | FILE | from config (`COMMON_FRET_TABLE`) | Shared f_ret step-function table |
| `--common-ff-gamma` | — | from config (`COMMON_FF_GAMMA`) | Enable gamma-dependent collapse factor for both runs (Higuchi+2018 Eq.5-7).  Overrides `--common-ff-ret` and `--common-fret-table` |
| `--common-ff-gamma-source` | NAME | from config (`COMMON_FF_GAMMA_SOURCE`), else `adiabatic` | γ passed to f(γ) for both runs: `adiabatic` or `effective` (see `PRIM_FF_GAMMA_SOURCE`).  `effective` for a run without its `--*-ff-gamma` stops the script (exit 1); use `--prim-`/`--metal-ff-gamma-source` to set one side only |
| `--common-jlw21` | VALUE | from config (`COMMON_JLW21`) | Shared Lyman-Werner J₂₁ |
| `--common-redshift` | VALUE | from config (`COMMON_REDSHIFT`) | Shared cosmological redshift |
| `--common-tk0` | VALUE | from config (`COMMON_TK0`) | Shared initial gas temperature [K] |
| `--common-ye0` | VALUE | from config (`COMMON_YE0`) | Shared initial electron fraction |
| `--common-yh2` | VALUE | from config (`COMMON_YH2`) | Shared initial H₂ fraction |
| `--common-yhd` | VALUE | from config (`COMMON_YHD`) | Shared initial HD fraction |
| `--common-yhe` | VALUE | from config (`COMMON_YHE`), else `8.33e-2` | Shared initial He/H number ratio (`PRIM_YHE`, `METAL_YHE`) |
| `--common-mass-per-h` | NAME | from config (`COMMON_MASS_PER_H`), else `constant` | Mass per H nucleus for both runs: `constant` or `composition` (see `PRIM_MASS_PER_H`).  `--prim-mass-per-h` / `--metal-mass-per-h` set one side only |
| `--common-h2heat-ncr` | NAME | from config (`COMMON_H2HEAT_NCR`), else `cascade` | Critical density of the H₂ formation heating for both runs (`PRIM_H2HEAT_NCR`, `METAL_H2HEAT_NCR`): `cascade`, `omukai2000` (the default before), `lique2015`, `lique2015_extrap`, `lique2015_l20`.  `--prim-h2heat-ncr` / `--metal-h2heat-ncr` set one side only.  See [H2 formation heating](#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr) |
| `--common-h2heat-cascade-split`, `-grain`, `-grain-weights`, `-highv`, `-rot`, `-xrot`, `-lowt` | NAME | from config (`COMMON_H2HEAT_CASCADE_*`) | Sub-options of `cascade` (`*_H2HEAT_CASCADE_SPLIT`, …) for both runs; `-grain` and `-grain-weights` go to the metal run only.  `--prim-…` / `--metal-…` override one side |
| `--common-lw-spectrum` | NAME | from config (`COMMON_LW_SPECTRUM`), else `flat` | Spectral shape of the H⁻ photodetachment for both runs (`PRIM_LW_SPECTRUM`, `METAL_LW_SPECTRUM`): `flat`, `powerlaw`, `blackbody`.  `--prim-lw-spectrum` / `--metal-lw-spectrum` set one side only.  See [LW spectrum](#lw-spectrum-prim_lw_spectrum-metal_lw_spectrum) |
| `--common-lw-tbb` | VALUE | from config (`COMMON_LW_TBB`) | Black-body temperature [K] of `blackbody` for both runs (`PRIM_LW_TBB`, `METAL_LW_TBB`).  `--prim-lw-tbb` / `--metal-lw-tbb` set one side only |
| `--common-abundance-set` | VALUE | from config (`COMMON_ABUNDANCE_SET`) | Shared abundance preset (`solar`, `default`, `alpha-enhanced`) |
| `--common-xnh0` | VALUE | from config (`COMMON_XNH0`) | Shared initial H number density [cm⁻³] |
| `--common-output-stride` | VALUE | from config (`COMMON_OUTPUT_STRIDE`) | Shared HDF5 output stride |
| `--common-max-iter` | VALUE | from config (`COMMON_MAX_ITER`) | Shared max iteration count |
| `--common-dt-factor` | VALUE | from config (`COMMON_DT_FACTOR`) | Shared timestep factor after initial steps (> 0) |
| `--common-dt-factor-init` | VALUE | from config (`COMMON_DT_FACTOR_INIT`) | Shared timestep factor during initial steps (> 0) |
| `--common-n-init-steps` | VALUE | from config (`COMMON_N_INIT_STEPS`) | Shared number of initial short-timestep steps (integer, ≥ 0) |
| `--common-xnh-stop` | VALUE | from config (`COMMON_XNH_STOP`) | Shared stop threshold for nH [cm⁻³] (> 0) |
| `--common-cr-col-dens` | VALUE | from config (`COMMON_CR_ATTEN_COL_DENS`) | Shared CR attenuation column density scale [g cm⁻²] (> 0) |
| `--common-chem-table` | DIR | from config (`COMMON_CHEM_TABLE`) | Default chemistry table (HDF5) used when per-network values are unset |
| `--prim-zeta0` | VALUE | *(required unless `--no-prim`)* | Primordial CR rate [s⁻¹] |
| `--metal-zeta0` | VALUE | *(required unless `--no-metal`)* | Metal-grain CR rate [s⁻¹] |
| `--metal-z-metal` | VALUE | *(required unless `--no-metal`)* | Metallicity [Z☉] |
| `--prim-ff-ret` | VALUE | `1.0` | Primordial free-fall retardation factor (> 0).  Ignored when `--prim-fret-table` or `--prim-ff-gamma` is given |
| `--prim-fret-table` | FILE | *(unset)* | Path to prim f_ret step-function table.  Sets `PRIM_FRET_TABLE`; output gets `_fret-step` suffix.  Ignored when `--prim-ff-gamma` is given |
| `--prim-ff-gamma` | — | *(unset)* | Enable gamma-dependent collapse factor for primordial run.  Output gets `_fret-gamma` suffix.  Overrides `--prim-ff-ret` and `--prim-fret-table` |
| `--prim-ff-gamma-source` | NAME | `adiabatic` | γ passed to f(γ) for the primordial run (`PRIM_FF_GAMMA_SOURCE`) |
| `--metal-ff-ret` | VALUE | `1.0` | Metal-grain free-fall retardation factor (> 0).  Ignored when `--metal-fret-table` or `--metal-ff-gamma` is given |
| `--metal-fret-table` | FILE | *(unset)* | Path to metal f_ret step-function table.  Sets `METAL_FRET_TABLE`; output gets `_fret-step` suffix.  Ignored when `--metal-ff-gamma` is given |
| `--metal-ff-gamma` | — | *(unset)* | Enable gamma-dependent collapse factor for metal-grain run.  Output gets `_fret-gamma` suffix.  Overrides `--metal-ff-ret` and `--metal-fret-table` |
| `--metal-ff-gamma-source` | NAME | `adiabatic` | γ passed to f(γ) for the metal-grain run (`METAL_FF_GAMMA_SOURCE`) |
| `--prim-jlw21` | VALUE | `0.0` | Lyman-Werner J₂₁ for primordial run [10⁻²¹ erg/s/cm²/Hz/sr] |
| `--metal-jlw21` | VALUE | `0.0` | Lyman-Werner J₂₁ for metal-grain run [10⁻²¹ erg/s/cm²/Hz/sr].  Chemistry only: grain photoelectric heating is not included (see `METAL_JLW21` of `metal_collapse`) |
| `--prim-redshift` | VALUE | `0.0` | Cosmological redshift for primordial run |
| `--metal-redshift` | VALUE | `0.0` | Cosmological redshift for metal-grain run |
| `--prim-tk0` | VALUE | `100.0` | Primordial initial gas temperature [K] |
| `--prim-ye0` | VALUE | `1e-4` | Primordial initial electron fraction y(e⁻) = y(H⁺) |
| `--prim-yh2` | VALUE | `6e-7` | Primordial initial H₂ fraction |
| `--prim-yhd` | VALUE | `4e-10` | Primordial initial HD fraction |
| `--prim-yhe` | VALUE | `8.33e-2` | Primordial initial He/H number ratio (`PRIM_YHE`) |
| `--prim-mass-per-h` | NAME | `constant` | Primordial mass per H nucleus (`PRIM_MASS_PER_H`) |
| `--prim-h2heat-ncr` | NAME | from config (`PRIM_H2HEAT_NCR` or `COMMON_H2HEAT_NCR`), else `cascade` | Primordial critical density of the H₂ formation heating (`PRIM_H2HEAT_NCR`): `cascade`, `omukai2000` (the default before) or another value of `PRIM_H2HEAT_NCR` |
| `--prim-lw-spectrum`, `--prim-lw-tbb` | NAME, VALUE | `flat`, — | Primordial spectral shape of the H⁻ photodetachment and black-body temperature [K] (`PRIM_LW_SPECTRUM`, `PRIM_LW_TBB`) |
| `--prim-abundance-set` | VALUE | from config (`PRIM_ABUNDANCE_SET` or `COMMON_ABUNDANCE_SET`) | Primordial abundance preset (`solar`, `default`, `alpha-enhanced`) |
| `--prim-xnh0` | VALUE | from config (`PRIM_XNH0` or `COMMON_XNH0`) | Primordial initial H number density [cm⁻³] |
| `--prim-output-stride` | VALUE | from config (`PRIM_OUTPUT_STRIDE` or `COMMON_OUTPUT_STRIDE`) | Primordial HDF5 output stride |
| `--prim-max-iter` | VALUE | from config (`PRIM_MAX_ITER` or `COMMON_MAX_ITER`) | Primordial max iteration count |
| `--prim-dt-factor` | VALUE | from config (`PRIM_DT_FACTOR` or `COMMON_DT_FACTOR`) | Primordial timestep factor after initial steps (> 0) |
| `--prim-dt-factor-init` | VALUE | from config (`PRIM_DT_FACTOR_INIT` or `COMMON_DT_FACTOR_INIT`) | Primordial timestep factor during initial steps (> 0) |
| `--prim-n-init-steps` | VALUE | from config (`PRIM_N_INIT_STEPS` or `COMMON_N_INIT_STEPS`) | Primordial number of initial short-timestep steps (integer, ≥ 0) |
| `--prim-xnh-stop` | VALUE | from config (`PRIM_XNH_STOP` or `COMMON_XNH_STOP`) | Primordial stop threshold for nH [cm⁻³] (> 0) |
| `--prim-cr-col-dens` | VALUE | from config (`PRIM_CR_ATTEN_COL_DENS` or `COMMON_CR_ATTEN_COL_DENS`) | Primordial CR attenuation column density [g cm⁻²] (> 0) |
| `--prim-chem-table` | DIR | from config (`PRIM_CHEM_TABLE` or `COMMON_CHEM_TABLE`) | Primordial chemistry table (HDF5) |
| `--metal-tk0` | VALUE | `100.0` | Metal-grain initial gas temperature [K] |
| `--metal-ye0` | VALUE | `1e-4` | Metal-grain initial electron fraction y(e⁻) = y(H⁺) |
| `--metal-yh2` | VALUE | `6e-7` | Metal-grain initial H₂ fraction |
| `--metal-yhd` | VALUE | `4e-10` | Metal-grain initial HD fraction |
| `--metal-yhe` | VALUE | `8.33e-2` | Metal-grain initial He/H number ratio (`METAL_YHE`) |
| `--metal-mass-per-h` | NAME | `constant` | Metal-grain mass per H nucleus (`METAL_MASS_PER_H`) |
| `--metal-h2heat-ncr` | NAME | from config (`METAL_H2HEAT_NCR` or `COMMON_H2HEAT_NCR`), else `cascade` | Metal-grain critical density of the H₂ formation heating (`METAL_H2HEAT_NCR`): `cascade`, `omukai2000` (the default before) or another value of `PRIM_H2HEAT_NCR` |
| `--metal-lw-spectrum`, `--metal-lw-tbb` | NAME, VALUE | `flat`, — | Metal-grain spectral shape of the H⁻ photodetachment and black-body temperature [K] (`METAL_LW_SPECTRUM`, `METAL_LW_TBB`) |
| `--metal-grain-balance` | NAME | from config (`METAL_GRAIN_BALANCE`), else `emitter_field` | Energy balance of the grain temperature (`METAL_GRAIN_BALANCE`): `emitter_field`, `tgas_field` (the default before).  See [Grain energy balance](#grain-energy-balance-metal_grain_balance) |
| `--metal-photo-reverse-field` | NAME | from config (`METAL_PHOTO_REVERSE_FIELD`), else `mix` | Radiation field of the photon-emitting reverse reactions (`METAL_PHOTO_REVERSE_FIELD`): `mix`, `tgas` (the default before).  See [Photon reverse field](#photon-reverse-field-metal_photo_reverse_field) |
| `--metal-water-chain-rates` | NAME | from config (`METAL_WATER_CHAIN_RATES`), else `default` | Coefficients of reactions 348, 377, 410 (`METAL_WATER_CHAIN_RATES`): `default`, `rate22`.  See [Water-chain ion reactions](#water-chain-ion-reactions-metal_water_chain_rates) |
| `--metal-oi-h-coef` | NAME | from config (`METAL_OI_H_COEF`), else `abrahamsson2007` | O I fine-structure coefficients for H (`METAL_OI_H_COEF`): `abrahamsson2007`, `lique2018`, `lique2018_lamda`, `vieira2017`.  See [O I and C I fine-structure collision coefficients](#o-i-and-c-i-fine-structure-collision-coefficients) |
| `--metal-ci-h-coef` | NAME | from config (`METAL_CI_H_COEF`), else `abrahamsson2007` | C I fine-structure coefficients for H (`METAL_CI_H_COEF`): `abrahamsson2007`, `yan2023` |
| `--metal-fs-h2-coef` | NAME | from config (`METAL_FS_H2_COEF`), else `rule` | O I / C I coefficients for H₂ (`METAL_FS_H2_COEF`): `rule`, `quantum` |
| `--metal-fs-electron-coef` | NAME | from config (`METAL_FS_ELECTRON_COEF`), else `proton` | O I / C I coefficients for electrons (`METAL_FS_ELECTRON_COEF`): `proton`, `quantum` |
| `--metal-fs-he` | NAME | from config (`METAL_FS_HE`), else `off` | O I / C I collisions with He (`METAL_FS_HE`): `off`, `on` |
| `--metal-abundance-set` | VALUE | from config (`METAL_ABUNDANCE_SET` or `COMMON_ABUNDANCE_SET`) | Metal-grain abundance preset (`solar`, `default`, `alpha-enhanced`) |
| `--metal-xnh0` | VALUE | from config (`METAL_XNH0` or `COMMON_XNH0`) | Metal-grain initial H number density [cm⁻³] |
| `--metal-output-stride` | VALUE | from config (`METAL_OUTPUT_STRIDE` or `COMMON_OUTPUT_STRIDE`) | Metal-grain HDF5 output stride |
| `--metal-max-iter` | VALUE | from config (`METAL_MAX_ITER` or `COMMON_MAX_ITER`) | Metal-grain max iteration count |
| `--metal-dt-factor` | VALUE | from config (`METAL_DT_FACTOR` or `COMMON_DT_FACTOR`) | Metal-grain timestep factor after initial steps (> 0) |
| `--metal-dt-factor-init` | VALUE | from config (`METAL_DT_FACTOR_INIT` or `COMMON_DT_FACTOR_INIT`) | Metal-grain timestep factor during initial steps (> 0) |
| `--metal-n-init-steps` | VALUE | from config (`METAL_N_INIT_STEPS` or `COMMON_N_INIT_STEPS`) | Metal-grain number of initial short-timestep steps (integer, ≥ 0) |
| `--metal-xnh-stop` | VALUE | from config (`METAL_XNH_STOP` or `COMMON_XNH_STOP`) | Metal-grain stop threshold for nH [cm⁻³] (> 0) |
| `--metal-cr-col-dens` | VALUE | from config (`METAL_CR_ATTEN_COL_DENS` or `COMMON_CR_ATTEN_COL_DENS`) | Metal-grain CR attenuation column density [g cm⁻²] (> 0) |
| `--metal-cr-second-frac` | VALUE | from config (`METAL_CR_ATTEN_SECOND_FRAC`) | Default SRA fraction of the unattenuated CR rate (≥ 0). Not with `--metal-sra-rate` |
| `--metal-sra-rate` | VALUE | from config (`METAL_SRA_RATE`), else unset | Override the short-lived radionuclide scale (≥ 0). Not with `--metal-cr-second-frac` |
| `--metal-lra-rate` | VALUE | from config (`METAL_LRA_RATE`), else unset | Override the long-lived radionuclide scale (≥ 0). Not with `--metal-cr-metal-bkgnd` |
| `--metal-cr-metal-bkgnd` | VALUE | from config (`METAL_CR_METAL_BKGND`) | Default LRA coefficient [s⁻¹ per solar metallicity] (≥ 0). Not with `--metal-lra-rate` |
| `--metal-t-cr-des` | VALUE | from config (`METAL_T_CR_DES`) | Metal-grain CR desorption spike temperature [K] (advanced, > 0) |
| `--metal-c-gas-frac` | VALUE | from config (`METAL_C_GAS_FRAC`) | Initial C gas-phase fraction ([0, 1]) |
| `--metal-o-gas-frac` | VALUE | from config (`METAL_O_GAS_FRAC`) | Initial O gas-phase fraction ([0, 1]) |
| `--metal-mg-gas-frac` | VALUE | from config (`METAL_MG_GAS_FRAC`) | Initial Mg gas-phase fraction ([0, 1]) |
| `--metal-chem-table` | DIR | from config (`METAL_CHEM_TABLE` or `COMMON_CHEM_TABLE`) | Metal-grain chemistry table (HDF5) |
| `--build-dir` | DIR | from config (`BUILD_DIR`, fallback `build`) | CMake build directory |
| `--out-dir` | DIR | from config (`OUT_DIR`, fallback `results`) | Root for HDF5 output (`DIR/primordial/`, `DIR/metal_grain/`) |
| `--save-dir` | DIR | from config (`SAVE_DIR`, fallback `results`) | Root for figure output (`DIR/primordial/`, `DIR/metal_grain/`) |
| `--config` | FILE | `params/default.conf` | Parameter file path |
| `--minimal` | — | off | Run primordial with the compact minimal network (`arche_collapse_prim_minimal`).  Primordial HDF5 stem becomes `collapse_CR<...>_min...`; when launched via `run_collapse.sh`, a non-`_min` alias symlink is also created for plot/resample compatibility |
| `--metal-minimal` | — | off | Run metal-grain with the compact minimal network (`arche_collapse_metal_minimal`, `Nakauchi2021_Minimal`, 44 species).  Metal HDF5 stem becomes `collapse_CR<...>_Z<...>..._min.h5` (the `_min` tag is appended at the end of the stem); a non-`_min` alias symlink is also created for plot/resample compatibility |
| `--no-config` | — | — | Disable parameter file loading |
| `--no-build` | — | — | Skip CMake build step |
| `--no-prim` | — | — | Skip primordial collapse |
| `--no-metal` | — | — | Skip metal-grain collapse |
| `--no-plot` | — | — | Skip `analyze_collapse.py` |
| `--fig-combo` | — | — | Also produce summary figure (`fig_summary_<tag>.png`) |
| `--resample` | — | enabled | Force resampling even when `--no-plot` is set |
| `--no-resample` | — | — | Skip `resample_collapse.py` |

### Config keys (`params/default.conf`)

`run_collapse.sh` accepts the same `PRIM_*` / `METAL_*` variables listed above,
plus optional shared keys:

Policy:
- `COMMON_*` is allowed only for keys used by both primordial and metal runs.
- For metal-only keys, use `METAL_*` only (no `COMMON_*` counterpart).

`params/default.conf` is organized into:
- General operation keys (top/middle blocks)
- Advanced keys (expert knobs) collected at file end

| Key | Description |
|---|---|
| `COMMON_ZETA0` | Shared CR ionization rate (`PRIM_ZETA0`, `METAL_ZETA0`) |
| `COMMON_FF_RET` | Shared free-fall retardation (`PRIM_FF_RET`, `METAL_FF_RET`) |
| `COMMON_FRET_TABLE` | Shared f_ret step-function table |
| `COMMON_FF_GAMMA` | Enable gamma-dependent collapse factor for both runs (`PRIM_FF_GAMMA`, `METAL_FF_GAMMA`) |
| `COMMON_FF_GAMMA_SOURCE` | γ of the collapse factor for both runs (`PRIM_FF_GAMMA_SOURCE`, `METAL_FF_GAMMA_SOURCE`): `adiabatic` (default) or `effective` |
| `COMMON_JLW21` | Shared Lyman-Werner intensity |
| `COMMON_REDSHIFT` | Shared cosmological redshift |
| `COMMON_TK0` | Shared initial gas temperature |
| `COMMON_YE0` | Shared initial electron fraction |
| `COMMON_YH2` | Shared initial H₂ fraction |
| `COMMON_YHD` | Shared initial HD fraction |
| `COMMON_YHE` | Shared initial He/H number ratio (default 8.33e-2) |
| `COMMON_MASS_PER_H` | Mass per H nucleus for both runs (`PRIM_MASS_PER_H`, `METAL_MASS_PER_H`): `constant` (default) or `composition` |
| `COMMON_H2HEAT_NCR` | Critical density of the H₂ formation heating for both runs (`PRIM_H2HEAT_NCR`, `METAL_H2HEAT_NCR`): `cascade` (default), `omukai2000` (the default before) or another value of `PRIM_H2HEAT_NCR`; `PRIM_H2HEAT_NCR` / `METAL_H2HEAT_NCR` set one run |
| `COMMON_H2HEAT_CASCADE_SPLIT`, `_GRAIN`, `_GRAIN_WEIGHTS`, `_HIGHV`, `_ROT`, `_XROT`, `_LOWT` | Shared sub-options of `cascade` (`PRIM_H2HEAT_CASCADE_*`, `METAL_H2HEAT_CASCADE_*` set one run); `_GRAIN` and `_GRAIN_WEIGHTS` apply to the metal run only |
| `COMMON_LW_SPECTRUM`, `COMMON_LW_TBB` | Spectral shape of the H⁻ photodetachment (`flat` default, `powerlaw`, `blackbody`) and black-body temperature [K] for both runs; `PRIM_LW_*` / `METAL_LW_*` set one run |
| `COMMON_ABUNDANCE_SET` | Shared abundance preset (`solar`, `default`, `alpha-enhanced`) |
| `COMMON_XNH0` | Shared initial H number density |
| `COMMON_OUTPUT_STRIDE` | Shared output stride |
| `COMMON_MAX_ITER` | Shared max iteration count |
| `COMMON_DT_FACTOR` | Shared timestep factor after initial steps |
| `COMMON_DT_FACTOR_INIT` | Shared timestep factor during initial steps |
| `COMMON_N_INIT_STEPS` | Shared number of initial short-timestep steps |
| `COMMON_XNH_STOP` | Shared stop threshold for nH |
| `COMMON_CR_ATTEN_COL_DENS` | Shared CR attenuation column density scale |
| `COMMON_CHEM_TABLE` | Default chemistry table (HDF5) used when per-network values are unset |
| `METAL_GRAIN_BALANCE` | Energy balance of the grain temperature: `emitter_field` (default), `tgas_field` (the default before) |
| `METAL_PHOTO_REVERSE_FIELD` | Radiation field of the photon-emitting reverse reactions: `mix` (default), `tgas` (the default before) |
| `METAL_WATER_CHAIN_RATES` | Coefficients of reactions 348, 377, 410: `default` (default), `rate22` |
| `METAL_OI_H_COEF`, `METAL_CI_H_COEF`, `METAL_FS_H2_COEF`, `METAL_FS_ELECTRON_COEF`, `METAL_FS_HE` | O I / C I fine-structure collision coefficients: `abrahamsson2007`, `abrahamsson2007`, `rule`, `proton`, `off` (the defaults).  See [O I and C I fine-structure collision coefficients](#o-i-and-c-i-fine-structure-collision-coefficients) |

If both `COMMON_*` and run-specific keys are present in config, run-specific
keys (`PRIM_*`, `METAL_*`) take precedence for that run.

> **Policy — `METAL_T_CR_DES`**:
> Keep the default (`70.0`) for routine runs.
> Override only for comparison experiments, and record the chosen value in the run log / notes.

> **Note — initial conditions**: `PRIM_TK0 / PRIM_YE0 / PRIM_YH2 / PRIM_YHD` and
> `METAL_TK0 / METAL_YE0 / METAL_YH2 / METAL_YHD` can be set either as CLI options
> (see table above) **or** as environment variables exported before calling the script;
> the CLI option takes precedence.

> **Note — `PRIM_FRET_TABLE` / `METAL_FRET_TABLE`**: these can also be exported
> before calling `run_collapse.sh` as an alternative to `--prim-fret-table` /
> `--metal-fret-table`.

> **Note — parameter precedence**:
> CLI options > environment variables > config file (`default.conf` or `--config`).
>
> For shared CLI parameters, `--prim-*` / `--metal-*` override `--common-*` on each side.

### Examples

```bash
# With default config (`params/default.conf`)
bash run_collapse.sh --prim-zeta0 1e-17 --metal-zeta0 1e-17 --metal-z-metal 1e-3

# With custom config file
bash run_collapse.sh --config params/default.conf \
    --prim-zeta0 1e-17 --metal-zeta0 1e-17 --metal-z-metal 1e-3

# Disable config loading (legacy env/CLI-only mode)
bash run_collapse.sh --no-config \
    --prim-zeta0 1e-17 --metal-zeta0 1e-17 --metal-z-metal 1e-3

# Skip build and primordial; only re-run metal and plot
bash run_collapse.sh --no-build --no-prim \
    --metal-zeta0 1e-16 --metal-z-metal 1.2e-4

# With free-fall retardation
bash run_collapse.sh --prim-zeta0 1e-17 --prim-ff-ret 3.0 \
                   --metal-zeta0 1e-17 --metal-z-metal 1e-3 --metal-ff-ret 3.0

# With gamma-dependent collapse factor (Higuchi+2018 Eq.5-7); the default
# source is adiabatic, add --common-ff-gamma-source effective for gamma_eff
bash run_collapse.sh --prim-zeta0 1e-17 --metal-zeta0 1e-17 --metal-z-metal 1e-3 \
                   --common-ff-gamma

# With cosmological redshift
bash run_collapse.sh --prim-zeta0 1e-17 --prim-redshift 20 \
                   --metal-zeta0 1e-17 --metal-z-metal 1e-3 --metal-redshift 20

# With Lyman-Werner radiation field (J_21 = 1e3, DCBH scenario)
bash run_collapse.sh --prim-zeta0 1e-17 --prim-jlw21 1e3 \
                   --metal-zeta0 1e-17 --metal-z-metal 1e-3 --metal-jlw21 1e3

# Build and simulate only (no plots)
bash run_collapse.sh --prim-zeta0 1e-17 --metal-zeta0 1e-17 --metal-z-metal 1e-3 \
                   --no-plot

# Custom initial conditions (warm, pre-ionised gas)
bash run_collapse.sh --prim-zeta0 0 \
                   --prim-tk0 500 --prim-ye0 1e-3 --prim-yh2 1e-5 \
                   --no-metal

# Primordial minimal network (README quickstart case 1-A)
bash run_collapse.sh --no-metal --minimal --prim-zeta0 0 --prim-redshift 20 \
                   --fig-combo --no-resample \
                   --save-dir results/quickstart/case_1A \
                   --out-dir results/quickstart/case_1A

# Metal minimal network (README quickstart case 4-A)
bash run_collapse.sh --no-prim --metal-minimal --metal-zeta0 1e-17 --metal-z-metal 1e-3 \
                   --fig-combo --no-resample \
                   --save-dir results/quickstart/case_4A \
                   --out-dir results/quickstart/case_4A
```
