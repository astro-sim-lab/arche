# Example: Nakauchi et al. 2021

Reproduces **Figures 10 and 11** of

> Nakauchi, Omukai & Susa (2021) MNRAS, 502, 3394
> [[ADS](https://ui.adsabs.harvard.edu/abs/2021MNRAS.502.3394N/abstract)]

with the arche `metal_grain` network, comparing the **reduced metal
Minimal** model (44 species) against the **full Nakauchi2021** model (95
species) over a one-zone gravitational collapse to nₕ = 10²³ cm⁻³. Both counts
include the metals locked in the dust (C_s, O_s, Mg_s; the full model also
Na_s, K_s) and the grain-volume tracer Gr_v.

## Grid — Figure 10

`run_fig10.sh` runs 7 metallicities × 3 cosmic-ray ionization rates × {reduced,
full} = 42 collapses:

| Parameter | Values |
|---|---|
| Z/Z☉ | 1, 10⁻¹, 10⁻², 10⁻³, 10⁻⁴, 10⁻⁵, 10⁻⁶ |
| ζ_ion | 0, 10⁻¹⁷, 10⁻¹⁵ s⁻¹ |
| network | reduced (`arche_collapse_metal_minimal`) / full (`metal_collapse`) |

## Model choices

The scripts use the default model choices of ARCHE. Three of them differ from those of
ARCHE 2.0.1 (see [`docs/parameters.md`](../../docs/parameters.md)):

| Choice | Default | 2.0.1 |
|---|---|---|
| H₂ formation heating, `METAL_H2HEAT_NCR` | `cascade` | `omukai2000` |
| Grain energy balance, `METAL_GRAIN_BALANCE` | `emitter_field` | `tgas_field`, the balance of the paper (eq. 10) |
| Photon reverse field, `METAL_PHOTO_REVERSE_FIELD` | `mix` | `tgas` |

With the defaults T is higher by up to 0.2–0.5 dex at Z = 10⁻⁵–1 Z☉: at nₕ ≲ 10⁴ cm⁻³
for Z ≥ 10⁻¹ Z☉, at 10³–10¹² cm⁻³ for lower Z. With ζ_ion = 10⁻¹⁵ s⁻¹ and
Z = 10⁻⁵–10⁻⁴ Z☉ it is lower by up to 1 dex at nₕ ~ 1–10 cm⁻³.

To use the choices of 2.0.1, uncomment them in `run_fig10.sh`, `run_fig11.sh` or
`run_cr0_zscan.sh`.

## Ionization sources

ζ_ion is the unattenuated cosmic-ray rate `METAL_ZETA0`. As in the paper
(eqs. 12–15), the collapse adds two radionuclide terms to the attenuated cosmic
rays: short-lived, 7.6 × 10⁻¹⁹ (ζ_ion / 10⁻¹⁷ s⁻¹) s⁻¹, and long-lived,
1.4 × 10⁻²² (Z/Z☉) s⁻¹. The paper's runs at ζ_ion = 0 have no ionization
source at all (§3.1, p. 3397). ARCHE keeps the long-lived term at ζ_ion = 0
by default, so `run_fig10.sh`, `run_fig11.sh` and `run_cr0_zscan.sh` switch it
off there with `METAL_LRA_RATE=0` (see
[External irradiation §7.1.2](../../docs/physics/07_external_irradiation.md#712-cosmic-rays-and-radioactive-elements)).

## Usage — Figure 10

Run from the **project root**:

```bash
# Step 1: build both binaries + run the 42-case grid
bash examples/nakauchi2021/run_fig10.sh
#   (re-run with --no-build to reuse already-built binaries)

# Step 2: plot
python3 examples/nakauchi2021/plot_fig10.py
```

Output:
- data: `results/nakauchi2021/collapse_CR<ζ>_Z<z>[_min].h5`
- figure: `results/nakauchi2021/fig10_reproduction.png`

## Panels (paper layout)

| Row | Content | y-range | nₕ range |
|---|---|---|---|
| (a) | T_gas | 10⁰–10⁴ K | –10²³ |
| (b) | y(H₂), y(HD) | 10⁻⁸–10⁰ | –10²³ |
| (c) | y(e⁻) | 10⁻¹⁴–10⁻⁴ | –10²³ |
| (d) | y(gr⁻) | 10⁻¹⁸–10⁻⁸ | –10²³ |

Columns are the three ζ_ion values; colour = metallicity (black = 1 Z☉ → orange
= 10⁻⁶ Z☉, matching the paper's legend). To make the near-perfect reduced/full
agreement readable at a glance, the **full** model is drawn as a **thick dashed
line** and the **reduced** model as a **thin solid line** on top:
where they agree the solid line tracks the dashes; where they diverge
(e.g. e⁻ at nₕ ≳ 10¹⁵) the solid line visibly leaves the dashes.

## Agreement with the paper

The differences between reduced and full are for the plotted range, nₕ ≥ 1 cm⁻³. With
ζ_ion = 10⁻¹⁵ s⁻¹ they are larger at the start of the collapse, nₕ < 1 cm⁻³ (up to
0.3 dex in T).

- **(a) T**: lower Z → hotter at nₕ ~ 10⁸–10¹¹ cm⁻³ (weaker dust cooling). Reduced and full
  agree within 0.05 dex, except at Z = 10⁻⁴ Z☉ near nₕ = 10¹¹ cm⁻³ (0.2 dex) and
  with ζ_ion = 10⁻¹⁵ s⁻¹ at nₕ ≲ 10⁴ cm⁻³ (0.1 dex).
- **(b) H₂/HD**: reduced and full agree within 0.1 dex, except with
  ζ_ion = 10⁻¹⁵ s⁻¹ at nₕ ~ 1 cm⁻³, where the reduced model has up to 0.2 dex more
  H₂ and 0.4 dex more HD.
- **(c) e⁻**: for nₕ ≳ 10¹⁵ cm⁻³ the reduced model falls below the full one, by up to
  3–5 dex at 1 Z☉ and less at lower Z — the missing K/Na collisional ionization channels (the
  paper's key point). Below that density the two agree within 1 dex where
  y(e⁻) > 10⁻¹⁰. At ζ_ion = 0 and Z ≥ 10⁻² Z☉ the full model keeps a low plateau
  (y(e⁻) ~ 10⁻¹¹ at 1 Z☉, nₕ ~ 10–10³ cm⁻³) made by CH + O → HCO⁺ + e⁻, a reaction
  that the reduced network leaves out.
- **(d) gr⁻**: grain negative charge grows with metallicity at low density. Reduced and
  full agree within 0.3 dex at nₕ < 10¹⁵ cm⁻³, except on the plateau above (0.8 dex).

## Output

![Nakauchi2021 Fig.10 reproduction](../../docs/img/examples/nakauchi2021/fig10_reproduction.png)

---

## Companion grid — CR = 0 metallicity scan

`run_cr0_zscan.sh` runs the **full** `metal_grain` network at ζ_ion = 0 over the
same 7 metallicities, without the reduced/full comparison. It isolates the
metallicity dependence when no ionization source is present: like the
paper's ζ_ion = 0 runs, it also switches off the long-lived radionuclide term
(`--metal-lra-rate 0`, see [Ionization sources](#ionization-sources)).

| Parameter | Values |
|---|---|
| Z/Z☉ | 1, 10⁻¹, 10⁻², 10⁻³, 10⁻⁴, 10⁻⁵, 10⁻⁶ |
| ζ_ion | 0 s⁻¹ |
| network | full (`metal_collapse`) |

Run from the **project root**:

```bash
# Step 1: build the binary + run the 7-case grid
bash examples/nakauchi2021/run_cr0_zscan.sh
#   (re-run with --no-build to reuse an already-built binary)

# Step 2: plot
python3 examples/nakauchi2021/plot_cr0_zscan.py
```

Output:
- data: `results/cr0_zscan/metal_grain/collapse_CR0_Z<z>.h5`
- figure: `results/cr0_zscan/fig_cr0_zscan.png`

Panels: T, y(e⁻), y(H₂) + y(HD) (H₂ solid, HD dashed), and y(gr⁻), each against
nₕ with one curve per metallicity.

---

## Figure 11 — magnetic Reynolds number

`run_fig11.sh` runs the **full** `metal_grain` network for the 4 × 3 cases of the
paper's Figure 11 and evaluates the magnetic Reynolds number at the Jeans scale on
each collapse track with the `magnetic_reynolds` application:

  Rm(λ_J) = v_ff λ_J / (η_O + η_A),  v_ff = λ_J / (3 t_ff)

(paper eq. 41). η_O and η_A come from `arche::model_resistivity` for the
composition, nₕ and T of each output row, on log₁₀(B/G) = −10 … 10 (401 points).
The collapse is computed without magnetic fields, so one track serves every B.

| Parameter | Values |
|---|---|
| Z/Z☉ | 10⁻⁶, 10⁻⁴, 10⁻², 1 |
| ζ_ion | 0, 10⁻¹⁷, 10⁻¹⁵ s⁻¹ |
| network | full (`metal_collapse`) |

Run from the **project root**:

```bash
# Step 1: build both binaries, run the 12 collapses and the Rm maps
bash examples/nakauchi2021/run_fig11.sh
#   --no-build     reuse already-built binaries
#   --no-collapse  reuse binaries and the collapse files already in the output
#                  directory (run_fig10.sh writes the same 12 full-network files)

# Step 2: plot
python3 examples/nakauchi2021/plot_fig11.py
```

Output:
- data: `results/nakauchi2021/collapse_CR<ζ>_Z<z>.h5` (collapse track) and
  `results/nakauchi2021/rm_CR<ζ>_Z<z>.h5` (`nH`, `T_K`, `rho`, `lambda_J`,
  `t_ff`, `B_cr`, `log10_B`, `eta_O` (per row), `eta_A` and `Rm` (row × B))
- figure: `results/nakauchi2021/fig11_reproduction.png`

Panels follow the paper: rows are Z/Z☉ = 10⁻⁶, 10⁻⁴, 10⁻², 1, columns are the
three ζ_ion values; colour is log Rm clipped to [−2, 10]; black contours are
log Rm = 0 (thick) and 2, 4, 6, 8, 10 (thin); the white curve is
B_crit = (4πG M_J ρ / λ_J)^{1/2} (N21 eq. 43) with M_J = (π/6) ρ λ_J³, the mass
of a sphere of diameter λ_J (the `B_cr` and `M_J` datasets).

### Agreement with the paper (ζ_ion = 0)

| Z/Z☉ | Rm < 1 at every B (Ohmic), paper | here | recoupling, here | Rm(B_crit) < 1 from, paper | here |
|---|---|---|---|---|---|
| 10⁻⁶ | nₕ ≳ 10¹⁵ | 10^15.4 | 10^16.4 | — | 10^15.2 |
| 10⁻⁴ | ≳ 10¹⁰ | 10^10.0 | 10^16.5 | ≳ 10⁵ | 10^5.0 |
| 10⁻² | ≳ 10⁸ | 10^7.9 | 10^15.8 | ≳ 10³ | 10^2.6 |
| 1 | ≳ 10⁸ | 10^8.0 | 10^15.1 | ≳ 10¹ | 10^0.0 |

Densities are nₕ in cm⁻³ (g++ 11.4, Release, `-march=native`; icpx 2025.0 gives the
same values). "Rm(B_crit) < 1 from" is the lowest nₕ where Rm at B = B_crit falls
below 1. It is above 1 again at 10^7.3–10^8.0 and 10^8.5–10^9.4 for Z = 10⁻⁴ Z☉, at
10^6.2–10^7.1 for 10⁻² Z☉ and at 10^2.0–10^2.9 for 1 Z☉, where Rm(B_crit) stays
within a factor of ~4 of 1. The paper places the recoupling at nₕ ~ 10¹⁵–10¹⁷ cm⁻³. With ionization
sources the dissipating band narrows or disappears as in the paper's middle and right
columns (e.g. Z = 10⁻² Z☉: 10^12.9–10^15.7 at 10⁻¹⁷ s⁻¹, 10^15.1–10^15.7 at
10⁻¹⁵ s⁻¹; none at Z = 10⁻⁶ Z☉).

![Nakauchi2021 Fig.11 reproduction](../../docs/img/examples/nakauchi2021/fig11_reproduction.png)
