# Example: Nakauchi et al. 2019 — primordial reduced-vs-full comparison

Primordial (zero-metal) one-zone collapse, comparing the **reduced
Nakauchi2019_Minimal** model (15 species) against the **full Nakauchi2019**
model (23 species), in the spirit of

> Nakauchi, Omukai & Susa (2019) MNRAS, 488, 1846
> [[ADS](https://ui.adsabs.harvard.edu/abs/2019MNRAS.488.1846N/abstract)]

It uses the same figure format as the [`nakauchi2021`](../nakauchi2021/) metal
example, with one change: primordial chemistry has **no metallicity axis**, so
the two lower rows — which hold `log y(e⁻)` and `log y(gr⁻)` in the metal Fig.10
— are replaced by a **major / minor species breakdown** of the Minimal network.
Every species the Minimal model carries is plotted, so the figure doubles as a
species-by-species reduced-vs-full validation.

## Grid

`run_prim.sh` runs 3 cosmic-ray ionization rates × {reduced, full} = 6
collapses, each to nₕ = 10²³ cm⁻³:

| Parameter | Values |
|---|---|
| ζ_ion | 0, 10⁻¹⁷, 10⁻¹⁵ s⁻¹ |
| network | reduced (`arche_collapse_prim_minimal`) / full (`prim_collapse`) |

The model choices are the defaults (see
[`docs/parameters.md`](../../docs/parameters.md)). For the H₂ formation heating of
ARCHE 2.0.1, uncomment the line `PRIM_H2HEAT_NCR=omukai2000` in `run_prim.sh`.

## Usage

Run from the **project root**:

```bash
# Step 1: build both binaries + run the 6-case grid
bash examples/nakauchi2019/run_prim.sh
#   (re-run with --no-build to reuse already-built binaries)

# Step 2: plot
python3 examples/nakauchi2019/plot_prim.py
```

Output:
- data: `results/nakauchi2019/collapse_CR<ζ>[_min].h5`
- figure: `results/nakauchi2019/fig_prim_reduced_vs_full.png`

## Panels

| Row | Content |
|---|---|
| (a) | T_gas |
| (b) | y(H₂), y(HD) |
| (c) | **Major species**: H, He, e⁻, H⁺, D |
| (d) | **Minor species**: H⁻, H₂⁺, H₃⁺, He⁺, D⁺, Li, LiH, Li⁺ |

Columns are the three ζ_ion values. In rows (c)/(d) colour = species (legend in
the rightmost column). To make the near-perfect reduced/full agreement readable
at a glance, the **full** model (23 sp) is drawn as a **thick dashed line**
and the **reduced** Minimal model (15 sp) as a **thin solid line** on top: where
they agree the solid line tracks the dashes; where they diverge the solid line
visibly leaves them.

The major/minor split is by typical abundance and is set near the top of
`plot_prim.py` (`MAJOR` / `MINOR` lists) — adjust there if you prefer a different
grouping.

## Notes

- Reduced and full agree within 0.02 dex in T, and at nₕ < 10¹⁵ cm⁻³ within 0.03 dex
  in H₂, HD and e⁻. At nₕ = 10²³ cm⁻³ the reduced model has 0.1 dex less H₂ and HD.
- **He⁺**: the Minimal network produces He⁺ only via cosmic-ray ionization (it
  omits collisional He ionization and the H/He charge-transfer reactions). Its He⁺
  therefore stays ~0 at nₕ ≳ 10¹⁹ cm⁻³, where the full network forms it
  collisionally. With cosmic rays it has up to 1 dex more He⁺ at nₕ ~ 10⁶ cm⁻³
  (ζ_ion = 10⁻¹⁷ s⁻¹).
- **Trace species with cosmic rays**: H₂⁺ and H₃⁺ are up to 0.3 dex lower in the
  reduced model at nₕ ~ 10⁴–10⁶ cm⁻³. LiH differs below y ~ 10⁻¹⁷.

## Output

![Primordial reduced vs full](../../docs/img/examples/nakauchi2019/fig_prim_reduced_vs_full.png)
