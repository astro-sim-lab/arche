[← 5. Dust grains](05_grains.md) · [Contents](README.md) · [7. External irradiation →](07_external_irradiation.md)

# 6. Cooling and heating

This chapter gives the terms of the net cooling rate per unit mass
(README, §3),

```math
\Lambda_\mathrm{net} = \Lambda_\mathrm{line} + \Lambda_\mathrm{cont}
  + \Lambda_\mathrm{chem} - \Gamma_\mathrm{CR} - \Gamma_\mathrm{X}
  \qquad [\mathrm{erg\ g^{-1}\ s^{-1}}].
```

The choice of processes follows Nakauchi, Omukai & Susa (2021, hereafter N21,
§2). Ly α, H₂ and HD line cooling are those of Nakauchi, Omukai & Susa (2019,
hereafter N19, §2), with the HD cooling coefficient and escape fraction of
§6.1.4. The CO, OH and H₂O
line cooling is that of Omukai, Hosokawa & Yoshida (2010, hereafter O10). The
fine-structure lines, $`\Lambda_\mathrm{cont}`$ and $`\Lambda_\mathrm{chem}`$
follow Omukai (2000, hereafter O00), with the C I and O I collision rates of
Nakauchi, Omukai & Schneider (2018). The column densities are one-sided, from the centre
of the core to its edge, as in Omukai (2001, hereafter O01; §6.1.2). Omukai et
al. (2005) is cited as O05. The X-ray heating $`\Gamma_\mathrm{X}`$ is
in Chapter 7.

All models have H₂, HD and Ly α line cooling, gas continuum cooling, chemical
cooling and heating, and cosmic-ray heating. The metal models add the lines
of CO, OH, H₂O, C II, C I and O I and the dust continuum. The source code is
in `cooling/{cooling,cooling_molecular,cooling_grain,grain}.h`,
`solve/chemreact.h` (chemical cooling) and `solve/integrator.h`
(`continuum_at`, `lines_at`, `cr_heating`).

Notation local to this chapter: $`T_3 \equiv T/10^3`$ K, $`T_5 \equiv T/10^5`$ K;
$`y_X`$ is the abundance of species $`X`$ per H nucleus and $`T_\mathrm{rad}`$ the
CMB temperature [K] (README, §4); $`Z`$ is the metallicity in units of
$`Z_\odot`$. A cooling coefficient $`L`$ (erg s⁻¹ per molecule, or erg cm³ s⁻¹
per molecule and collision partner, as stated) is distinct from the shielding
length $`L_\mathrm{sh}`$ [cm]. $`A_{ij}`$ is an Einstein coefficient [s⁻¹] and
$`\mu_X`$ the mass of species $`X`$ in units of $`m_\mathrm{p}`$. 1 eV =
1.602176634×10⁻¹² erg.

---

## 6.1 Governing equations

### 6.1.1 Line cooling and photon escape

The cooling rate of species $`X`$ by its transitions $`i \rightarrow j`$ is

```math
\Lambda_X = \frac{1}{\rho} \sum_{i > j} n(X, i)\, A_{ij}\, \beta_{ij}\, h\nu_{ij}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}]
\qquad \text{(O00, eq. 9)},
```

with the level populations $`n(X, i)`$ from statistical equilibrium (O00,
eqs. 10–11). The escape probability of a line of optical depth
$`\tau_{ij}`$ in a uniformly collapsing core, attenuated by the continuum, is

```math
\beta_{ij} = \frac{1 - e^{-\tau_{ij}}}{\tau_{ij}}\, e^{-\tau_\mathrm{cont}}
\qquad \text{(O00, eq. 12; Takahashi, Hollenbach \& Silk 1983)}.
```

### 6.1.2 Column densities and continuum depth

The column density of species $`X`$ is $`N_X = y_X n_\mathrm{H} L_{\mathrm{sh},X}`$
[cm⁻²], with the shielding length

```math
L_{\mathrm{sh},X} = \min\!\left(\frac{\lambda_\mathrm{J}}{2},\ 3\, v_{\mathrm{D},X}\, t_\mathrm{eff}\right)
\quad [\mathrm{cm}],
\qquad v_{\mathrm{D},X} = \sqrt{\frac{2 k_\mathrm{B} T}{\mu_X m_\mathrm{p}}}
\qquad \text{(O01, eqs. B19–B20)},
```

where $`t_\mathrm{eff}`$ is the collapse time of Chapter 1. Every column of the
models is one-sided, from the centre of the core to its edge. The core is the
sphere of diameter $`\lambda_\mathrm{J}`$ whose mass is $`M_\mathrm{J}`$
(Chapter 1, §1.1.5), of radius $`\lambda_\mathrm{J}/2`$ (O01, §2 and eq. 11). The second branch is the length
$`v_{\mathrm{D},X}/(dv/dr)`$ over which the flow shifts a line by its Doppler
width, with $`dv/dr = 1/(3t_\mathrm{eff})`$ for homologous collapse (O01,
eq. B20, with $`t_\mathrm{ff}`$ replaced by $`t_\mathrm{eff}`$). O00 (eqs. 6, 14
and 15) and O05 (eq. 11) take the lengths across the core, $`\lambda_\mathrm{J}`$
and $`2 v_{\mathrm{D},X}/(dv/dr)`$, twice these.

Every process takes the column as it is: the optical depths of the metal
lines (C II, C I and O I, §6.1.6; CO, OH and H₂O, §6.1.5), the H₂ and HD
escape fractions (§6.1.3–§6.1.4), the continuum depth below, the photo
reverses (§6.1.7), the Lyman–Werner shielding factors and the attenuation of
cosmic rays and X-rays (Chapter 7, §7.1.1, §7.1.2 and §7.1.4). The H₂ and HD
escape fractions are fits to the line-averaged escape fraction of an LTE slab
as a function of its one-sided column, measured from a point outward
(Fukushima, Omukai & Hosokawa 2018, hereafter F18, §4.2 and App. B; the HD
fit uses the same definition), and the Lyman–Werner factors are fits for slabs
as functions of the column from the irradiated face. Where
$`L_{\mathrm{sh},X} = v_{\mathrm{D},X}/(dv/dr)`$ (velocity-limited), the line
optical depth is the Sobolev optical depth, proportional to
$`N_X/v_{\mathrm{D},X} = y_X n_\mathrm{H}/(dv/dr)`$. The line factor
$`(1 - e^{-\tau})/\tau`$ is exact for it in the Sobolev (large velocity
gradient) limit of a homologous ($`v \propto r`$) flow, where the velocity
gradient is $`dv/dr`$ in every direction.

The one-zone model follows the centre of a collapsing core: the flat central
region of a Penston–Larson-type collapse, outside which the density falls as
$`r^{-2}`$ (O00, §2.1). The envelope adds little to the columns the processes
use (derivation from the isothermal Larson–Penston solution before core
formation, with the central density and the asymptote of Hunter 1977: in
units of $`\rho_\mathrm{c}\lambda_\mathrm{J}`$, the column from the centre to
infinity is 0.760 and that inside $`r = \lambda_\mathrm{J}/2`$ is 0.392). An
opacity that grows with density weights the core: for
$`\kappa \propto \rho`$ (H₂ collision-induced absorption) the depth from the
centre to infinity is that of a column of 0.387. A line photon from the centre
leaves resonance with the infalling gas where the infall speed reaches its
Doppler parameter, 0.91–1.52 times the sound speed for HD and H₂ at
$`\mu`$ = 1.23–2.3, at $`r`$ = 0.30–0.57 $`\lambda_\mathrm{J}`$, which holds a
column of 0.27–0.43. The one-sided column, 0.5, is within 0.27 dex of each of
these. The depth across the core, 1, exceeds them by 0.12–0.57 dex; it is
nearest (0.12 dex) for an opacity independent of density, as for the Lorentz
wings of H I in the Lyman–Werner band.

The branch of $`L_{\mathrm{sh},X}`$ follows from

```math
R_X \equiv \frac{3\, v_{\mathrm{D},X}\, t_\mathrm{eff}}{\lambda_\mathrm{J}/2}
= 2.598 \left(\frac{\mu}{\mu_X}\right)^{1/2} \frac{t_\mathrm{eff}}{t_\mathrm{ff}},
```

with $`\mu`$ the mean molecular weight and $`\lambda_\mathrm{J}`$,
$`t_\mathrm{ff}`$ of Chapter 1; $`R_X < 1`$ is velocity-limited. $`R_X`$
depends on the state only through $`\mu`$ and $`t_\mathrm{eff}/t_\mathrm{ff}`$.
For $`t_\mathrm{eff} = t_\mathrm{ff}`$ and $`\mu`$ = 1.11–2.29, $`R_X`$ is
1.93–2.78 for H₂, 1.58–2.27 for HD, 0.79–1.13 for C, 0.68–0.98 for O, 0.64–0.95 for OH and H₂O and
0.52–0.74 for CO. O, OH, H₂O and CO are velocity-limited over this range, H₂ and
HD Jeans-limited, and C crosses $`R_\mathrm{C} = 1`$ at $`\mu = 1.78`$, between
atomic and molecular gas. With $`t_\mathrm{eff} \ge 1.94\, t_\mathrm{ff}`$ at
the same $`\mu`$, every species is Jeans-limited.

The continuum optical depth and the continuum escape fraction are

```math
\tau_\mathrm{cont} = (\kappa_\mathrm{gas} + Z\,\kappa_\mathrm{gr})\,\rho\,\frac{\lambda_\mathrm{J}}{2},
\qquad
\beta_\mathrm{cont} = \min\left(1,\ \tau_\mathrm{cont}^{-2}\right)
\qquad \text{(O01, eq. 11; O00, eq. 21)},
```

with the mean opacities $`\kappa_\mathrm{gas}`$ and $`\kappa_\mathrm{gr}`$
[cm² g⁻¹] of §6.1.7 and Chapter 5, §5.1.1 ($`\kappa_\mathrm{gr} = 0`$ in the
primordial models). In the models without grains the default
(`ContEmission::abundances_tau`, §6.1.7) replaces the table's $`\kappa_\mathrm{gas}`$
by $`(\kappa_\mathrm{P}\kappa_\mathrm{R})^{1/2}`$ at the cell's abundances. This $`\beta_\mathrm{cont}`$ (`ContEscape::step`) is the one of the
grain models with the LTE table. The primordial default and the abundance-based grain mixture use the smooth form below. The column $`\rho\lambda_\mathrm{J}/2`$ [g cm⁻²] equals
$`(1 + 4y_\mathrm{He})\,m_\mathrm{p} N_\mathrm{H}/2`$ with N21's
$`N_\mathrm{H} = n_\mathrm{H}\lambda_\mathrm{J}`$ (§2), the depth across the core. The collapse
applications build these columns. In the embedded library the host supplies
the line columns and the column mass $`\rho L`$ (`ChemShielding`).

**Smooth escape fraction: the default of the models without grains**
(`ChemParams::cont_escape = ContEscape::model_default` or `ContEscape::smooth`;
`cont_escape_fraction` in `solve/integrator.h`). The step form above
(`ContEscape::step`, `PRIM_CONT_ESCAPE=step`) has a log–log slope
$`d\ln\beta/d\ln\tau`$ that jumps from 0 to −2 at $`\tau_\mathrm{cont} = 1`$. The
models without grains use by default the double power law of Hirano & Yoshida (2013,
hereafter HY13, eq. 6),

```math
\beta_\mathrm{cont} = \frac{1}{\left(1 + \tau_\mathrm{cont}\right)\left(1 + \tau_\mathrm{cont}/10\right)}
\qquad \text{(HY13, eq. 6)},
```

on the same $`\tau_\mathrm{cont}`$. HY13 chose it to go as $`1/(1 + \tau)`$ for small
τ and as $`1/\tau^2`$ for large τ, call the form "somewhat ad hoc", and state that it
reproduces the net cooling of the radiative-transfer calculations of Omukai & Nishi
(1998) and Yoshida et al. (2008) (HY13 §2.2). At
$`\tau_\mathrm{cont}`$ = 0.5, 1, 3, 10 and 100 it gives 0.63, 0.45, 0.19, 0.045 and
9.0×10⁻⁴, against 1, 1, 0.11, 0.010 and 1.0×10⁻⁴ for the step form; for
$`\tau_\mathrm{cont} \gg 10`$ it is $`10/\tau_\mathrm{cont}^2`$. HY13 take the mean
of β over three directions with their own τ; here there is one depth. With
the LTE table the grain models use the step form only: their grain temperature is
solved together with $`\beta_\mathrm{cont}`$ (§6.2.4), and `chem_full_step` rejects an
explicit `smooth` there.

### 6.1.3 H₂

The H₂ cooling coefficient per molecule interpolates between the low-density
limit and LTE (Glover & Abel 2008, hereafter GA08, §2.3.5, eqs. 37–39):

```math
L_\mathrm{H_2} = \frac{L_\mathrm{LTE}}{1 + L_\mathrm{LTE}/L_{n\rightarrow 0}},
\qquad
L_{n\rightarrow 0} = n_\mathrm{H} \sum_k y_k\, L_k
\qquad [\mathrm{erg\ s^{-1}}],
```

over the collision partners $`k`$ = H, H₂, He, H⁺ and e⁻. Each $`L_k`$
[erg cm³ s⁻¹] is a polynomial in $`\log_{10} T_3`$ (Table 6.1).

Table 6.1: fits for the H₂ cooling coefficients $`L_k`$ [erg cm³ s⁻¹] by
collision partner, with the source and the temperature range [K] over which
the source gives each fit.

| Partner | Fit | Range of the source [K] |
|---|---|---|
| H | GA08 Table 8 (3:1 ortho:para), three pieces | 10–100, 100–1000, 1000–6000 |
| H₂ | GA08 Table 8 | 100–6000 |
| He | GA08 Table 8 | 10–6000 |
| H⁺ | Glover (2015a), eq. A3 | 10–10⁴ |
| e⁻ | GA08 Table 8 below 80.86 K; Glover (2015a), eqs. A1 (to 501.86 K) and A2 above | 10–200 (GA08); 100–500, 500–10⁴ |

$`L_\mathrm{LTE}`$ [erg s⁻¹] is the LTE fit given by Glover (2015b, §4.1.2),
valid for 100–10⁴ K. The cooling rate is

```math
\Lambda_\mathrm{H_2} = \frac{y_\mathrm{H_2} n_\mathrm{H}\, L_\mathrm{H_2}\,
f_\mathrm{esc}(N_\mathrm{H_2}, T)\, e^{-\tau_\mathrm{cont}}}{\rho}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}],
\qquad
f_\mathrm{esc} = \left(1 + \frac{N_\mathrm{H_2}}{N_\mathrm{c}}\right)^{-\alpha},
```

with $`\alpha(T)`$ and $`\log_{10} N_\mathrm{c}(T)`$ quintic polynomials in $`T`$
(F18, App. B, eqs. B1–B4 and their coefficient tables). $`f_\mathrm{esc}`$ is
evaluated at the one-sided column $`N_\mathrm{H_2}`$ of §6.1.2, the column of
its definition. The low-density sources are those of N19 (§2).

### 6.1.4 HD and Ly α

The HD cooling coefficient per molecule in the optically thin limit,
$`L_\mathrm{HD}`$ [erg s⁻¹], is by default (`ChemParams::hd_cooling = ncr`)
an interpolation between its low-density and LTE limits,

```math
L_\mathrm{HD} = L_\mathrm{LTE}
  \left[1 + \left(\frac{n_\mathrm{cr}}{n_\mathrm{H}}\right)^{s}\right]^{-1/s},
\qquad
n_\mathrm{cr} = \frac{L_\mathrm{LTE}}{L_\mathrm{low}},
\qquad s = 0.55,
```

with the H nuclei as colliders. With $`s = 1`$ it is the critical-density form
of Coppola, Lodi & Tennyson (2011b, eqs. 1–2; as in Hollenbach & McKee 1979 and
Galli & Palla 1998, GP98), whose transition is sharper than that of a
multi-level calculation. $`s`$ is a fit of this code to eq. 4 of Lipovka,
Núñez-López & Avila-Reese (2005), which is such a calculation: least squares in
log₁₀ L over 100–10³ K and 1–10⁸ cm⁻³, on a grid uniform in log T (0.0101 dex)
and log n_H (0.25 dex). The residual is 0.053 dex rms and 0.169 dex at most
(100 K, 30 cm⁻³), against 0.132 and 0.364 dex for $`s = 1`$. Temperatures above
10³ K are left out of the fit because eq. 4 lacks levels there that
$`L_\mathrm{LTE}`$ has (below). The use of the same $`s`$ below 100 K, outside the
range of eq. 4, is an assumption.

The choice of the collider is an assumption of this code as well: both
low-density fits are for HD–H collisions, and collisions with H₂, He, e⁻
and H⁺ are not counted separately, so in molecular gas $`n_\mathrm{cr}`$ carries
the HD–H rates (the LTE limit does not depend on the colliders). By construction $`L_\mathrm{HD} \le L_\mathrm{LTE}`$
and $`L_\mathrm{HD}`$ increases with $`n_\mathrm{H}`$; it is
$`n_\mathrm{H} L_\mathrm{low}`$ for $`n_\mathrm{H} \ll n_\mathrm{cr}`$ and
$`L_\mathrm{LTE}`$ for $`n_\mathrm{H} \gg n_\mathrm{cr}`$.

- $`L_\mathrm{LTE}(T)`$ [erg s⁻¹] is the fit of Coppola et al. (2011b, eq. 7,
  Table 1), $`\log_{10} L_\mathrm{LTE} = \sum_{n=0}^{5} a_n (\log_{10} T)^n`$
  with $`a_n`$ = −55.5725, 56.649, −37.9102, 12.698, −2.02424, 0.122393: the
  radiative cooling function with LTE level populations (their eqs. 3–4),
  from the dipole and quadrupole lines of HD (their §2.1). The source
  states that the fits are valid in the temperature range of its figures,
  10–10⁴ K for HD (Fig. 1).
- $`L_\mathrm{low}(T)`$ [erg cm³ s⁻¹] is the low-density coefficient per H
  nucleus. At $`T \ge T_\times`$ = 181.868 K it is the low-density fit of
  Lipovka, Núñez-López & Avila-Reese (2005, eq. 5),
  $`\log_{10} L_\mathrm{low}`$ = −42.45906 + 21.90083 t − 10.1954 t² +
  2.19788 t³ − 0.17286 t⁴, t = log₁₀ T (HD–H collisions, v = 0–3,
  J ≤ 8; their calculation covers 10²–2×10⁴ K). The source writes eq. 5
  without a density factor and states it for $`n_\mathrm{H}`$ up to
  10³–10⁴ cm⁻³; here it is read as the value per $`n_\mathrm{H}`$ = 1 cm⁻³
  (interpretation): it agrees with their eq. 4 at $`n_\mathrm{H}`$ = 1 cm⁻³ to
  0.038 dex over 100–10⁴ K.
  Below $`T_\times`$ it is GP98 eq. A.8,

  $`\displaystyle L_\mathrm{low} = 2\gamma_{10} E_{10}\, e^{-E_{10}/k_\mathrm{B}T} + \tfrac{5}{3}\gamma_{21} E_{21}\, e^{-E_{21}/k_\mathrm{B}T}, \qquad E_{10} = 128\,k_\mathrm{B},\ E_{21} = 255\,k_\mathrm{B},`$

  with $`\gamma_{J'J} = (a_0 + a_1 T^{\alpha})/1.27`$ [cm³ s⁻¹] and
  (a₀, a₁, α) = (4.4×10⁻¹², 3.6×10⁻¹³, 0.77) for 1→0 and
  (4.1×10⁻¹², 2.1×10⁻¹³, 0.92) for 2→1: the HD–He de-excitation
  coefficients fitted by GP98 (their Table A.3, T ≤ 600 K) and divided by
  1.27 for HD–H, as GP98 prescribe. GP98 state eq. A.8 for
  $`T \lesssim 10^3`$ K. The HD–He coefficients divided by 1.27 stand in for
  HD–H rates; no HD–H calculation is behind this branch (below 181.868 K). The
  first term is used as printed, 2γ₁₀; detailed balance with $`g_1/g_0`$ = 3
  would give 3γ₁₀, 0.18 dex more in that term, and the source does not say
  which is meant. $`T_\times`$ is where the two fits are equal, so
  $`L_\mathrm{low}`$ is continuous there while its slope d ln L/d ln T changes
  from 1.76 to 1.51; over 100–600 K, where
  both apply, they differ by at most 0.082 dex (at 100 K).
- The collision rates behind $`L_\mathrm{HD}`$ (HD–H, per H nucleus) differ
  from the HD–H₂ rates of Flower (1999) used below for the critical density of the
  J = 1→0 line:
  at 50 K, γ₁₀ = 9.2×10⁻¹² cm³ s⁻¹ against $`k_{10}`$ = 2.2×10⁻¹¹ cm³ s⁻¹.

Table 6.2: the coded $`L_\mathrm{LTE}`$ against the LTE level sum
$`\sum_i x_{\mathrm{u},i} A_i h\nu_i`$ over the bound levels of the ExoMol HD
line list ADJSAAM (Amaral et al. 2019), $`\log_{10}`$(coded/sum) [dex], with the
extensions of §6.2.2 outside 10–10⁴ K.

| T [K] | 2.725 | 5 | 10 | 20 | 50 | 100 | 243 | 500 | 1000 | 3000 | 10⁴ | 2×10⁴ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dex | +0.077 | +0.077 | +0.077 | −0.092 | +0.053 | −0.003 | −0.102 | −0.022 | +0.046 | −0.015 | −0.026 | −0.242 |

The critical density $`n_\mathrm{cr}`$ of the form is 1.8×10⁴, 1.0×10⁴,
8.5×10³, 8.0×10³, 3.2×10⁴, 9.6×10⁴ and 6.7×10⁵ cm⁻³ at 10, 20, 50, 100, 500,
10³ and 10⁴ K.
Inside the range of Lipovka et al. (2005, 10²–2×10⁴ K, 1–10⁸ cm⁻³) the form
deviates from their eq. 4 (their full calculation, H collisions) by −0.17 to
+0.12 dex at 100–1000 K and by −0.04 to +0.49 dex at 10³–2×10⁴ K. The
large positive values are at high density: at $`n_\mathrm{H} \gtrsim 10^5`$ cm⁻³ and
$`T \gtrsim 10^3`$ K, $`L_\mathrm{LTE}`$ includes levels above J = 8 and v = 3
that their calculation leaves out; Galli & Palla (2013, §5.1.2) note the
factor of about 2 above 700 K between the two.

The option `hd_cooling = lipovka2005` uses eq. 4 and Table 1 of Lipovka et al.
(2005) instead,

```math
\log_{10} L_\mathrm{HD} = \sum_{l,m=0}^{4} D_{lm}\, (\log_{10} T)^l\, (\log_{10} n_\mathrm{H})^m
\qquad [\mathrm{erg\ s^{-1}}],
```

at every temperature, with the edge rules of §6.2.2.

The cooling rate is
$`\Lambda_\mathrm{HD} = y_\mathrm{HD} n_\mathrm{H} L_\mathrm{HD} f_{\mathrm{esc,HD}}\, e^{-\tau_\mathrm{cont}} / \rho`$ [erg g⁻¹ s⁻¹], with the
escape fraction evaluated at the one-sided column $`N_\mathrm{HD}`$ of §6.1.2,
the column of its definition,

```math
f_{\mathrm{esc,HD}} = \left(1 + \frac{N_\mathrm{HD}}{N_\mathrm{c}}\right)^{-\alpha},
\qquad
\alpha = \sum_{k=0}^{5} a_k\, x^k,
\qquad
\log_{10}\frac{N_\mathrm{c}}{\mathrm{cm^{-2}}} = \sum_{k=0}^{5} b_k\, x^k,
\qquad
x = \log_{10}\frac{T}{\mathrm{K}},
```

with the coefficients of Table 6.3. F18 (App. B) fit their H₂ escape fraction
to an average of the line escape fractions
$`f_i = (1 - e^{-\tau_i})/\tau_i`$ of an LTE slab. The HD fit is such an
average over the lines $`i`$ of an LTE slab of HD, here weighted by their
optically thin emission per molecule $`L_i = x_\mathrm{u} A_i h\nu_i`$
[erg s⁻¹], with

```math
\tau_i = \frac{A_i \lambda_i^3}{8\pi}
\left(\frac{g_\mathrm{u}}{g_\mathrm{l}}\, x_\mathrm{l} - x_\mathrm{u}\right)
\frac{N_\mathrm{HD}}{\Delta v_\mathrm{D}},
\qquad
\Delta v_\mathrm{D} = \left(\frac{2 k_\mathrm{B} T}{m_\mathrm{HD}}\right)^{1/2},
```

where $`x_\mathrm{u}`$ and $`x_\mathrm{l}`$ are the LTE fractions of HD in the
upper and lower levels and $`g_\mathrm{u}`$, $`g_\mathrm{l}`$ their
statistical weights. The lines are the 5153 bound–bound transitions of the
ExoMol HD line list ADJSAAM (Amaral et al. 2019). With these definitions the
same procedure, applied to the H₂ line list of Roueff et al. (2019),
reproduces the H₂ fit of F18 (§6.1.3) over 100–8000 K: the average with
$`\tau_i`$ scaled by 1.001 to 0.036 dex rms, and a fit made by the same
procedure to 0.026 dex rms (at most 0.136 dex). The fit covers 10–10⁴ K;
outside it $`x`$ is held at 1 (below 10 K) or 4 (above 10⁴ K). Over this range
α = 0.28–1.07 > 0, so $`f_{\mathrm{esc,HD}} \le 1`$ for
$`N_\mathrm{HD} \ge 0`$; the code still takes $`\min(1, \cdot)`$. On
$`N_\mathrm{HD}`$ = 10¹³–10²⁶ cm⁻², where the line-by-line value exceeds
10⁻³, the fit deviates from it by at most 0.209 dex (at 473 K); the
two-parameter form fitted at each temperature alone deviates by up to
0.154 dex. Below $`f_{\mathrm{esc,HD}} \approx 10^{-3}`$ the fit is not the
optically thick asymptote: α exceeds 1 below 42 K (1.07 at 14 K), whereas a
line average of $`(1 - e^{-\tau_i})/\tau_i`$ falls no faster than
$`N_\mathrm{HD}^{-1}`$.

Table 6.3: coefficients of the HD escape fraction $`f_{\mathrm{esc,HD}}`$,
α and $`\log_{10}(N_\mathrm{c}/\mathrm{cm^{-2}})`$ as
polynomials in $`x = \log_{10}(T/\mathrm{K})`$, valid for 10–10⁴ K.

| $`k`$ | $`a_k`$ (α) | $`b_k`$ ($`\log_{10} N_\mathrm{c}`$) |
|---|---|---|
| 0 | −7.941082×10⁻¹ | 2.338395×10¹ |
| 1 | 4.802674 | −1.391849×10¹ |
| 2 | −4.572247 | 1.460409×10¹ |
| 3 | 2.009351 | −7.052348 |
| 4 | −4.215040×10⁻¹ | 1.681014 |
| 5 | 3.352144×10⁻² | −1.523898×10⁻¹ |

The line average uses LTE level populations, whereas $`L_\mathrm{HD}`$
stands for the optically thin rate at the actual density, which lies at or
below its LTE value $`\sum_i x_{\mathrm{u},i} A_i h\nu_i`$ where the levels are not
thermalized. The default
$`L_\mathrm{HD}`$ does not exceed the coded $`L_\mathrm{LTE}`$ (§6.1.4 above).
With `hd_cooling = lipovka2005` the coefficient is the fit of Lipovka et al.
(2005) extrapolated below 100 K (§6.2.2). It then exceeds the LTE value
below a temperature that depends on $`n_\mathrm{H}`$: about 5 K at
1 cm⁻³, 20 K at 10⁴ cm⁻³, 36 K at 10⁵ cm⁻³ and at
$`n_\mathrm{H} \ge 10^8`$ cm⁻³ (where $`L_\mathrm{HD}`$ is held at its
10⁸ cm⁻³ value), and up to 110 K at 10⁶–10^6.5 cm⁻³. The excess is
0.49 dex at 20 K and $`n_\mathrm{H} = 10^8`$ cm⁻³.
Inside its source range the fit also
exceeds the LTE value, by at most 0.032 dex, at about 410–880 K and
$`n_\mathrm{H} \ge 10^{6.8}`$ cm⁻³. For a two-level line $`u \rightarrow l`$ whose
upper level holds few molecules, statistical equilibrium with collisions at
density $`n_\mathrm{coll}`$ and photon escape (no external radiation) gives
the cooling at optical depth $`\tau`$ relative to its optically thin value at
the same density (derivation)

```math
\frac{\Lambda(\tau)}{\Lambda(0)} = \beta\, \frac{1 + r}{1 + \beta r},
\qquad
\beta = \frac{1 - e^{-\tau}}{\tau},
\qquad
r = \frac{n_\mathrm{cr}}{n_\mathrm{coll}},
\qquad
n_\mathrm{cr} = \frac{A_{ul}}{k_{ul}},
```

with $`k_{ul}`$ [cm³ s⁻¹] the collisional de-excitation rate coefficient. The
LTE weighting gives $`\beta`$, so it underestimates the escape by the factor
$`(1 + r)/(1 + \beta r)`$: 1 for $`n_\mathrm{coll} \gg n_\mathrm{cr}`$, at
most $`1/\beta`$ for $`n_\mathrm{coll} \ll n_\mathrm{cr}`$; a populated upper
level makes it smaller. For the HD
J = 1→0 line, $`A_{10}`$ = 5.4424×10⁻⁸ s⁻¹ (Amaral et al. 2019) and
$`k_{10}`$ = 2.2×10⁻¹¹ cm³ s⁻¹ for HD–H₂ collisions at 50 K (Flower 1999, as
compiled in LAMDA, Schöier et al. 2005) give $`n_\mathrm{cr}`$ =
2.5×10³ cm⁻³. $`k_{10}`$ rises to 3.9×10⁻¹¹ cm³ s⁻¹ at 200 K; below 50 K, the
lowest temperature of the table, the 50 K value is used.

For $`\beta`$ = 0.9 and 0.5 the factor is 1.009 and 1.05 at
$`n_\mathrm{coll} = 10\, n_\mathrm{cr}`$. Since the escaping emission cannot exceed its
optically thin value, the underestimate is at most a factor
$`1/f_{\mathrm{esc,HD}}`$ at any density: 0.046 dex where
$`f_{\mathrm{esc,HD}} \ge 0.9`$. This bounds the weighting only, not the error of the
fits of $`f_{\mathrm{esc,HD}}`$ and $`L_\mathrm{HD}`$.

The Ly α cooling by electron collisions with H is

```math
\Lambda_\mathrm{Ly\alpha} = \frac{7.50\times10^{-19}}{1 + T_5^{1/2}}\,
e^{-118348\,\mathrm{K}/T}\, \frac{y_\mathrm{e}\, y_\mathrm{H}\, n_\mathrm{H}^2}{\rho}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}]
\qquad \text{(Cen 1992; Glover 2015b, §4.2.1)},
```

with the coefficient $`7.50\times10^{-19}`$ in erg cm³ s⁻¹; it is a
modification of the rate of Black (1981).

### 6.1.5 CO, OH and H₂O

The cooling coefficient $`L_\mathrm{M}`$ [erg cm³ s⁻¹] of molecule M per
collision partner has the four-parameter form of Neufeld & Kaufman (1993),

```math
\frac{1}{L_\mathrm{M}} = \frac{1}{L_0} + \frac{n_\mathrm{c}}{\mathcal{L}_\mathrm{LTE}}
+ \frac{1}{L_0}\left(\frac{n_\mathrm{c}}{n_{1/2}}\right)^{\alpha}
\left(1 - \frac{n_{1/2} L_0}{\mathcal{L}_\mathrm{LTE}}\right)
\qquad \text{(O10, App. B)},
```

with $`L_0(T)`$ and $`\mathcal{L}_\mathrm{LTE}`$, $`n_{1/2}`$, $`\alpha`$ functions of
$`T`$ and of

```math
\tilde N = \frac{N_\mathrm{M}}{v_{\mathrm{D,M}}}
\quad [\mathrm{cm^{-2}\,(km\,s^{-1})^{-1}}].
```

O10 (§2.2.1) define the column of their CO and OH tables as the integral from
a point outward over the range where the velocity differs by less than the
line width: the one-sided column $`N_\mathrm{M}`$ of §6.1.2. The H₂O coefficients are
evaluated at the same $`\tilde N`$. The parameters are tabulated:

- CO: O10, Table 2 (10–2000 K, $`\log_{10}\tilde N`$ = 14–19);
- OH: O10, Table 3 (30–600 K, $`\log_{10}\tilde N`$ = 10–18);
- H₂O: Neufeld & Kaufman (1993) above 100 K and Neufeld, Lepp & Melnick
  (1995) below 100 K, as in O10 (§2.2.1). Below 100 K the ortho and para
  coefficients are evaluated at $`0.75\tilde N`$ and $`0.25\tilde N`$ and
  combined as $`L = 1.148\,(0.75 L_\mathrm{o} + 0.25 L_\mathrm{p})`$.

The formula is evaluated with
$`n_\mathrm{c} = (1 - y_\mathrm{H_2})\, n_\mathrm{H}`$ [cm⁻³], the number
density of H atoms and H₂ molecules where all hydrogen is in these two forms.
The cooling rate is
$`\Lambda_\mathrm{M} = y_\mathrm{M}\, n_\mathrm{H}\, n_\mathrm{c}\, L_\mathrm{M}\, e^{-\tau_\mathrm{cont}} / \rho`$ [erg g⁻¹ s⁻¹].

### 6.1.6 Fine-structure lines of C II, C I and O I

The level populations and the escape probabilities $`\beta_{ij}`$ (the
$`\beta_{ij}`$ equation of §6.1.1) are solved together. The line optical depth is

```math
\tau_{ij} = \frac{A_{ij}}{8\pi}\left(\frac{c}{\nu_{ij}}\right)^3
\frac{N_X\left(f_j\, g_i/g_j - f_i\right)}{v_{\mathrm{D},X}}
\qquad \text{(O00, eq. 13 with } \eta_T = 1\text{ and } l_\mathrm{sh}/2 = L_{\mathrm{sh},X}\text{)},
```

where $`f_i`$ is the fraction of species $`X`$ in level $`i`$, $`N_X`$ the
one-sided column of §6.1.2, and the multiplicity factor $`\eta_T`$ of O00 is
1. Where $`L_{\mathrm{sh},X}`$ is
velocity-limited, this is the Sobolev optical depth
$`(A_{ij}/8\pi)(c/\nu_{ij})^3\, y_X n_\mathrm{H} (f_j g_i/g_j - f_i)/(dv/dr)`$.
The radiative rates include the stimulated emission and
absorption by the cosmic microwave background (CMB): with
$`Q_{ij} = 1/(e^{\Delta E_{ij}/k_\mathrm{B}T_\mathrm{rad}} - 1)`$,
the downward rate is $`A_{ij}\beta_{ij}(1 + Q_{ij}) + C_{ij}`$ and the upward
rate $`(g_i/g_j) A_{ij}\beta_{ij} Q_{ij} + C_{ji}`$. Each line contributes
$`\Delta E_{ij} A_{ij} f_i \beta_{ij} (1 - Q_{ij}/S_{ij})`$ per atom, where
$`S_{ij} = [g_i f_j/(g_j f_i) - 1]^{-1}`$ is the source function in units of
the occupation number. The cooling rate is
$`\Lambda_X = y_X n_\mathrm{H} \sum \Delta E_{ij} A_{ij} f_i \beta_{ij} (1 - Q_{ij}/S_{ij}) / \rho`$ [erg g⁻¹ s⁻¹]. Table 6.4 gives the atomic data.

Table 6.4: fine-structure systems of C II, C I and O I. g is the statistical
weight of each level from the ground level up, ΔE/k_B [K] the level spacing,
A [s⁻¹] the Einstein coefficient and γ [cm³ s⁻¹] the collisional
de-excitation coefficient, with $`T_2 \equiv T/100`$ K and
$`T_4 \equiv T/10^4`$ K. Three entries in a cell are the transitions 1→0, 2→0
and 2→1. "Abrahamsson et al. (2007)" marks the H rates taken from their fits.
The upward rates follow from detailed balance,
$`C_{ji} = (g_i/g_j)\, C_{ij}\, e^{-\Delta E_{ij}/k_\mathrm{B}T}`$.

| System | Levels (g) | ΔE/k_B | A | γ (e⁻) | γ (H) | γ (H₂) |
|---|---|---|---|---|---|---|
| C II fine structure | 2, 4 | 92 | 2.4×10⁻⁶ | 2.8×10⁻⁷ T₂^{−1/2} | 8.0×10⁻¹⁰ T₂^{0.07} | 0.5 γ(H) |
| C II metastable (T > 200 K) | 6, 12 | 6.2×10⁴ | 3.6 | 2.3×10⁻⁸ T₄^{−1/2} | — | — |
| C I | 1, 3, 5 | 24, 63, 39 | 7.9×10⁻⁸, 2.0×10⁻¹⁴, 2.7×10⁻⁷ | 3.0, 5.0, 15×10⁻⁹ | Abrahamsson et al. (2007) | 0.05, 0.5, 0.5 γ(H) |
| O I (T > 15 K) | 5, 3, 1 | 230, 328, 98 | 9.0×10⁻⁵, 1.0×10⁻¹⁰, 1.7×10⁻⁵ | 1.4, 1.4, 0.5×10⁻⁸ | Abrahamsson et al. (2007) | 0.5, 0.5, 0.05 γ(H) |

The level data and the electron and H rates other than those of
Abrahamsson et al. are those of Hollenbach & McKee (1989), as cited by O00
(§2.2.1). The H rates of C I and O I are the fits of Abrahamsson, Krems &
Dalgarno (2007), as adopted by Nakauchi, Omukai & Schneider (2018, §2.1),
multiplied by $`e^{-(4\,\mathrm{K}/T)^8}`$ (C I, 0→2) and
$`e^{-(10\,\mathrm{K}/T)^8}`$ (O I, 1→2).

### 6.1.7 Continuum

The gas and dust continuum cooling rates are

```math
\Lambda_\mathrm{gas} = 4\sigma_\mathrm{SB}\left(T^4 - T_\mathrm{rad}^4\right)\kappa_\mathrm{gas}\beta_\mathrm{cont},
\qquad
\Lambda_\mathrm{gr} = 4\sigma_\mathrm{SB}\left(T_\mathrm{gr}^4 - T_\mathrm{rad}^4\right) Z\,\kappa_\mathrm{gr}\beta_\mathrm{cont}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}]
\qquad \text{(O00, eqs. 20, 22)},
```

and $`\Lambda_\mathrm{cont} = \Lambda_\mathrm{gas} + \Lambda_\mathrm{gr}`$.
$`\kappa_\mathrm{gas}(T, \rho)`$ is a tabulated mean opacity of
metal-free gas: a Planck mean at LTE composition up to 7000 K and a Rosseland
mean from 8000 K (§6.2.5).

**Gas emission at the cell's abundances** (`ChemParams::cont_emission =
ContEmission::abundances`, and with the depth below `abundances_tau`, the default
of the models without grains; `cnt_thin_abund` and `cnt_cool_abund` in
`cooling/cooling.h`). `ContEmission::lte_table` (the default
of the grain models) is the form above. The option replaces
$`\Lambda_\mathrm{gas}`$ by the optically thin emission of six processes at the
cell's abundances (Matsukoba et al. 2019, hereafter M19, Appendix A.1, eqs.
A1–A4, Tables A1–A2). The sum uses all six processes. The polynomial applies
to the three fitted rows of Table 6.5.

```math
\Lambda_\mathrm{thin} = \frac{4\pi}{\rho}\sum_i f_i(T)\, n(\mathrm{A}_i)\, n(\mathrm{B}_i),
\qquad
\log_{10} f_i = \sum_{k=0}^{4} a_{i,k} \left(\log_{10} T\right)^k
\quad [f_i] = \mathrm{erg\ cm^3\ s^{-1}\ sr^{-1}}
\qquad \text{(M19, eqs. A3–A4)}.
```

Table 6.5: densities and coefficients $`a_{i,k}`$ of the six emission processes
(M19, Tables A1–A2). "Absorption integral": $`f_i`$ follows from the absorption
coefficient, below, and M19's coefficients are not used.

| process | $`n(\mathrm{A}) n(\mathrm{B})`$ | $`a_0`$ | $`a_1`$ | $`a_2`$ | $`a_3`$ | $`a_4`$ |
|---|---|---|---|---|---|---|
| H free–bound (H⁺ + e → H + γ) | $`n_{\mathrm{H^+}} n_e`$ | −22.410 | −0.51833 | 2.3058×10⁻³ | 0 | 0 |
| H⁻ free–bound (H + e → H⁻ + γ) | $`n_\mathrm{H} n_e`$ | −31.211 | 1.1678 | −3.0473×10⁻² | 0 | 0 |
| H⁻ free–free | $`n_\mathrm{H} n_e`$ | absorption integral | — | — | — | — |
| H free–free | $`n_{\mathrm{H^+}} n_e`$ | −28.030 | 0.54235 | −5.3291×10⁻³ | 0 | 0 |
| H₂–H₂ CIE | $`n_{\mathrm{H_2}}^2`$ | absorption integral | — | — | — | — |
| H₂–He CIE | $`n_{\mathrm{H_2}} n_\mathrm{He}`$ | absorption integral | — | — | — | — |

For H⁻ free–free and the two collision-induced processes ARCHE integrates the
absorption coefficient $`\alpha_{i,\nu}`$ per pair [cm⁵] of the opacity below
(Table 6.6): $`k_{\rm B}T k_\lambda`$ with John (1988), eq. 6, Tables 3a and 3b
($`k_\lambda`$ per H atom and unit electron pressure), and the HITRAN CIA
coefficients. These processes emit and absorb by the same transitions between
states assumed in thermal equilibrium at $`T`$ (velocities, H₂ levels), so Kirchhoff's
law holds for each pair at any abundances. With $`B_\nu`$ the Planck function,

```math
f_i(T) = \int \alpha_{i,\nu} B_\nu(T)\,d\nu
= \frac{\sigma_{\rm SB}T^4}{\pi}\langle \alpha_i\rangle_{\rm P}.
```

The means are the same tabulated functions as for absorption below. Thus the
thin emission of each pair equals $`4\sigma_{\rm SB}T^4\kappa_{\mathrm{P},i}`$
at the cell's abundances.

The coefficients of John (1988) and of the CIA tables already include stimulated
emission. M19 eqs. A2 and A5 apply $`1-e^{-x}`$ to a cross section without it;
with a net coefficient the factor enters twice and the emission is too low. For H⁻
free–free this reproduces M19's fit. For the CIE it is an inference: M19's fits lie
below the Planck means of the tables of their source, Borysow et al. (1997), by a
factor that grows with T, and a second factor $`1-e^{-x}`$ removes the trend.

John's fit holds for $`\theta = 5040\,\mathrm{K}/T = 0.5`$–3.6 (1400–10 080 K).
Outside, emission and absorption use the same continuation (ARCHE choices;
`hm_ff_theta_powers`). Below 1400 K it is the 1400 K coefficient times a power of θ,

```math
k_\lambda(T) = k_\lambda(1400\,\mathrm{K})\left(\frac{\theta}{3.6}\right)^{1/2}.
```

This is the scaling for a constant e–H cross section, the low-energy limit of s-wave
scattering: at $`h\nu \ll k_{\rm B}T`$ the emissivity goes as
$`n_\mathrm{H} n_e\langle v^3\rangle \propto T^{3/2}`$ and $`B_\nu \propto T\nu^2`$, so the net
absorption coefficient goes as $`T^{1/2}\lambda^2`$ and, per unit electron pressure, as
$`T^{-1/2}`$. Its use at $`h\nu \gtrsim k_{\rm B}T`$ is an approximation. The polynomial itself
cannot be continued there: its terms alternate in sign and it grows as $`\theta^{3.5}`$.
Above 10 080 K the polynomial is evaluated at the actual θ, where it stays positive;
M19's fit follows the same continuation up to 2×10⁴ K.

The CIA data cover 200–2992 K (H₂–H₂) and 200–9463 K (H₂–He). Outside, emission and
absorption both use the spectrum of the nearest temperature of the data (an ARCHE
choice). Above 2992 K the H₂–H₂ coefficient therefore misses the rise with temperature
that Borysow et al. (2001) calculate up to 7000 K. Under `abundances_tau`, where this
process dominates thick gas, the error of $`\langle\alpha_i\rangle_{\rm P}`$ cancels
between the emission and $`\kappa_\mathrm{P}`$ of the depth, and that of
$`\kappa_\mathrm{R}`$ remains; under `abundances` the depth is the table's and nothing cancels.

For the three fitted rows M19 obtain $`f_i`$ by integrating the emissivities (their eqs. A1–A2) over
10⁻³–10² eV and fit them for 500 K < T < 2×10⁴ K
to within a few percent; the cross-sections are those of Rybicki & Lightman
(1979; H free–bound) and John (1988; H free–free, H⁻ free–bound).
Outside the fitted range ARCHE continues
$`\log_{10} f_i`$ linearly in $`\log_{10} T`$ with the fit's slope at the
nearer edge, so that $`f_i`$ and its derivative are continuous. With
$`\kappa_\mathrm{eff} = \Lambda_\mathrm{thin}/(4\sigma_\mathrm{SB}T^4)`$, the
Planck mean absorption coefficient that gives this emission by Kirchhoff's law at
the gas temperature,

```math
\Lambda_\mathrm{gas} = 4\sigma_\mathrm{SB}\left(T^4 - T_\mathrm{rad}^4\right)\kappa_\mathrm{eff}\,\beta_\mathrm{cont}
= \Lambda_\mathrm{thin}\left(1 - T_\mathrm{rad}^4/T^4\right)\beta_\mathrm{cont}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}].
```

Approximations of the option: the CMB absorption uses $`\kappa_\mathrm{eff}`$ at
the gas temperature (as the LTE form uses $`\kappa_\mathrm{gas}(T)`$);
$`\tau_\mathrm{cont}`$ and $`\beta_\mathrm{cont}`$ remain those of the table's
$`\kappa_\mathrm{gas}`$ (§6.1.2), as do the continuum attenuation of the lines
and the photon factor $`1 - e^{-\tau_\mathrm{cont}}`$ of the reverse rates
(Chapter 3), so only the thin emission changes. The H free–bound fit includes
recombination to the ground state, whose photons case B (reaction 2 of
Chapter 3) assumes absorbed on the spot. He, D and Li continua are not
included. For molecular gas (y(H₂) = 0.5, y(He) = 0.082 per H nucleus) at
1000–2000 K and n_H = 10¹⁴–10¹⁸ cm⁻³, $`\kappa_\mathrm{eff}`$ is 1.01–1.19
times the table's $`\kappa_\mathrm{gas}`$ where T ≤ 1800 K or n_H ≥ 10¹⁵ cm⁻³. In the
remaining corner it rises to 1.58 (2000 K, 10¹⁴ cm⁻³) because the table's LTE gas is
partly dissociated.
Below n_H = 10¹³ cm⁻³ the chemistry heat charges 13.6 eV per ionization and
returns nothing on net recombination (§6.2.6), so it already removes the binding
energy that the H free–bound photons carry. There the H free–bound term is
replaced by the kinetic energy of the recombining electrons alone, the case-B
recombination cooling of Hui & Gnedin (1997, App. A; fit to Ferland et al. 1992, 2 % from 1 K to 10⁹ K),

```math
\Lambda_\mathrm{rec} = 3.435\times10^{-30}\,T\,\lambda^{1.970}
\left[1 + (\lambda/2.250)^{0.376}\right]^{-3.720}\ \mathrm{erg\ cm^3\ s^{-1}},
\qquad \lambda = 2 \times 157807\ \mathrm{K}/T,
```

times $`n_{\mathrm{H^+}} n_e/\rho`$. At and above 10¹³ cm⁻³ the chemistry heat counts
net ionizations and the full M19 term is used. A known limitation of `abundances`: β_cont and τ_cont keep the
table's $`\kappa_\mathrm{gas}`$ while the emission uses the abundances (`abundances_tau`, below, removes it). M19
do the same (their eqs. 13–14 with opacities at the equilibrium fractions, App.
A2); where the gas is far from the table's LTE composition the escape factor
does not belong to the emitting opacity.

**Emission and depth at the cell's abundances: the default of the models without
grains** (`ContEmission::abundances_tau`, and `model_default` there;
`gas_mean_opacity` in `cooling/gas_opacity.h`, `lines_at` in `solve/integrator.h`,
`prim_photon_tau` in `models/rate_kernel.h`). The emission is that of `abundances`.
The depth comes from the Planck and Rosseland means of M19 (Appendix A.2, eqs.
A5–A8, processes 1–9 of their Table A1) evaluated at the cell's abundances of H, H⁺,
e, H⁻, H₂ and He:

```math
\kappa_\mathrm{P} = \frac{\int \kappa_\nu^\mathrm{abs} B_\nu\,d\nu}{\int B_\nu\,d\nu},
\qquad
\frac{1}{\kappa_\mathrm{R}} = \frac{\int \left(\kappa_\nu^\mathrm{abs} + \kappa_\nu^\mathrm{sca}\right)^{-1} \partial_T B_\nu\,d\nu}{\int \partial_T B_\nu\,d\nu},
\qquad
\tau_\mathrm{cont} = \sqrt{\kappa_\mathrm{P}\kappa_\mathrm{R}}\;\rho L ,
```

with $`\kappa_\mathrm{P}`$ and $`\kappa_\mathrm{R}`$ in cm² g⁻¹, $`\rho L`$ the column mass of §6.1.2 (`ChemShielding::cnt_column`; the
collapse applications use $`\rho\lambda_\mathrm{J}/2`$) and $`\kappa_\nu`$ per gram of
gas. M19 tabulate these means at Saha fractions (their Tables A3–A4) and use them so;
here they are evaluated at the actual abundances, so that the H⁻ bound-free
absorption is that of the actual n(H⁻) and the depth is not 0 below
$`\log_{10} R = -5`$. $`\tau = (\tau_\mathrm{P}\tau_\mathrm{R})^{1/2}`$ is the
effective depth of M19 §2.2 and Sadanari et al. (2021, §2.2,
there with M19's tables). It sets $`\beta_\mathrm{cont}`$ (by `cont_escape`,
smooth by default) and the continuum attenuation $`e^{-\tau}`$ of the H₂ and HD
lines. `ChemFullRates::k_gas` returns $`(\kappa_\mathrm{P}\kappa_\mathrm{R})^{1/2}`$
at the end state of the call and `tau_cnt` the depth used, $`w\,k_\mathrm{gas}\rho L`$
with the weight $`w`$ of the thin band below ($`w = 0`$ where
$`\tau_A \le 10^{-5}`$, $`w = 1`$ where $`\tau_A \ge 10^{-4}`$).
In the thick limit $`\Lambda_\mathrm{thin}\beta_\mathrm{cont} \to
10\,\Lambda_\mathrm{thin}/(\kappa_\mathrm{P}\kappa_\mathrm{R}\rho^2L^2)`$, i.e.
$`40\sigma_\mathrm{SB}T^4/(\kappa_\mathrm{R}\rho^2L^2)`$ at LTE abundances: the
diffusion form with the Rosseland mean.

Table 6.6: absorbers and cross sections of the opacity.

| process (M19 Table A1) | absorber | cross section (as coded) |
|---|---|---|
| 1 H bound-free | n(H), ground level | $`2.815\times10^{29}\,\nu^{-3}`$ cm² above 13.598 eV (Rybicki & Lightman 1979, eq. 10.56, $`g_\mathrm{bf}=1`$) |
| 2 H⁻ bound-free | n(H⁻) | John (1988) eq. 4, λ₀ = 1.6419 µm |
| 3 H⁻ free-free | n(H) n(e) | John (1988) eq. 6, Tables 3a/3b (stimulated emission included) |
| 4 H free-free | n(H⁺) n(e) | $`3.692\times10^{8}(1-e^{-x})T^{-1/2}\nu^{-3}`$ cm⁵ (Rybicki & Lightman 1979, eq. 5.18b, $`g_\mathrm{ff}=1`$) |
| 5, 6 H₂–H₂, H₂–He CIA | n(H₂)², n(H₂) n(He) | HITRAN CIA (Karman et al. 2019; Abel et al. 2011, 2012; stimulated emission included), tabulated by `tools/python/gen_gas_opacity_cia.py` |
| 7, 8 H, H₂ Rayleigh | n(H), n(H₂) | Kurucz (1970); Dalgarno & Williams (1962); λ ≥ 1300 Å |
| 9 Thomson | n(e) | σ_T |

The absorption of processes 1–6 is net of stimulated emission: the factor
$`1 - e^{-x}`$, $`x = h\nu/kT`$ (M19 eq. A5), multiplies the cross sections of 1 and 2,
is written out in 4 and is already part of the coefficients of 3, 5 and 6, which are not
multiplied by it again. Processes 7–9 enter the Rosseland mean only. The frequency integrals are a
64-node trapezoid in $`\ln x`$ over $`10^{-2} \le x \le 10^{2}`$ (M19's range;
within 0.017 dex of 4000 nodes at LTE abundances), the Planck term of the H
bound-free edge in closed form ($`\sigma_0 x_0^3 e^{-x_0}/(\pi^4/15)`$) and its
Rosseland term averaged over the node cell that the edge crosses, so that both means
are continuous in T (≤ 3×10⁻³ dex per 10⁻⁴ dex in T at 300–5×10⁴ K). ARCHE
choices outside the data: John's free-free fit (0.1823–∞ µm, θ = 5040 K/T = 0.5–3.6)
is continued as λ³ below 0.1823 µm and outside its range of θ as in §6.1.7, and its two tables
are blended linearly over 0.3445–0.3845 µm; the CIA spectra are clamped to the data's
temperatures (H₂–H₂ 200–2992 K, H₂–He 200–9463 K) at the actual wavenumbers, go as
ν̃² below 20 cm⁻¹ and vanish above the data (10 000 and 20 000 cm⁻¹). The excited
levels of H (Balmer, Paschen, … continua) are not included: the Planck mean of
process 1 equals M19's H free-bound emission fit by Kirchhoff's law within 1 % at
2000–20 000 K, so that fit, and M19's tables, count the ground level only.
With LTE level populations the excited levels would raise $`\kappa_\mathrm{R}`$ by up
to 1.3 dex near 10⁴ K and ρ = 10⁻⁸ g cm⁻³.

*Tables and the thin band* (`gas_planck_means`, `gas_rosseland_bound`). Each term of
$`\kappa_\mathrm{P}`$ and $`\kappa_\mathrm{P,em}`$ is a product of number
densities times a function of T alone; these functions are tabulated in
$`\log_{10}T`$ (0.002 dex, 1–10⁸ K, linear in their logarithm; outside, the 64-node
sums), and the tables reproduce $`\kappa_\mathrm{P}`$ and $`\kappa_\mathrm{P,em}`$ of
the direct evaluation within 2×10⁻³ (single terms within 2×10⁻³ too, except the
H₂ CIA terms above 9×10⁵ K: H₂–H₂ up to 3.6×10⁻³ below 10⁶ K, and both further off
above, where they drop to 0 inside a table cell). The Planck
functions are converged integrals: process 2 (and its emission) from the edge
$`x_0 = hc/(\lambda_0 kT)`$ with Gauss–Legendre panels (within 2×10⁻⁹ of an
independent integral), the others on 1024 nodes at 10 K–5×10⁵ K (64 nodes below 10 K
and above 10⁶ K, blended in ln T between 5×10⁵ and 10⁶ K). On the 64 nodes the H⁻ bound-free
Planck term is off from that integral by up to 0.018 dex above 1000 K, 0.12 dex at
450–1000 K, 0.35 dex at 300–450 K, 0.9 dex at 200–300 K and 3.5 dex at 100–200 K,
because the edge lies far out on the nodes; $`\kappa_\mathrm{R}`$ keeps the 64 nodes
(within 0.019 dex of 4096 nodes). The depth uses the bound
$`\tau_A = (\kappa_\mathrm{P}\kappa_A)^{1/2}\rho L \ge \tau_\mathrm{cont}`$, with
$`\kappa_A`$ the arithmetic mean of the Rosseland integrand with the Rosseland weights
(the harmonic mean is not larger) times 1.25 for the table error. Where
$`\tau_A \le 10^{-5}`$, $`\tau_\mathrm{cont} = 0`$ and $`\kappa_\mathrm{R}`$ is not
evaluated; where $`\tau_A \ge 10^{-4}`$, $`\tau_\mathrm{cont}`$ is the depth above;
between, the depth times $`u^2(3 - 2u)`$, $`u = \ln(\tau_A/10^{-5})/\ln 10`$, so that
$`\tau_\mathrm{cont}`$ is continuous in T and y. The depth dropped is
below 10⁻⁴.

The photon factor of the photo reverses (Chapter 3, reaction coefficient
$`k_\mathrm{f}K(1 - e^{-\tau})`$, `field_dilution`) takes the local field
$`J_\nu = (1 - e^{-\tau_\mathrm{P}})\,S_\nu`$ with a grey source function
$`S = B\,\kappa_\mathrm{P,em}/\kappa_\mathrm{P}`$, on the column $`\rho L`$ above:

```math
1 - e^{-\tau_\mathrm{ph}} = \min\!\left[1,\ \left(1 - e^{-\kappa_\mathrm{P}\rho L}\right)\frac{\kappa_\mathrm{P,em}}{\kappa_\mathrm{P}}\right],
```

$`\kappa_\mathrm{P,em}`$ the Planck mean of the emission at the abundances by
Kirchhoff's law from the same cross sections, i.e. $`\kappa_\mathrm{P}`$ with n(H⁻)
replaced by $`n(\mathrm{H})n(e)K_{\mathrm{H^-}}(T)`$ and n(H) in process 1 by
$`n(\mathrm{H^+})n(e)K_\mathrm{H}(T)`$ (Saha factors of M19 eq. A9: $`z_\mathrm{H^-} =
z_\mathrm{H^+} = 1`$, $`z_\mathrm{H} = z_e = 2`$, χ = 0.7551 and 13.598 eV). At LTE
abundances $`\kappa_\mathrm{P,em} = \kappa_\mathrm{P}`$ (within 5×10⁻³) and the factor
is $`1 - e^{-\tau_\mathrm{P}}`$; in thin gas it is
$`\kappa_\mathrm{P,em}\rho L`$, the photons the gas emits, whatever
the absorbers' abundances. The cap keeps $`J \le B`$. With
$`1 - e^{-\tau_\mathrm{cont}}`$ itself, H⁻ above its Saha value would raise the field with
its absorption alone. Limitation: one source function for every photo reverse, not
the departure of each reaction at its own threshold.

Checks (`tests/gas_mean_opacity.cc`): [a] per process, the Planck mean against M19's
emission fits by Kirchhoff's law: H⁻ bound-free within 3.5 % (1000–20 000 K), H
free-free within 1 %, H bound-free within 1 %, H₂–H₂ within 4 % (1000–2000 K), H₂–He
within 30 % (the emission does not use M19's CIE fits). The H⁻ free-free mean is 1.59–1.63
times M19's fit at 1500–20 000 K, because the fit applies the stimulated-emission factor
twice; the ratio is π²/6 = 1.645 for a ν⁻² coefficient.
[b] At LTE abundances (M19's Saha relations, z_H₂ a level sum)
M19 Tables A3–A4 at log T = 2.7–4.2 and log ρ = −16 … −6 are reproduced
within 0.06 dex in $`\kappa_\mathrm{P}`$ and 0.05 dex in $`\kappa_\mathrm{R}`$ at
log T ≥ 3.5; below, $`\kappa_\mathrm{R}`$ is up to 0.44 dex higher (CIA windows at ρ
= 10⁻¹⁶–10⁻¹², where the gas is thin). [c] At ARCHE's own LTE
abundances (`equichem`) $`\kappa_\mathrm{P}`$ reproduces the LTE table (§6.2.5) within
15 % at 86 % of its nodes at 1000–4500 K, and at every node at 3500–4500 K for
log R = −3 … 1 and at 1000–1500 K for log R ≥ −4.5. Outside: the H₂ dissociation
band (ratio 0.33–1.94 at 1500–3250 K, where $`\kappa_\mathrm{P}`$ changes by up to
30 times the relative change
of T and the two LTE compositions place the transition differently), the onset of
process 1 at 4000–4500 K and log R ≤ −3.5 (up to 1.77), and 3250–3750 K at
log R ≥ 2.5 (up to 1.24; H₂–H₂ CIA above the HITRAN temperatures). Above 4500 K the
table lies between the sum without process 1 (0.15–1 times the table at 4750–7000 K
and log R ≤ −3) and with it (1–5.6 times). Its values (Lenzuni, Chernoff & Salpeter
1991, LCS91; §6.2.5) fit a mean without the Lyman continuum but with the bound-free
terms of H from n ≥ 2; the difference at the onset of process 1 at 4000–4500 K has the
same cause. The test adds these terms for n = 2–5 to the sum without process 1, with
Kramers cross sections σ_n(ν_n) = σ₀ n (g_bf = 1) and LTE level populations, at the
composition of the table (X = 0.72; the comparison above is at X = 0.75). It requires
agreement within 12 % at the 195 nodes of 4000–7000 K and log R = −5 … 2, and within
25 % at the 52 nodes of log R ≥ 2.5. There the table is up to 1.24 times the sum (7000 K, log R = 4), and the
cause is not identified: the terms from n ≥ 2 are below 1 % of the sum, so neither
their Gaunt factors nor the cut at n = 5 explain it. The table includes absorption by
H₂⁺, H₂⁻ and He⁻ (LCS91 Table 7), which $`\kappa_\mathrm{P}`$ does not.
The model itself uses only the ground level. The Planck mean of n = 2–5 is 0.19 times
that of the ground level at every T (the sum of n⁻³).

`tests/cont_emission_kirchhoff.cc` checks that the emission of H⁻ free–free and of the
two CIE processes equals $`4\sigma_\mathrm{SB}T^4\kappa_\mathrm{P}`$ of the same pair at
10–5×10⁵ K, that a second factor $`1-e^{-x}`$ reproduces M19's H⁻ free–free fit within 5 %
at 1400–20 000 K, and that at 10–1400 K the H⁻ free–free emission is within 15 % of the
low-energy limit with the e–H scattering lengths of Schwartz (1961, Fig. 4).

The dust temperature
$`T_\mathrm{gr}`$ solves the energy balance of the grains,

```math
\kappa_\mathrm{gr}\left[T_\mathrm{gr}^4\beta_\mathrm{cont}
 - T^4\left(1 - e^{-\tau_\mathrm{cont}}\right) - T_\mathrm{rad}^4 e^{-\tau_\mathrm{cont}}\right]
 = \frac{H_\mathrm{gr}}{4\sigma_\mathrm{SB}},
```

```math
H_\mathrm{gr} = 1.11\times10^{-5}\, n_\mathrm{H}\, \frac{f_\mathrm{gr}}{\rho_\mathrm{gr}}
\left(\frac{T}{10^3\,\mathrm{K}}\right)^{1/2}\left[1 - 0.8\,e^{-75\,\mathrm{K}/T}\right]\left(T - T_\mathrm{gr}\right)
\qquad [\mathrm{erg\ g^{-1}\ s^{-1}}],
```

the gas–grain energy transfer of Hollenbach & McKee (1979) in the form of
O00 (eq. 19, p. 811). $`f_\mathrm{gr}/\rho_\mathrm{gr}`$ [cm³ g⁻¹] is the
grain volume per unit gas mass at $`Z_\odot`$ and $`\kappa_\mathrm{gr}`$ the
Planck mean opacity of the dust at $`Z_\odot`$ (Chapter 5, §5.1.1). Both scale with $`Z`$,
which cancels from these two prefactors (as does the factor
$`(1 + 4y_\mathrm{He})\,m_\mathrm{p}/m_\mathrm{H}`$ that converts them to a gram of the
cell's gas with `ChemParams::mass_per_h = Composition`; it multiplies
$`Z\,\kappa_\mathrm{gr}`$ in $`\Lambda_\mathrm{gr}`$ and $`\tau_\mathrm{cont}`$ and
$`Z\,H_\mathrm{gr}`$ in the collisional form of $`\Lambda_\mathrm{gr}`$ below,
docs/parameters.md, Mass per H nucleus); $`T_\mathrm{gr}`$ still depends on $`Z`$
through $`\tau_\mathrm{cont}`$. The coefficient 1.11×10⁻⁵ has the unit
erg s⁻¹ K⁻¹ (the code holds $`1.11\times10^{-5}/(4\sigma_\mathrm{SB})`$ = 4.9×10⁻²).
O00 prints 1.1×10⁵; the units give 10⁻⁵. Hollenbach & McKee (1979, eq. 3.25,
p. 568) write the exchange as $`n_\mathrm{H} n_\mathrm{gr}\sigma_\mathrm{gr} v_\mathrm{p} f\,(2kT - 2kT_\mathrm{gr})`$,
$`v_\mathrm{p} = (8kT/\pi m_\mathrm{p})^{1/2}`$. With the grain area per grain
volume of the O00 size distribution (eq. 18), 8.11×10⁴ cm⁻¹, and
$`v_\mathrm{p}`$(10³ K) = 4.58×10⁵ cm s⁻¹, the coefficient corresponds to
$`f`$ = 1.08 at $`T \to 0`$. The gas mixture enters only through $`f`$, the
accommodation averaged over H, H₂ and He: Burke & Hollenbach (1983, eq. 9,
p. 230) evaluate it for $`n_\mathrm{He} = 0.1\,n_\mathrm{H}`$ with the
hydrogen all atomic or all molecular, and Hollenbach & McKee (1979, p. 568)
give $`f`$ = 1 (atomic) and 0.37 (molecular) below 100 K, 0.16 and 0.11 above
1000 K. The bracket $`[1 - 0.8\,e^{-75\,\mathrm{K}/T}]`$ (1 at low $`T`$, 0.26
at 10³ K) is closer to the atomic values. Neither source gives $`f`$ per
species, so the coefficient keeps that mixture with either
`ChemParams::mass_per_h`: it follows neither $`y_\mathrm{He}`$ nor the H₂
fraction of the cell.

This balance is that of `METAL_GRAIN_BALANCE=tgas_field`
(`ChemParams::grain_balance = TgasField`).
The default `emitter_field` takes the absorbed field from what emits in the
model, the gas and the grains, diluted by the escape fraction,

```math
\kappa_\mathrm{gr}\left[T_\mathrm{gr}^4 - S^4\left(1 - \beta_\mathrm{cont}\right)
 - T_\mathrm{rad}^4\beta_\mathrm{cont}\right] = \frac{H_\mathrm{gr}}{4\sigma_\mathrm{SB}},
\qquad
S^4 = \frac{\kappa_\mathrm{gas}T^4 + Z\kappa_\mathrm{gr}T_\mathrm{gr}^4}{\kappa_\mathrm{gas} + Z\kappa_\mathrm{gr}}.
```

<!-- omukai2005 disabled:
and `omukai2005` keeps the CMB term $`T_\mathrm{rad}^4 e^{-\tau_\mathrm{cont}}`$
alone.
-->

The grain cooling $`\Lambda_\mathrm{gr}`$ is the same for both
([parameters.md](../parameters.md#grain-energy-balance-metal_grain_balance)).

The grain temperature is limited to
$`T_\mathrm{gr} \le \max(T, T_\mathrm{rad})`$. For $`T \ge T_\mathrm{rad}`$ the
limit is $`T`$: for $`\tau_\mathrm{cont} > 1.2`$ and $`T_\mathrm{rad} \ll T`$ the
left side is negative at $`T_\mathrm{gr} = T`$ ($`\tau^{-2} < 1 - e^{-\tau}`$), so
the root lies above $`T`$ and the limit applies: dust and gas share one
temperature in an optically thick core. For $`T < T_\mathrm{rad}`$ the radiation
field warms the grains above the gas. For $`\tau_\mathrm{cont} \le 1`$
($`\beta_\mathrm{cont} = 1`$) the root lies in $`(T, T_\mathrm{rad}]`$ and is
returned. For $`\tau_\mathrm{cont} > 1`$ the root lies above $`T_\mathrm{rad}`$
once $`T`$ is close enough to $`T_\mathrm{rad}`$: as $`T \to T_\mathrm{rad}`$
the left side at $`T_\mathrm{gr} = T_\mathrm{rad}`$ tends to
$`\kappa_\mathrm{gr} T_\mathrm{rad}^4(\beta_\mathrm{cont} - 1) < 0`$ and
$`H_\mathrm{gr} \to 0`$. Further from $`T_\mathrm{rad}`$ a larger depth is
needed (for $`T_\mathrm{rad}`$ = 57.2 K: $`\tau_\mathrm{cont} \ge 3`$ for
$`T`$ = 30–50 K and $`n_\mathrm{H} \le 10^8`$ cm⁻³, 100 for $`T`$ = 10 K).
There $`T_\mathrm{gr} = T_\mathrm{rad}`$, which does not satisfy the balance.

The radiative form of $`\Lambda_\mathrm{gr}`$ stands for the gas cooling
through the grains where $`T_\mathrm{gr}`$ is the root of the balance, so that
the grains radiate what they receive. Where $`T < T_\mathrm{rad}`$ and
$`T_\mathrm{gr}`$ is held at the limit $`T_\mathrm{rad}`$, it is not a root,
and the radiative form would vanish ($`T_\mathrm{gr}^4 - T_\mathrm{rad}^4 = 0`$)
although the warmer grains heat the gas. The gas term is then the collisional
transfer from the grains,

```math
\Lambda_\mathrm{gr} = Z\,H_\mathrm{gr}(T, T_\mathrm{gr} = T_\mathrm{rad}) < 0
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}],
```

which heats the gas towards $`T_\mathrm{rad}`$. Its
$`f_\mathrm{gr}/\rho_\mathrm{gr}`$ is per gram of gas of the reference
composition, so with `ChemParams::mass_per_h = Composition` it takes the same
factor $`(1 + 4y_\mathrm{He})\,m_\mathrm{p}/m_\mathrm{H}`$ as
$`Z\,\kappa_\mathrm{gr}`$ (exactly 1 with `Constant`). For $`T \ge T_\mathrm{rad}`$
the radiative form is kept also at the limit $`T_\mathrm{gr} = T`$, where
$`H_\mathrm{gr} = 0`$ would remove the cooling by the dust in an optically
thick core.

### 6.1.8 Chemical cooling and heating

The chemical term counts the binding energy of H₂ and the ionization energies
of H and He that the reactions of a step release or absorb (O00, §2.2.4).
Below $`n_\mathrm{H} = 10^{13}`$ cm⁻³,

```math
\Lambda_\mathrm{chem} = \frac{1}{(1 + 4y_\mathrm{He})\,m_\mathrm{p}}\left[
\frac{E_\mathrm{H}\,\Delta y_\mathrm{H^+} + E_\mathrm{He}\,\Delta y_\mathrm{He^+}
 + (E_\mathrm{He} + E_\mathrm{He^+})\,\Delta y_\mathrm{He^{2+}}}{\Delta t}
 - \left(\sum_p R_p\, \epsilon_p - R_\mathrm{dis}\, E_\mathrm{H_2}\right)\right]
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}],
```

where $`\Delta y_i`$ is the change of the abundance of ion $`i`$ per H nucleus
over the step $`\Delta t`$ with the net radiative recombinations (H⁺, He⁺
and He²⁺, less their photon reverses) and the cosmic-ray channels removed (not
the net change; details below),
$`R_p`$ [s⁻¹ per H nucleus] is the H₂ formation rate by channel $`p`$ and
$`R_\mathrm{dis}`$ the collisional dissociation rate by H, H₂ and He. The heat
deposited per formed molecule is $`\epsilon_p`$ = 0.2 eV + 4.2 eV
$`x_\mathrm{cr}`$ on grains, 3.53 eV $`x_\mathrm{cr}`$ (H⁻ + H),
1.83 eV $`x_\mathrm{cr}`$ (H₂⁺ + H) and 4.48 eV $`x_\mathrm{cr}`$ (three-body
formation), with $`x_\mathrm{cr} = (1 + n_\mathrm{cr}/n_\mathrm{H})^{-1}`$ and

```math
n_\mathrm{cr} = \frac{10^6\, T^{-1/2}}{1.6\, y_\mathrm{H}\, e^{-(400\,\mathrm{K}/T)^2}
 + 1.4\, y_\mathrm{H_2}\, e^{-12000\,\mathrm{K}/(T + 1200\,\mathrm{K})}}
\ \mathrm{cm^{-3}}
\qquad \text{(O00, eq. 23)}.
```

The heats per formed molecule and this $`n_\mathrm{cr}`$ are those of O00 §2.2.4
(their eq. 23), which cites Hollenbach & McKee (1979) for them, and of `*_H2HEAT_NCR=omukai2000`. The
default `cascade` takes $`x_\mathrm{cr}`$ of each channel from the steady state
of a 15-level vibrational cascade of the newly formed molecule, and splits
$`\epsilon_p`$ into a part that always heats the gas and a part multiplied by
that $`x_\mathrm{cr}`$
([parameters.md](../parameters.md#h2-formation-heating-prim_h2heat_ncr-metal_h2heat_ncr)). With `ContEmission::abundances` or `abundances_tau` (the default of the
models without grains) and $`n_\mathrm{H} < 10^{13}`$ cm⁻³ the
H⁻ channel is also credited 0.754 eV per H₂ formed through H⁻: the M19 H⁻
free–bound term radiates the H⁻ binding energy with the photon, while the
heat of H⁻ + H → H₂ + e (3.53 eV here, or the `Cascade` choice's H⁻ heat;
any `h2heat_ncr`) counts only that reaction's exothermic energy, so without the
credit the cycle H + e → H⁻ + γ, H⁻ + H → H₂ + e, H₂ dissociation removes
0.754 eV more than the photon carries. H⁻ destroyed by other channels
(photodetachment, mutual neutralization, collisional detachment) is not
corrected. With `lte_table`
(the default of the grain models), whose continuum has no M19 H⁻ free–bound term,
there is no credit.

The code uses $`E_\mathrm{H} = 2.18\times10^{-11}`$ erg (13.6 eV),
$`E_\mathrm{He} = 3.94\times10^{-11}`$ erg (24.6 eV),
$`E_\mathrm{He} + E_\mathrm{He^+} = 1.266\times10^{-10}`$ erg (79.0 eV), and
4.48 eV × 1.60219×10⁻¹² erg eV⁻¹ for $`E_\mathrm{H_2}`$ and the $`\epsilon_p`$.
Below $`10^{13}`$ cm⁻³ the changes of H⁺, He⁺ and He²⁺ over the step
exclude the contributions from radiative recombination, its photon reverse and
the cosmic-ray channels listed in §6.2.6. At
$`n_\mathrm{H} \ge 10^{13}`$ cm⁻³ the H₂ part is
$`-E_\mathrm{H_2}\,\Delta y_\mathrm{H_2}/\Delta t`$, and the ionization terms use
the plain changes $`\Delta y`$ over the step.

### 6.1.9 Cosmic-ray heating

Each direct cosmic-ray reaction deposits 3.4 eV (5.45×10⁻¹² erg) of heat
(N21, §2, after Spitzer & Scott 1969):

```math
\Gamma_\mathrm{CR} = \frac{3.4\ \mathrm{eV} \sum_j r_j}{(1 + 4y_\mathrm{He})\, m_\mathrm{p}}
\quad [\mathrm{erg\ g^{-1}\ s^{-1}}],
```

where $`r_j`$ [s⁻¹ per H nucleus] is the rate of direct cosmic-ray reaction $`j`$
(Chapter 3, §3.2.4; Chapter 7). The sum runs over the rows

- `Nakauchi2019`: 131–136 (H, He and the four H₂ channels);
- `Nakauchi2019_Minimal`: the same six;
- `Nakauchi2021`: 544–552 (H, He, C, O, the four H₂ channels and CO);
- `Nakauchi2021_Minimal`: 544, 545, 548 and 549.

The cosmic-ray-induced photoreactions do not enter.

---

## 6.2 Implementation

### 6.2.1 Cosmic microwave background

For H₂, HD, CO, OH and H₂O the cooling the same gas would have at
$`T_\mathrm{rad}`$ is subtracted: $`\Lambda_X(T) - \Lambda_X(T_\mathrm{rad})`$, with
the same abundances, densities and columns. Where a fit holds the
temperature at an edge (§6.2.2), the term is evaluated at that edge: OH, H₂O
and the HD escape fraction at 10 K for $`T_\mathrm{rad} < 10`$ K. For H₂ and
for the default HD coefficient the low-temperature extensions of §6.2.2 apply,
so the term goes to 0 as $`T_\mathrm{rad}`$ falls below the fit edges: at
$`T_\mathrm{rad}`$ = 2.725 K the HD coefficient is at most 1.2×10⁻⁴¹ erg s⁻¹
(its LTE value; the LTE level sum of ADJSAAM is 1.0×10⁻⁴¹ erg s⁻¹). With
`hd_cooling = lipovka2005` the Lipovka fit is evaluated at $`T_\mathrm{rad}`$
as it stands: 1.1×10⁻³² erg s⁻¹ at 10² cm⁻³ and 1.4×10⁻²⁶ erg s⁻¹ at
10⁸ cm⁻³ for 2.725 K. For the fine-structure lines the
CMB enters the level populations (§6.1.6). Ly α has no CMB term.

### 6.2.2 Ranges of the fits

- H₂: above the source ranges each $`L_k`$ and $`L_\mathrm{LTE}`$ is held at
  its value at the edge: H, H₂ and He above 6000 K; H⁺, e⁻ and
  $`L_\mathrm{LTE}`$ above 10⁴ K. Below the lower edge $`T_e`$ (H, He, e⁻ and
  H⁺: 10 K; H₂ and $`L_\mathrm{LTE}`$: 100 K) each is the edge value times
  $`\exp[-\theta(1/T - 1/T_e)]`$ with $`\theta = E(J{=}2)/k_\mathrm{B}`$ =
  509.85 K, the lowest H₂ transition (J = 2 → 0). This is an assumption of
  this code: below the fit ranges the cooling is taken to be dominated by
  J = 2 → 0. The polynomials are not extrapolated, because the
  $`L_\mathrm{LTE}`$ octic rises below 80 K (6.1 times its 100 K value at
  57.2 K). Holding the value at the edge instead would make the CMB term the
  100 K value for any $`T_\mathrm{rad} < 100`$ K (§6.2.1) and cancel the
  H₂ cooling of gas at $`T \le 100`$ K.
- H₂–H: the 10–100 K and 100–1000 K fits of GA08 are joined at 115.47 K,
  where the two fits cross. In the same way the H₂–e⁻ joins are at 80.86 K
  and 501.86 K, and the H₂ escape fraction switches at 996.07 K and
  4001.70 K.
- HD escape fraction: α and $`N_\mathrm{c}`$ are held at their 10 K values
  below 10 K and at their 10⁴ K values above 10⁴ K (§6.1.4).
- HD, default (`ncr`): $`L_\mathrm{LTE}`$ is held at its 10⁴ K value above
  10⁴ K; below 10 K it is the 10 K value times
  $`\exp[-\theta(1/T - 1/10\,\mathrm{K})]`$ with $`\theta = E(v{=}0, J{=}1)/k_\mathrm{B}`$ =
  128.385 K (89.232132 cm⁻¹ in ADJSAAM), the J = 1 → 0 line. This is an
  assumption of this code; it agrees with the LTE level sum of ADJSAAM to
  0.077 dex down to 2.725 K (Table 6.2). The quintic is not extrapolated: it
  exceeds the level sum by 0.41 dex at 7 K and 3.9 dex at 2.725 K.
  $`L_\mathrm{low}`$ is held at its 2×10⁴ K value above 2×10⁴ K. GP98 eq. A.8
  is used at every $`T < T_\times`$; it goes to 0 as
  $`e^{-128\,\mathrm{K}/T}`$. Neither fit is used outside its source range
  except for these edge rules; $`L_\mathrm{low}`$ below about 10 K rests on
  the GP98 rate fits (which state no lower limit of their temperature range) and has
  not been checked against a calculation.
- HD, `lipovka2005`: below $`n_\mathrm{H} = 1`$ cm⁻³, $`L_\mathrm{HD}`$ is the value at 1 cm⁻³
  scaled by $`n_\mathrm{H}`$; above $`10^8`$ cm⁻³ it is held at $`10^8`$ cm⁻³. The
  fit is used at every temperature, also below 100 K, although the source
  gives it for 10²–2×10⁴ K; it decreases smoothly below 100 K (0.27 of the
  100 K value at 57.2 K for $`n_\mathrm{H}`$ = 1 cm⁻³). Below a temperature that depends on
  $`n_\mathrm{H}`$ (5–110 K at $`n_\mathrm{H} \ge 1`$ cm⁻³, §6.1.4) it exceeds the LTE value of the HD
  emission.
- Ly α: zero above $`n_\mathrm{H} = 10^{10}`$ cm⁻³.
- CO, OH, H₂O: the tables are interpolated linearly in $`\log_{10} T`$ and
  $`\log_{10}\tilde N`$ and extrapolated linearly beyond their edges. The CO
  table has two rows below 10 K (3 and 6 K) that are not in O10. They are
  computed in the same way as the O10 table: level populations in
  statistical equilibrium (Omukai 2001, App. B) with the level energies and
  transition coefficients of LAMDA (Schöier et al. 2005), fitted to the form
  of Neufeld & Kaufman (1993). For OH and H₂O temperatures below 10 K are raised to 10 K. A column
  of zero gives $`\log_{10}\tilde N \approx -10`$ (10⁻¹⁰ cm⁻² is added
  to $`N_\mathrm{M}`$), far below the tables; the extrapolated value then
  multiplies $`y_\mathrm{M} = 0`$ only.
- Fine structure: the O I system is evaluated above 15 K and the C II
  metastable system above 200 K. C I and O I have no metastable levels.

### 6.2.3 Escape probabilities of the fine-structure lines

The populations and the escape probabilities of each system are solved by a
Newton iteration on $`\beta - \beta(\text{populations})`$, started from the
values of the previous evaluation. A step that would make an escape
probability non-positive sets it to the value the current populations give;
the other steps are taken in full.
The iteration stops when every correction is below $`10^{-12}`$, or when the
largest relative correction is below $`10^{-12}`$ (iterations 1–11),
$`10^{-8}`$ (12–41) or $`10^{-4}`$ (from 42), with at most 1000 iterations
([numerics, Chapter 6](../numerics/06_auxiliary_solvers.md)).

### 6.2.4 Dust temperature

The grain balance of §6.1.7 is solved together with $`\tau_\mathrm{cont}`$,
since $`\kappa_\mathrm{gr}`$ depends on $`T_\mathrm{gr}`$: the root is bracketed
by 1% steps and refined by the Illinois false-position method to a relative
width of $`10^{-12}`$; a bracket that lies above the upper bound of
$`T_\mathrm{gr}`$ is not refined, since $`T_\mathrm{gr}`$ is then the bound. Where the dust has evaporated ($`\kappa_\mathrm{gr} = 0`$
and $`f_\mathrm{gr}/\rho_\mathrm{gr} = 0`$), $`T_\mathrm{gr} = T`$.

### 6.2.5 Gas opacity table

$`\log_{10}\kappa_\mathrm{gas}`$ is tabulated on 57 temperatures from 750 K to
10⁶ K and on $`\log_{10} R = -5`$ to 4, with $`R = \rho/T_6^3`$ [g cm⁻³] and
$`T_6 = T/10^6`$ K, and interpolated bilinearly in $`T_6`$ and $`\log_{10} R`$. The
table has two parts:

- 750–7000 K, in steps of 250 K: a Planck mean at LTE composition. At 1000–7000 K
  it is LCS91 Table 11A (X = 0.72, Y = 0.28; dilution factor of the radiation field
  w = 1, i.e. LTE), remapped to $`\log_{10} R`$. At the densities of Table 11A
  (log ρ = −12 … −3) the table gives 0.96–1.04 times its values at 4500–7000 K, and
  0.92–1.26 times at 1000–4250 K, with the largest differences in the H₂ dissociation
  band. The source of the 750 K row is not identified (LCS91 starts at 1000 K).
  - LCS91 include the bound-free terms of H from n = 2–5 (their §2.3 and Fig. 8a).
  - The Lyman continuum (the bound-free term of the ground level) is absent from the
    values. This is inferred from the comparison of §6.1.7, not stated by LCS91: their
    Table 7 lists the cross section of the ground level.
- 8000 K–10⁶ K: for $`\log_{10} R \le 1`$, the OPAL Rosseland mean for
  X = 0.70, Y = 0.30, Z = 0 (Rogers & Iglesias 1992). It includes Thomson
  scattering, which gives $`\log_{10}\kappa_\mathrm{gas} = -0.46`$ at 10⁶ K and
  $`\log_{10} R = -5`$. The source of the entries at $`\log_{10} R > 1`$ (8000–40 000 K)
  is not identified.

Omukai & Nishi (1998, §2.3) describe the same two parts: the Planck mean of
LCS91 for 1000–7000 K and the Rosseland mean of Rogers & Iglesias (1992) above 7000 K. Outside the table:

- below 750 K the value at 750 K is used, at the same ρ;
- above the last valid $`\log_{10} R`$ of a temperature row, the row's last
  value is used;
- below $`\log_{10} R = -5`$, $`\kappa_\mathrm{gas} = 0`$, because the LTE
  composition overstates the ionization there;
- above 10⁶ K the bilinear form is extrapolated.

### 6.2.6 Chemical cooling

- Below $`n_\mathrm{H} = 10^{13}`$ cm⁻³ the chemical heat excludes the
  net radiative recombination of H⁺ and He⁺ (Chapter 3, rows 2 and 4): the
  recombinations less the photoionizations of the photon reverse. Radiation
  carries the binding energy in both directions, so a trapped
  recombination–photoionization cycle costs the gas nothing. Approximation: a
  net photoionization of H takes all 13.6 eV from the radiation, although
  the reverse of row 2 starts from n ≥ 2. The heat also excludes H⁺ produced
  by cosmic rays through H + CR, cosmic-ray-induced photoionization of H and the H₂ channels
  H₂ → H + H⁺ + e⁻ and H₂ → H⁺ + H⁻, and He⁺ from He + CR and its
  photon channel.
- In both full networks the same low-density convention applies to
  He²⁺ + e⁻ → He⁺ + γ (row 6). For
  $`R = (k_6 y_\mathrm{He^{2+}} y_\mathrm{e} n_\mathrm{H} - k_\mathrm{rev,6} y_\mathrm{He^+}) \Delta t`$
  net recombinations per H nucleus, add $`R`$ to $`\Delta y_\mathrm{He^{2+}}`$
  and subtract $`R`$ from $`\Delta y_\mathrm{He^+}`$ in the heat alone.
  This assigns 79.0 − 24.6 = 54.4 eV per event to radiation, assuming
  no local heating by the cascade photons.
- At $`n_\mathrm{H} \ge 10^{13}`$ cm⁻³ the ionization terms use the net
  abundance changes for all three ions, and the net change of
  $`y_\mathrm{H_2}`$ is used with 4.48 eV (7.18×10⁻¹² erg) per molecule, i.e.
  $`x_\mathrm{cr} = 1`$. The H₂ part of $`\Lambda_\mathrm{chem}`$
  is limited to $`\pm 10^{20}`$ erg g⁻¹ s⁻¹ in this branch.
- Other species (H⁻, D-, Li- and metal-bearing species, grains) do not enter
  $`\Lambda_\mathrm{chem}`$ (O00).
- There is no photoelectric heating: the model has no far-ultraviolet field
  other than the Lyman–Werner band of Chapter 7.

### 6.2.7 Gas continuum with grey dust

With `METAL_CONT_EMISSION=abundances_tau`, both metal networks evaluate the six
hydrogen and helium continuum channels of §6.1.7 from the cell's abundances.
The grey dust opacity $`\kappa_d = Z\,\kappa_\mathrm{gr}(T_{\rm gr})`$ comes from the
grain Planck fit (Chapter 5, §5.1.1). It enters the true absorption mean and each Rosseland extinction
node. The resulting means, in cm² g⁻¹, are
$`\kappa_{P,\rm mix}=\kappa_{P,g}+\kappa_d`$ and
$`\kappa_{R,\rm mix}=\langle(\kappa_{\nu,g}+\kappa_d)^{-1}\rangle_R^{-1}`$.
Gas Rayleigh and Thomson scattering enter the Rosseland average only.
The opacity omits absorption by excited H levels, which can matter near
10⁴ K, and H₂–H collision-induced absorption. The closure has no hot
OPAL fallback.

The effective depth is $`\tau=\sqrt{\kappa_{P,\rm mix}\kappa_{R,\rm mix}}\,\Sigma`$
with column $`\Sigma`$ in g cm⁻². The thin gate of §6.1.7 applies to the upper
bound of the mixed depth. The escape law defaults to
$`\beta=1/[(1+\tau)(1+\tau/10)]`$ (Hirano & Yoshida 2013, eq. 6). The metal app accepts `METAL_CONT_ESCAPE=step`, and the C and
C++ APIs expose the same choice through `cont_escape`. This depth attenuates the H₂ and HD
lines. The caller's column applies to the thermal and chemical fields.

For the internal photo field,
$`g=(1-e^{-\kappa_{P,\rm mix}\Sigma})/\kappa_{P,\rm mix}`$ has units g cm⁻².
The gas and grain Planck spectra have weights $`g\kappa_{P,\rm em,g}`$ and
$`g\kappa_d`$, respectively. The rate kernel caps the sum of these dimensionless
weights at one and keeps their ratio. The frequency-integrated field
approaches the sum of the two emissions times $`\Sigma`$ at small column,
where $`g\to\Sigma`$. The spectral emission mean determines the photon field.
The thin energy emissivities determine the escaping gas energy, including
the case-B kinetic energy term at low density.

The gas source function uses the ratio of emissivity to absorption
(Rybicki & Lightman 1979, Sect. 1.2). Let $`\kappa_{P,X}(T_i)`$ be the Planck mean
of the gas absorption at temperature $`T_i`$ and the cell's abundances, without
the bound–free absorption of ground-state H, and $`\kappa_{P,{\rm em},X}`$ the mean
of the matching emission. For the two emitters let
$`K_g=\kappa_{P,X}(T)+\kappa_d`$ and
$`K_d=\kappa_{P,X}(T_{\rm gr})+\kappa_d`$. The gas uses $`\tau_g=\tau`$.
The dust uses $`\tau_d=\tau_g\sqrt{K_d/K_g}`$, which evaluates the Planck
depth in the dust spectrum using the common grey diffusion factor.
The correction lowers dust trapping when $`K_d < K_g`$. Both depths coincide
at equal temperatures and approach one another when dust dominates the
absorption.
The dust depth shares the gas mixture's thin gate and Rosseland transport
factor. This assumption has little effect at $`Z/Z_\odot\gtrsim10^{-5}`$
where dust dominates both absorption means, in particular where
$`\kappa_d\gg\kappa_{P,X}(T_{\rm gr})`$. For example, when
$`\kappa_{P,X}(T_{\rm gr})/\kappa_d\leq0.01`$, gas absorbs less than 1% of
the emitted dust photons even at complete trapping.

For each emitter $`i`$, the escape probability is $`\beta_i=\beta(\tau_i)`$
and the retained fraction is $`f_i=1-\beta_i`$. The step law uses
$`\beta_i=1`$ for $`\tau_i\leq1`$ and $`\tau_i^{-2}`$ above unity. This
preserves the step prescription's free-escape branch and sets the
exchange from that emitter to zero up to its own unit depth. At
$`\tau_i=0.3,1,2`$ the retained fractions are 0, 0, and 0.75 for the step law,
0.25, 0.55, and 0.72 for the smooth law, and 0.26, 0.63, and 0.86
for a pure-absorption slab along a ray ($`1-e^{-\tau_i}`$). Use the smooth law
for gas–dust exchange studies, especially near unit depth. The gas-to-dust
and dust-to-gas absorption fractions are

```math
p_{g\to d}=\frac{\kappa_d}{K_g}f_g,\qquad
p_{d\to g}=\frac{\kappa_{P,X}(T_{\rm gr})}{K_d}f_d.
```

The absorbing share and Planck depth use the same spectrum, so both
fractions are between zero and one. In the smooth law above the thin
gate, $`f_i\simeq 1.1\tau_i`$ at small effective depth. Below the gate the
escape is complete. At large effective depth the fractions tend to
the corresponding absorbing shares.
In the thick dust-dominated limit, gas photons go to dust and little
dust emission goes to gas. Gas dominance at both emitter temperatures
gives the opposite limit.

The net gas-to-dust radiative transfer per unit gas mass is

```math
X=4\sigma_{\rm SB}\left[
  p_{g\to d}\kappa_{P,{\rm em},X}(T)(T^4-T_{\rm rad}^4)
  -p_{d\to g}\kappa_d(T_{\rm gr}^4-T_{\rm rad}^4)\right].
```

The Planck excesses implement the grey background correction in the exchange.
Each is evaluated as $`(T_i-T_{\rm rad})(T_i+T_{\rm rad})(T_i^2+T_{\rm rad}^2)`$,
so it is exactly zero at the bath endpoint in floating point.
At $`T_{\rm gr}=T`$ and LTE abundances, the two terms cancel by Kirchhoff's
law. When $`T>T_{\rm rad}`$, all three contributions to the dust heat input
at or below $`T_{\rm rad}`$ have the heating sign (gas collisions, gas exchange,
and the external background). The surviving-dust search uses $`T_{\rm rad}`$
as its lower endpoint in that regime.

The gas opacity weighted by the grain spectrum uses the single-temperature
gas Planck tables at $`T_{\rm gr}`$ with the cell's abundances. These tables
also set the temperature-dependent material coefficients at $`T_{\rm gr}`$.
For example, at $`T=400`$ K and $`T_{\rm gr}/T=0.1`$, the opacity divided by
the two-temperature integral at the same photon temperature is about
0.32 for H⁻ free–free. The corresponding ratios are 1.20 for H₂–H₂ CIA and 0.93
for H₂–He CIA. At 3000 K and $`T_{\rm gr}/T=0.2`$, the three ratios are
0.53, 0.53, and 0.15. The CIA ratios use the interpolated HITRAN
binary spectra. These ratios measure opacity error in each channel before
applying the bounded absorption probability. For H⁻ free–free, the
electron-pressure factor in John (1988, p. 191, eq. 6) uses the gas
temperature. The single-temperature table substitutes $`T_{\rm gr}`$ for $`T`$
in that factor and in the temperature-dependent coefficient. The pressure
substitution alone multiplies this opacity by $`T_{\rm gr}/T`$. This matters
when gas opacity competes with dust opacity in the grain spectrum. The gas extinction nodes
for diffusion use $`T`$ once per dust solve. The grey dust mean at $`T_{\rm gr}`$
also absorbs gas photons. Disparate gas and dust spectra motivate a
frequency-dependent treatment.

The exchange coefficients omit ground-state H free–bound and bound–free
at every density. This models local recycling of the ionizing photons
by H. Below $`n_{\rm H}=10^{13}\,\mathrm{cm}^{-3}`$ the case-B kinetic term
escapes through the gas energy fit. Above that threshold the high-density
fit and net-ionization chemistry apply. The gas escape and chemistry
still have their density threshold. The full gas spectral means set
diffusion and photon-driven rates at every density.

The gas energy fits of M19 Table A2 (H free–bound, H⁻ free–bound and H free–free) can
differ from the spectral emission budget. H⁻ free–free and the CIE use the same
integrals in both budgets.
The absorption fraction bounds the spectral contribution.

The gas and dust cooling rates carry $`+X`$ and $`-X`$, respectively. Escaping
energy is the thin gas emission times $`\beta_g[1-(T_{\rm rad}/T)^4]`$ plus
$`4\sigma_{\rm SB}\beta_d\kappa_d(T_{\rm gr}^4-T_{\rm rad}^4)`$.
The gas CMB term uses the emission-weighted coefficient of §6.1.7. The
absorption correction would scale it by
$`\kappa_{P,g}(T_{\rm rad})/\kappa_{\rm em,g}(T)`$, which can matter within
a factor of two of the background temperature (57.225 K at redshift 20).
The correction is suppressed by $`(T_{\rm rad}/T)^4`$ in warm gas.

The search starts from the supplied grain temperature and follows its local
branch. A non-LTE source, for example attachment emission into depleted
H⁻, can heat surviving grains above the gas temperature. The upper search
bound is $`\max(T,T_{\rm rad},10^4\,\mathrm{K})`$, using the upper
temperature of the Semenov et al. (2003, p. 611) opacity models. The
continuum result reports an upper-bound flag for surviving dust.
Above grain evaporation, grain temperature is diagnostic. A seed above
evaporation can select that branch at a state where a cooler seed finds
surviving dust.

With the step law the grain spectrum can cross unit depth as the grain
temperature changes. The balance can then have several roots, and the seed
selects the branch.

In the metal HDF5 file, `tau_cnt` is the mixed effective depth after the thin
gate. The API's `k_gas` is the gas-only effective opacity with its own thin
gate, and `k_gr` is the grey dust absorption. The mixed effective depth uses
the harmonic average of the mixture. The file's root attribute `cont_emission`
records `abundances_tau` when enabled. The root attribute `cont_escape`
records the law for mixture runs or an explicit step selection.

---

## References

Abel et al. (2011, 2012); Abrahamsson et al. (2007); Amaral et al. (2019); Black
(1981); Borysow et al. (1997, 2001); Burke & Hollenbach (1983); Cen (1992); Coppola et al.
(2011b); Dalgarno & Williams (1962); Ferland et al. (1992); Flower (1999); Fukushima
et al. (2018, F18); Galli & Palla (1998, GP98, 2013); Glover (2015a, 2015b); Glover &
Abel (2008, GA08); Hirano & Yoshida (2013, HY13); Hollenbach & McKee (1979, 1989);
Hui & Gnedin (1997); Hunter (1977); John (1988); Karman et al. (2019); Kurucz (1970);
Lenzuni et al. (1991, LCS91); Lipovka et al. (2005); Matsukoba et al. (2019, M19); Nakauchi
et al. (2018, 2019, N19, 2021, N21); Neufeld & Kaufman (1993); Neufeld et al. (1995);
Omukai (2000, O00, 2001, O01); Omukai & Nishi (1998); Omukai et al. (2005, O05, 2010,
O10); Rogers & Iglesias (1992); Roueff et al. (2019); Rybicki & Lightman (1979);
Sadanari et al. (2021); Schöier et al. (2005); Schwartz (1961); Semenov et al. (2003); Spitzer & Scott
(1969); Takahashi et al. (1983); Yoshida et al. (2008). Full entries are in
[references.md](references.md).
