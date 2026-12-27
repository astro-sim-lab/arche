[1. Collapse dynamics →](01_collapse_dynamics.md)

# Physics of ARCHE

This document describes the physical model implemented in ARCHE. ARCHE
follows the chemistry, cooling and heating of star-forming gas of primordial
or low metallicity; its collapse applications run by default from
$`n_\mathrm{H} = 0.1`$ cm⁻³ to $`10^{21}`$ cm⁻³. The document is written for
readers familiar with the thermal and chemical evolution of star-forming gas.

Each expression is stated in the form the code evaluates, with the source
it is taken from, cited down to the equation, figure or table number. Where
the model makes a choice of its own, such as a limit on a fit or a numerical
procedure, the text states what is done. How the equations are integrated in
time is described in [`docs/numerics/`](../numerics/README.md).

---

## 1. Chapters

Each chapter is a separate file in `docs/physics/`.

| Chapter | Topic |
|---|---|
| [1. Collapse dynamics](01_collapse_dynamics.md) | free-fall time, retardation factor, pressure-gradient correction, CMB temperature, stopping criteria |
| [2. Thermodynamics](02_thermodynamics.md) | equation of state, H₂ internal energy and γ, partition functions |
| [3. Primordial network](03_primordial_network.md) | H/He/D/Li reactions with sources, reverse rates from detailed balance, LTE/low-density blends, minimal network |
| [4. Metal network](04_metal_network.md) | C/O/Li/Na/K/Mg reactions with sources, minimal network |
| [5. Dust grains](05_grains.md) | grain model, grain charging, grain-surface reactions, grain evaporation |
| [6. Cooling and heating](06_cooling_heating.md) | H₂, HD and metal line cooling, escape fractions, continuum cooling, chemical cooling and heating |
| [7. External irradiation](07_external_irradiation.md) | Lyman–Werner photodissociation and self-shielding, cosmic rays, radioactive elements, X-rays |
| [8. Saha equilibrium](08_saha_equilibrium.md) | the high-density equilibrium regime and its threshold density |
| [9. Magnetic diffusivities](09_magnetic_diffusivity.md) | Ohmic, ambipolar and Hall diffusivities |
| [References](references.md) | bibliography |

---

## 2. Models

ARCHE ships four chemical models. The full networks follow Nakauchi, Omukai &
Susa (2019; hereafter N19) for primordial gas and Nakauchi, Omukai & Susa
(2021; hereafter N21) for metal-enriched gas with dust grains.

| Model | Elements | Species | Basis |
|---|---|---:|---|
| `Nakauchi2019` | H, He, D, Li | 23 | N19 |
| `Nakauchi2019_Minimal` | H, He, D, Li | 15 | reduced from `Nakauchi2019` ([Chapter 3](03_primordial_network.md)) |
| `Nakauchi2021` | H, He, D, Li, C, O, Na, K, Mg, dust | 95 | N21 |
| `Nakauchi2021_Minimal` | H, He, D, Li, C, O, Mg, dust | 44 | reduced networks of N21, Table 1 ([Chapter 4](04_metal_network.md)) |

`Nakauchi2021` carries 63 gas-phase species, 5 grain charge states and 21
grain-surface species, 89 in total, as the full network of N21 (§3.3);
[Chapter 4](04_metal_network.md) lists them. Six further species hold the C, O, Na, K
and Mg locked in dust and the grain-volume tracer used by the grain
evaporation ([Chapter 5](05_grains.md)).

`Nakauchi2021_Minimal` carries in one model the two reduced networks of N21
(§3.3, Table 1), without ionization sources (28 species) and with them (38
species): the 38 species, CH and CH₂, and four of the dust reservoirs above
(C, O and Mg locked in dust, and the grain-volume tracer).

---

## 3. One-zone collapse model

The collapse applications follow the central core of a spherical cloud
collapsing in a runaway fashion. Rotation, turbulence and magnetic fields are
neglected (Omukai 2000, 2001, 2012; Omukai et al. 2005; N21, §2). The core has
a uniform density ρ over the Jeans length (N21, eq. 2, with the proton mass
$`m_\mathrm{p}`$)

```math
\lambda_\mathrm{J} = \sqrt{\frac{\pi k_\mathrm{B} T}{G \mu m_\mathrm{p} \rho}} .
```

The core is the sphere of diameter $`\lambda_\mathrm{J}`$; its column densities
and optical depths run from its centre to its edge
([Chapter 6](06_cooling_heating.md), §6.1.2).

The density grows on an effective collapse time
$`t_\mathrm{eff}`$,

```math
\frac{d\rho}{dt} = \frac{\rho}{t_\mathrm{eff}}, \qquad
t_\mathrm{ff} = \sqrt{\frac{3\pi}{32 G \rho}}
\qquad \text{(N21, eq. 1)}.
```

Two forms of $`t_\mathrm{eff}`$ are available
([Chapter 1](01_collapse_dynamics.md)).

- $`t_\mathrm{eff} = f_\mathrm{ret}\, t_\mathrm{ff}`$, with a constant or
  density-dependent retardation factor $`f_\mathrm{ret}`$. For
  $`f_\mathrm{ret} = 1`$ this is N21, eq. (3).
- $`t_\mathrm{eff} = t_\mathrm{ff} / \sqrt{1 - f}`$, where $`f`$ is the ratio of
  the pressure-gradient force to gravity at the cloud centre (Omukai et al.
  2005; Higuchi, Machida & Susa 2018, eqs. 5–7), a fit in the effective
  exponent $`d\ln P / d\ln\rho`$ along the collapse. The fit is evaluated
  either with an estimate of that exponent or with the adiabatic exponent of
  the equation of state ([Chapter 1](01_collapse_dynamics.md), §1.1.2).

The specific internal energy $`\varepsilon`$ follows the energy equation

```math
\frac{d\varepsilon}{dt} = -P \frac{d}{dt}\left(\frac{1}{\rho}\right) - \Lambda_\mathrm{net}
\qquad \text{(N21, eq. 4)},
```

with the net cooling rate per unit mass

```math
\Lambda_\mathrm{net} = \Lambda_\mathrm{line} + \Lambda_\mathrm{cont}
  + \Lambda_\mathrm{chem} - \Gamma_\mathrm{CR} - \Gamma_\mathrm{X}.
```

- $`\Lambda_\mathrm{cont}`$ is the continuum emission of gas and dust
  ([Chapter 6](06_cooling_heating.md)).
- $`\Gamma_\mathrm{CR}`$ is the ionization heating by cosmic rays and, in the
  metal models, by radioactive elements ([Chapter 7](07_external_irradiation.md)).
- $`\Gamma_\mathrm{X}`$ is the X-ray heating. It is present only in builds with
  X-ray irradiation (`ARCHE_XRAY`).

The temperature follows from ε through the equation of state
([Chapter 2](02_thermodynamics.md)); the collapse applications use a one-step
update of it ([Chapter 1](01_collapse_dynamics.md), §1.2.2).

The chemistry advances the abundances $`y_i`$ at fixed ρ over each step of the
collapse. The embeddable library (`libarche`) exposes the same chemistry and
cooling step for coupling to an external hydrodynamics code. In that use the
host supplies the density, the temperature and the shielding inputs, and
applies the returned $`\Lambda_\mathrm{net}`$ itself.

---

## 4. Notation and units

All quantities are in CGS units, except where the table states another unit
(K, eV, $`Z_\odot`$). Quantities without a unit are dimensionless.

| Symbol | Meaning | Unit |
|---|---|---|
| $`n_\mathrm{H}`$ | number density of hydrogen nuclei | cm⁻³ |
| $`n_i`$, $`y_i \equiv n_i / n_\mathrm{H}`$ | number density and abundance of species $`i`$ | cm⁻³ ($`n_i`$) |
| $`y_\mathrm{He}`$ | He/H number ratio | |
| $`\rho`$ | mass density, $`\rho = m_\mathrm{H} n_\mathrm{H}`$ | g cm⁻³ |
| $`m_\mathrm{H}`$ | mass per H nucleus: $`(1 + 4 y_\mathrm{He})\, m_\mathrm{p}`$ with the reference $`y_\mathrm{He} = 8.33\times10^{-2}`$ (default), or $`m_\mathrm{p}\sum_i A_i y_i`$ of the cell, $`A_i`$ the nucleons of species $`i`$ (`ChemParams::mass_per_h = Composition`; [Chapter 2](02_thermodynamics.md) §2.1.1). The chapters write the default form $`(1 + 4 y_\mathrm{He})\, m_\mathrm{p}`$; every such factor is $`m_\mathrm{H}`$ | g |
| $`T`$, $`T_\mathrm{gr}`$ | gas and dust temperature | K |
| $`T_\mathrm{rad}`$ | CMB temperature, $`T_\mathrm{rad} = T_\mathrm{CMB,0}(1+z)`$ | K |
| $`T_\mathrm{CMB,0}`$ | present-day CMB temperature, 2.725 K ([Chapter 1](01_collapse_dynamics.md)) | K |
| $`z`$ | redshift | |
| $`\varepsilon`$ | specific internal energy, the integral of the heat capacity $`c_V`$ over $`T`$ ([Chapter 2](02_thermodynamics.md), §2.1.2) | erg g⁻¹ |
| $`P`$ | gas pressure | dyn cm⁻² |
| $`\mu`$ | mean molecular weight in units of $`m_\mathrm{p}`$ | |
| $`\gamma_\mathrm{ad}`$ | adiabatic exponent $`c_P/c_V`$ | |
| $`t_\mathrm{ff}`$, $`t_\mathrm{eff}`$ | free-fall time and effective collapse time | s |
| $`f_\mathrm{ret}`$ | free-fall retardation factor, $`t_\mathrm{eff} = f_\mathrm{ret} t_\mathrm{ff}`$ | |
| $`\lambda_\mathrm{J}`$ | Jeans length | cm |
| $`N_i`$ | column density of species $`i`$ | cm⁻² |
| $`\Lambda`$, $`\Gamma`$ | cooling and heating rate per unit mass | erg g⁻¹ s⁻¹ |
| $`k_j`$ | rate coefficient of reaction $`j`$ | s⁻¹, cm³ s⁻¹ or cm⁶ s⁻¹ for one-, two- or three-body reactions |
| $`Z`$ | metallicity | $`Z_\odot`$ |
| $`\zeta_\mathrm{CR}`$ | cosmic-ray ionization rate | s⁻¹ |
| $`J_{21}`$ | Lyman–Werner mean intensity | 10⁻²¹ erg s⁻¹ cm⁻² Hz⁻¹ sr⁻¹ |
| $`\zeta_\mathrm{X}`$, $`E_\mathrm{X}`$ | X-ray ionization rate and photon energy | s⁻¹, eV |
| $`B`$ | magnetic field strength | G |
| $`\eta_\mathrm{O}`$, $`\eta_\mathrm{A}`$, $`\eta_\mathrm{H}`$ | Ohmic, ambipolar and Hall diffusivities | cm² s⁻¹ |

### Conventions

- ρ counts hydrogen and helium only, with the helium mass taken as
  $`4 m_\mathrm{p}`$. Metals and dust do not enter ρ.
- μ counts the free particles of hydrogen and helium only (H, H₂, e⁻, H⁺,
  He, He⁺, He²⁺). Metals and dust do not enter μ.
- The gas-phase C, O, Na, K and Mg abundances and the dust abundance are the
  solar values scaled linearly by $`Z`$ ([Chapter 4](04_metal_network.md),
  [Chapter 5](05_grains.md)).
- Species masses are tabulated in atomic mass units (`core/species_catalog.h`)
  and converted to grams with $`m_\mathrm{u}`$. An atom has the mass of its
  principal isotope (Li, K and Mg the standard atomic weight), a molecule the
  sum of its atoms, and an ion of charge $`z`$ that sum minus
  $`z\, m_\mathrm{e}`$ ($`m_\mathrm{e}`$ = 0.000548579909 u), rounded to 5
  decimals. They enter the thermal speeds and reduced masses of the grain and
  magnetic-diffusivity rates and the mass factors of detailed balance. ρ, μ and
  $`\lambda_\mathrm{J}`$ do not use the tabulated masses.
- A reaction's rate coefficient enters the rate equations as $`k_j\, n_a`$,
  $`k_j\, n_a n_b`$ or $`k_j\, n_a n_b n_c`$ for one-, two- or three-body
  reactions. Reverse rate coefficients follow from detailed balance
  ([Chapter 3](03_primordial_network.md)).

---

## 5. Physical constants

The constants are the CODATA 2022 recommended values (Mohr et al. 2025),
converted to CGS and rounded to the digits shown. $`k_\mathrm{B}`$, $`h`$,
$`q_\mathrm{e}`$ in coulombs and the electron volt are exact in the SI.

Table: physical constants used by ARCHE (CODATA 2022).

| Symbol | Value | Unit |
|---|---|---|
| $`k_\mathrm{B}`$ | 1.380649 × 10⁻¹⁶ | erg K⁻¹ |
| $`k_\mathrm{B}`$ (in eV) | 8.617333262 × 10⁻⁵ | eV K⁻¹ |
| $`h`$ | 6.62607015 × 10⁻²⁷ | erg s |
| $`\hbar`$ | 1.054571817 × 10⁻²⁷ | erg s |
| $`m_\mathrm{p}`$ | 1.672621926 × 10⁻²⁴ | g |
| $`m_\mathrm{e}`$ | 9.109383714 × 10⁻²⁸ | g |
| $`m_\mathrm{u}`$ | 1.660539069 × 10⁻²⁴ | g |
| $`q_\mathrm{e}`$ | 4.803204713 × 10⁻¹⁰ | statC |
| $`G`$ | 6.67430 × 10⁻⁸ | cm³ g⁻¹ s⁻² |
| $`\sigma_\mathrm{SB}`$ | 5.670374419 × 10⁻⁵ | erg cm⁻² s⁻¹ K⁻⁴ |
| 1 eV | 1.602176634 × 10⁻¹² | erg |

---

Citations give the author, the year and the equation, figure or table
number. Full entries, with a DOI where one was found, are in [references.md](references.md).
