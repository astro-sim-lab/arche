[← 8. Saha equilibrium](08_saha_equilibrium.md) · [Contents](README.md) · [References →](references.md)

# 9. Magnetic diffusivities

ARCHE computes the Ohmic, ambipolar and Hall magnetic diffusivities
$`\eta_\mathrm{O}`$, $`\eta_\mathrm{A}`$ and $`\eta_\mathrm{H}`$ [cm² s⁻¹] of a cell from its abundances, $`n_\mathrm{H}`$,
the gas temperature $`T`$ and the field strength $`B`$. The definitions are those of
Nakauchi, Omukai & Susa (2021, hereafter N21, eqs. 37–39). The
momentum-transfer rate coefficients of nine charged–neutral pairs are computed
from cross sections, following the definition of Pinto & Galli (2008). The
calculation works for all four models. $`\eta_\mathrm{H}`$ is signed (§9.1).

| Entry point | Header |
|---|---|
| `arche::model_resistivity(cell, T_K, B_G)` → `MagneticDiffusivities{eta_O, eta_A, eta_H}` | `api/arche_api.h` |
| `arche_model_resistivity(cell, T_K, B_G)` → `ArcheMagneticDiffusivities` | `api/arche_capi.h` |
| `arche::magnetic::diffusivities<Model, PairRates>(y, nH, T_K, B_G)` (kernel) | `magnetic/resistivity.h` |
| `arche::magnetic::mt_rate(MtPair, T_K)` (rate tables) | `magnetic/momentum_transfer_rates.h` |

The application `magnetic_reynolds` evaluates the magnetic Reynolds number
over a collapse track; see
[`examples/nakauchi2021`](../../examples/nakauchi2021/README.md) (Figure 11).

---

## 9.1 Governing equations

Charged particles ν, with charge $`q_\nu`$, mass $`m_\nu`$ and number density
$`n_\nu`$, collide with the neutrals $`n \in \{\mathrm{H}, \mathrm{H_2}, \mathrm{He}\}`$ (Wardle & Ng 1999; N21, eqs. 37–39):

```math
\eta_\mathrm{O} = \frac{c^2}{4\pi\sigma_\mathrm{O}}, \qquad
\eta_\mathrm{A} = \frac{c^2}{4\pi}\left[\frac{\sigma_\mathrm{P}}{\sigma_\mathrm{P}^2 + \sigma_\mathrm{H}^2} - \frac{1}{\sigma_\mathrm{O}}\right],
```

```math
\eta_\mathrm{H} = \frac{c^2}{4\pi}\,\frac{\sigma_\mathrm{H}}{\sigma_\mathrm{P}^2 + \sigma_\mathrm{H}^2},
```

```math
\sigma_\mathrm{O} = \sum_\nu g_\nu, \qquad
\sigma_\mathrm{P} = \sum_\nu p_\nu, \qquad
\sigma_\mathrm{H} = \frac{c}{B}\sum_\nu \frac{q_\nu n_\nu}{1 + \beta_\nu^2},
```

```math
g_\nu = \frac{n_\nu q_\nu^2 \tau_\nu}{m_\nu}, \qquad
p_\nu = \frac{g_\nu}{1 + \beta_\nu^2}, \qquad
\beta_\nu = \frac{q_\nu B \tau_\nu}{m_\nu c},
```

```math
\frac{1}{\tau_\nu} = \sum_n \frac{\rho_n \langle\sigma v\rangle_{\nu,n}}{m_\nu + m_n} .
```

$`\beta_\nu`$ is the signed Hall parameter, and $`\rho_n`$ the mass density of
neutral $`n`$. The expressions are N21, eqs. (37)–(38), rewritten exactly with
$`\beta_\nu = \mathrm{sign}(q_\nu)\,\omega_\nu\tau_\nu`$, where
$`\omega_\nu = |q_\nu| B / (m_\nu c)`$ is the cyclotron frequency. The collision
time is N21, eq. (39), after Nakano & Umebayashi (1986).
Substituting the reduced mass $`\mu_{\nu,n} = m_\nu m_n / (m_\nu + m_n)`$ into
it gives the form above exactly.

$`\eta_\mathrm{H}`$ has the sign of $`\sigma_\mathrm{H}`$, and $`\sigma_\mathrm{H}`$ is
the expression above with the signed charge $`q_\nu`$ and $`B \ge 0`$. It depends
on $`\beta_\nu`$ only through $`\beta_\nu^2`$.

- **Sign.** For two carriers (electrons and one positive ion) $`\eta_\mathrm{H} > 0`$
  when the ions are the less magnetized ones (larger $`1/(1 + \beta_\nu^2)`$), for
  example unmagnetized ions with magnetized electrons, and $`\eta_\mathrm{H} < 0`$
  in the opposite case. With more carriers the sign is that of
  $`\sigma_\mathrm{H} = (c/B)\sum_\nu q_\nu n_\nu/(1 + \beta_\nu^2)`$.
- **Use in the induction equation.** The input is the field strength
  $`B = |\mathbf{B}|`$, so $`\eta_\mathrm{H}`$ is the value at $`|\mathbf{B}|`$ and
  the direction enters through $`\hat{\mathbf{b}} = \mathbf{B}/|\mathbf{B}|`$. In the form

  $`\displaystyle \partial_t \mathbf{B} = \nabla\times\left[\mathbf{v}\times\mathbf{B} - \eta_\mathrm{O}\,\mathbf{J} - \eta_\mathrm{H}\,\mathbf{J}\times\hat{\mathbf{b}} - \eta_\mathrm{A}\,\hat{\mathbf{b}}\times(\mathbf{J}\times\hat{\mathbf{b}})\right], \qquad \mathbf{J} = \nabla\times\mathbf{B},`$

  $`\eta_\mathrm{H}`$ is the coefficient of
  the Hall term; reversing $`\mathbf{B}`$ reverses $`\hat{\mathbf{b}}`$ and so the
  Hall term, while $`\eta_\mathrm{O}`$, $`\eta_\mathrm{A}`$ and $`|\eta_\mathrm{H}|`$
  are unchanged. Two limits fix the signs (derivation).
  $`\hat{\mathbf{b}}\times(\mathbf{J}\times\hat{\mathbf{b}})`$ is the part of
  $`\mathbf{J}`$ perpendicular to $`\mathbf{B}`$, so $`\eta_\mathrm{A} > 0`$ is
  dissipative like $`\eta_\mathrm{O}`$. With electrons frozen to the field and ions
  fixed to the neutrals, $`\sigma_\mathrm{H} = q_\mathrm{e} n_\mathrm{e} c/B`$ with
  $`\sigma_\mathrm{P} \to 0`$ gives
  $`\eta_\mathrm{H} = cB/(4\pi q_\mathrm{e} n_\mathrm{e}) > 0`$, the usual Hall term
  of an electron current. Other papers may define $`\eta_\mathrm{H}`$ with the
  opposite sign; compare the sign of the Hall term before using it.

---

## 9.2 Charged particles

**Gas-phase species.** Every species of the model with a non-zero charge
(`core/species_composition.h`) counts. Its mass is the catalog mass
(`core/species_catalog.h`, in atomic mass units) times $`m_\mathrm{u}`$.

**Grains.** The charge states Gr⁺, Gr²⁺, Gr⁻ and Gr²⁻
(`composition::grain_count == 1`) are spread over the MRN-type size
distribution of `Nakauchi2021` (`core/species_index.h`;
[Chapter 5](05_grains.md)):

- $`n(a) \propto a^{-3.5}`$ on 0.005–1 µm and $`a^{-5.5}`$ on 1–5 µm, in 15 + 5
  bins equally spaced in $`\ln a`$.
- Each bin is represented by its centre radius $`a_k`$, with mass
  $`(4/3)\pi a_k^3 \rho_\mathrm{gr}`$ and $`\rho_\mathrm{gr}`$ = 3 g cm⁻³.
  The diffusivities hardly depend on $`\rho_\mathrm{gr}`$. A grain is much
  heavier than the neutrals, so $`\tau_\nu/m_\nu \to 1/\sum_n \rho_n \langle\sigma v\rangle_{\nu,n}`$
  and the grain mass cancels from $`g_\nu`$ and $`\beta_\nu`$: the grain
  drifts where the drag of the neutrals balances the Lorentz force, whatever
  its inertia. What remains is of order $`m_n/m_\nu \le 4\times10^{-6}`$ (He on
  the smallest bin, 6 nm). Taking the mean bulk density of the dust
  instead (1.76 g cm⁻³, [Chapter 5](05_grains.md), §5.1.1) changes $`\eta_\mathrm{O}`$,
  $`\eta_\mathrm{A}`$ and $`\eta_\mathrm{H}`$ by a relative amount of this order.
- The fraction of grains in a bin is the exact integral of $`n(a)`$ over the
  bin divided by the integral over the whole range, so the fractions sum to 1.
  The fraction is the same for every charge state.
- The size distribution is fixed. It does not follow the grain evaporation
  that the metal models track with the grain-volume tracer ([Chapter 5](05_grains.md), §5.1.4).

---

## 9.3 Momentum-transfer rate coefficients

Table 9.1: sources of the momentum-transfer rate coefficients
$`\langle\sigma v\rangle_{\nu,n}`$.

| Pair | $`\langle\sigma v\rangle`$ |
|---|---|
| e–H, e–H₂, e–He, H⁺–H, H⁺–H₂, H⁺–He, H₃⁺–H₂, HCO⁺–H₂, C⁺–H | tables in `magnetic/momentum_transfer_rates.h` (§9.3.1) |
| other ion–neutral pairs | Langevin rate, $`2.41\pi\,\lvert Z\rvert\, q_\mathrm{e} \sqrt{\alpha_n/\mu}`$ [cm³ s⁻¹] (Osterbrock 1961), with $`\alpha_\mathrm{H}`$ = 0.667 Å³, $`\alpha_\mathrm{H_2}`$ = 0.804 Å³, $`\alpha_\mathrm{He}`$ = 0.207 Å³ and μ the reduced mass |
| grain–neutral | $`(4/3)\pi a^2 \delta \sqrt{8 k_\mathrm{B} T / (\pi m_n)}`$ [cm³ s⁻¹], $`\delta`$ = 1.3 (Pinto & Galli 2008, eq. 25) |

The Langevin rate scales as $`\lvert Z\rvert`$ because the polarization
potential of a charge $`Z q_\mathrm{e}`$ scales as $`Z^2`$.

### 9.3.1 Definition of the tables

The tabulated rates are the zero-drift limit of Pinto & Galli (2008, eq. 8):

```math
\langle\sigma v\rangle = \frac{4}{3}\sqrt{\frac{8 k_\mathrm{B} T}{\pi\mu}}\;
\frac{1}{2 (k_\mathrm{B} T)^3}
\int_0^\infty \sigma_\mathrm{mt}(E)\, E^2\, e^{-E / k_\mathrm{B} T}\, dE ,
```

where $`\sigma_\mathrm{mt}`$ is the momentum-transfer cross section, $`E`$ the
centre-of-mass energy and μ the reduced mass.

- **Constants:** $`k_\mathrm{B}`$ = 1.380649 × 10⁻¹⁶ erg K⁻¹;
  1 eV = 1.602176634 × 10⁻¹² erg; $`m_\mathrm{e}`$ = 9.109383714 × 10⁻²⁸ g;
  $`m_\mathrm{u}`$ = 1.66053906892 × 10⁻²⁴ g (the run time multiplies the
  catalog masses by its 10-digit value; §9.2);
  $`a_0`$ = 5.29177210544 × 10⁻⁹ cm, and atomic units of area are $`a_0^2`$.
- **Masses** (atomic mass units, `species_catalog.h`): H 1.00783, H₂ 2.01565,
  He 4.0026, H⁺ 1.00728, H₃⁺ 3.02293, HCO⁺ 29.00219, C⁺ 11.99945.

Table 9.2: cross sections of the tabulated pairs, their energy ranges, and the
interpolation inside and the extension outside each range.

| Pair | Cross section | Range | Interpolation; outside the range |
|---|---|---|---|
| e–H | Dalgarno, Yan & Liu (1999, Fig. 1b), as the solid curve of Pinto & Galli (2008, Fig. 14) | 10⁻³–10³ eV | log–log; constant below (zero-energy limit), power law of the last interval above |
| e–H₂ | IST-Lisbon database on LXCat (Alves 2014), ELASTIC, set of Baghel, Marques & Alves (2026) | 0–10⁴ eV | linear; zero above the last energy (as the database prescribes) |
| e–He | IST-Lisbon database on LXCat (Alves 2014), ELASTIC, set of Alves et al. (2013) and Santos et al. (2014) | 0–10³ eV | as e–H₂ |
| H⁺–H | Schultz et al. (2008, Fig. 8 data); below 10² eV Glassgold, Krstić & Schultz (2005) | 10⁻⁴–10⁶ eV (c.m.) | log–log; σ ∝ E^−1/2 below, joined to the first point |
| H⁺–H₂ | Krstić & Schultz (1999a, 1999c), as the solid curve of Pinto & Galli (2008, Fig. 6) | 0.10–76 eV | log–log; 1.05 × 10⁻¹⁵ (E/eV)^−0.531 cm² below (Pinto & Galli 2008), power law of the last interval above |
| H⁺–He | Krstić & Schultz (1999a, 1999b), as the solid curve of Pinto & Galli (2008, Fig. 16) | 0.099–90 eV | log–log; Langevin cross section $`2.41\pi\sqrt{\alpha q_\mathrm{e}^2 / (2E)}`$ below, power law of the last interval above |
| H₃⁺–H₂ | Phelps (1990), as the solid curve of Pinto & Galli (2008, Fig. 4) (c.m. energy) | 0.040–4 × 10³ eV | log–log; 1.62 × 10⁻¹⁵ (E/eV)^−0.507 cm² below (Pinto & Galli 2008), power law of the last interval above |
| HCO⁺–H₂ | Flower (2000a, erratum 2000b), the computed points of Pinto & Galli (2008, Fig. 2) | 8.6 × 10⁻⁴–0.60 eV | σ linear in log E; σ ∝ E^−1/2 below; above, the power law fitted (least squares, log–log) to the points of the last decade |
| C⁺–H | Flower & Pineau des Forêts (1995), as the solid curve of Pinto & Galli (2008, Fig. 10) | 10⁻⁵–10 eV | log–log; σ ∝ E^−1/2 below, power law of the last interval above |

Notes on the sources:

- The curves of Pinto & Galli (2008) are read from the vector paths of the
  figures.
- The Schultz et al. (2008) table gives energies to 3 digits; rows that round
  to the same energy are averaged.
- Pinto & Galli (2008) call the H⁺–H₂ calculation fully quantal (§3.3). They
  call the H⁺–He calculation semiclassical in §5.1 and fully quantal in the
  caption of their Fig. 16.

### 9.3.2 Construction and evaluation of the tables

- **Integration:** trapezoidal rule in ln E from 10⁻⁷ kT to 80 kT, 40001
  points.
- **Grid:** log₁₀(T/K) = 0, 0.01, …, 6 (601 points); values written to 8
  significant digits.
- **Run time:** `mt_rate` interpolates linearly in (log T, log ⟨σv⟩).
  - Below 1 K: ⟨σv⟩ ∝ $`T^{1/2}`$ for electrons, constant for ions.
  - Above 10⁶ K: the power law of the last interval.
  - T ≤ 0 or non-finite T gives NaN.

ARCHE carries only the rate tables derived from these cross sections. The
cross-section data themselves are not included; in particular, the LXCat
sets are not redistributed, following the terms of use of LXCat.

---

## 9.4 Implementation

### 9.4.1 Numerical form

Two exact rearrangements remove the cancellations of the expressions in §9.1.

- **$`\sigma_\mathrm{H}`$.** Charge neutrality gives $`\sum_\nu h_\nu = 0`$ for
  $`h_\nu = (c/B) q_\nu n_\nu`$, so
  $`\sigma_\mathrm{H} = \sum_\nu h_\nu (r_\nu - w)`$ for any constant $`w`$, with
  $`r_\nu = 1/(1 + \beta_\nu^2)`$.
  - $`w = 0`$ is the expression of §9.1. Its terms cancel when every
    $`|\beta_\nu| \ll 1`$, for example at high density.
  - $`w = 1`$ gives $`-\sum_\nu p_\nu \beta_\nu`$. Its terms cancel when every
    $`|\beta_\nu| \gg 1`$, for example at low density or in strong fields.
  - ARCHE takes $`w`$ as the median of $`r_\nu`$ weighted by $`|h_\nu|`$. A weighted
    median minimizes $`\sum_\nu |h_\nu|\,|r_\nu - w|`$, which bounds the rounding
    error of the sum.
  - $`r_\nu - w`$ is formed as $`(1 - w) - (1 - r_\nu)`$ when $`w > 1/2`$, with
    $`1 - r_\nu = \beta_\nu^2/(1 + \beta_\nu^2)`$ evaluated directly, so
    $`\beta_\nu^2`$ below the double-precision epsilon is not lost.
- **Ambipolar numerator.**
  $`\sigma_\mathrm{O}\sigma_\mathrm{P} - \sigma_\mathrm{P}^2 - \sigma_\mathrm{H}^2`$
  equals the Lagrange-identity sum
  $`\tfrac{1}{2}\sum_{ij} p_i p_j (\beta_i - \beta_j)^2 = \sigma_\mathrm{P}^2\,\mathrm{Var}_p(\beta)`$,
  where $`\mathrm{Var}_p`$ is the $`p`$-weighted variance of β with mean
  $`\langle\beta\rangle_p = -\sigma_\mathrm{H}/\sigma_\mathrm{P}`$. Hence

  $`\displaystyle \eta_\mathrm{A} = \eta_\mathrm{O}\,\frac{\mathrm{Var}_p(\beta)}{1 + \langle\beta\rangle_p^2} .`$

  $`\mathrm{Var}_p`$ is summed about $`\langle\beta\rangle_p`$, so every term is
  non-negative.
- **Hall diffusivity.** With $`\sigma_\mathrm{H} = -\sigma_\mathrm{P}\langle\beta\rangle_p`$,

  $`\displaystyle \eta_\mathrm{H} = -\frac{c^2}{4\pi}\,\frac{\langle\beta\rangle_p}{\sigma_\mathrm{P}\,(1 + \langle\beta\rangle_p^2)} ,`$

  which does not form $`\sigma_\mathrm{P}^2`$ and so cannot overflow there.
  Combined with the other two,
  $`(\eta_\mathrm{O} + \eta_\mathrm{A})^2 + \eta_\mathrm{H}^2 = (c^2/4\pi)^2/(\sigma_\mathrm{P}^2 + \sigma_\mathrm{H}^2)`$.

### 9.4.2 Inputs and special values

- Abundances below zero count as zero.
- All three values are quiet NaN unless $`n_\mathrm{H}`$ and $`T`$ are positive and
  finite and $`B`$ is non-negative and finite. They are also NaN when charged
  particles are present but none of H, H₂ and He is, since there is then no
  collision time.
- With no charged particle (σ_O = 0), η_O = +∞, η_A = +∞ for B > 0 and
  η_H = 0. With no charged particle σ_H / (σ_P² + σ_H²) is 0/0 and the sign of
  the Hall term has no preferred value, so 0 is a convention, not a limit: as
  the charge density goes to zero $`|\eta_\mathrm{H}| \to \infty`$ with an undetermined sign.
- η_A = η_H = 0 for B = 0: by charge neutrality σ_H → 0 as B → 0, while
  σ_P → σ_O.
- η_H = 0 also if σ_P underflows to 0 for B > 0 (η_A = +∞ there).

### 9.4.3 Accuracy of the input abundances

The chemistry integrator controls each abundance only down to the absolute
tolerance `ChemParams::atol` (default 10⁻¹⁴, as an abundance per H nucleus).
An abundance below `atol` follows the network qualitatively but is not
error-controlled. The diffusivities inherit this when all the charged
particles that set them lie below `atol`.

Where the charged particles fall below `atol`, as can happen in dense gas
without ionization sources, η_A is sensitive to
`atol`, while η_O, which then exceeds η_A, is not. Lower `atol` before
relying on η_A there.

---

## References

Alves (2014); Alves et al. (2013); Baghel et al. (2026); Dalgarno et al.
(1999); Flower (2000a, 2000b); Flower & Pineau (1995); Glassgold et al.
(2005); Krstić & Schultz (1999a, 1999b, 1999c); Nakano & Umebayashi (1986);
Nakauchi et al. (2021, N21); Osterbrock (1961); Phelps (1990); Pinto & Galli
(2008); Santos et al. (2014); Schultz et al. (2008); Wardle & Ng (1999). Full
entries are in [references.md](references.md).
