[← 4. Metal network](04_metal_network.md) · [Contents](README.md) · [6. Cooling and heating →](06_cooling_heating.md)

# 5. Dust grains

The metal models carry dust grains of the composition of Pollack et al.
(1994), with an MRN-type size distribution, five charge states and 21
grain-surface species. The grains enter the chemistry through 148
grain-surface reactions and 150 charging reactions (Tables 5.1 and 5.2), the
thermal balance
through their opacity and their energy exchange with the gas (Chapter 6),
and the composition through their evaporation, which returns the depleted
metals to the gas. The model follows Nakauchi, Omukai & Susa (2021,
hereafter N21, §2 and Appendix B). Every grain reaction corresponds to a
reaction of N21 (Tables 5.1 and 5.2).

The primordial models have no grains. Source code: `cooling/grain.h`,
`models/metal_grain/reaction_metal_grain_{surface,charge}.h`,
`models/metal_grain/reaction_metal.h`, `solve/grain_evaporation.h`,
`models/metal_grain/reactions.h` and `core/species_index.h`.

Notation local to this chapter: $`a`$ [cm] is a grain radius; $`n(a)`$ the size
distribution; $`y_\mathrm{gr}`$ the number of grains per H nucleus;
$`T_\mathrm{gr}`$ [K] the grain temperature (Chapter 6, §6.1.7); X(g), X(p)
and X(c) denote a gas-phase, physisorbed and chemisorbed species;
$`E_\mathrm{bare}`$ and $`E_\mathrm{ice}`$ [K] are binding energies on bare and
icy surfaces, in units of $`k_\mathrm{B}`$; $`\nu_0 = 10^{12}`$ s⁻¹ is the
oscillation frequency of an adsorbed species; Δ [Å] is the width of an
energy barrier; $`Z`$ is the metallicity in units of $`Z_\odot`$;
$`\zeta_\mathrm{CR}`$ [s⁻¹] is the ionization rate of Chapter 7; the masses
$`m_X`$ are the catalog masses times $`m_\mathrm{u}`$
([README](README.md), §4). "Surface row $`n`$" is reaction $`n`$ of the
grain-surface table (Table 5.1); "network row $`n`$" is the reaction numbered
$`n`$ in the reaction table of the network, which holds 821 reactions numbered
up to 990. A grain-surface coefficient $`k`$ enters the rate per H nucleus as
$`k\, n_\mathrm{H}^{\,m}\, y_\mathrm{X}\, y_\mathrm{Y}`$, with $`m`$ = 0 for one
surface reactant (desorption and surface rows 117, 120), $`m`$ = 1 for
adsorption and for two surface reactants, and $`m`$ = 2 for a gas-phase atom
with a surface atom (surface rows 118, 121, 122, 125, 126); the units of $`k`$
are s⁻¹, cm³ s⁻¹ and cm⁶ s⁻¹.

---

## 5.1 Governing equations

### 5.1.1 Dust model

**Composition and depletion.** The dust follows the model of Pollack et al.
(1994; N21, §2). Below the evaporation temperature of water ice, 72%
of C, 46% of O, 98% of Mg and all Na and K are locked in the dust (N21, §2);
the gas-phase fractions are 0.28, 0.54 and 0.02 for C, O and Mg
(defaults). The solar abundances $`y_\mathrm{C} = 2.69\times10^{-4}`$,
$`y_\mathrm{O} = 4.90\times10^{-4}`$, $`y_\mathrm{Na} = 1.74\times10^{-6}`$,
$`y_\mathrm{Mg} = 3.98\times10^{-5}`$ and $`y_\mathrm{K} = 1.07\times10^{-7}`$
(Asplund et al. 2009; N21, §2) all scale with $`Z`$.

**Grain volume.** The volume of the dust per unit gas mass at $`Z_\odot`$ is

```math
V(\rho, T_\mathrm{gr}) = \left(0.78 - 0.46\,x_\mathrm{tr}\right) x_\mathrm{ir}
 + 7.19\,x_\mathrm{ol} + 2.16\,x_\mathrm{pyr} + 1.18\,x_\mathrm{tr}
 + 23.53\,x_\mathrm{ro} + 6.02\,x_\mathrm{vo} + 12.93\,x_\mathrm{ice}
\quad [10^{-4}\ \mathrm{cm^3\ g^{-1}}],
```

```math
x_k = \tfrac{1}{2}\left\{\tanh\!\left[40\left(1 - T_\mathrm{gr}/T_k\right)\right] + 1\right\}
 = \left\{1 + \exp\!\left[80\left(T_\mathrm{gr}/T_k - 1\right)\right]\right\}^{-1},
```

where $`T_k`$ [K] are the evaporation temperatures of metallic iron (ir),
olivine (ol), orthopyroxene (pyr), troilite (tr), refractory organics (ro),
volatile organics (vo) and water ice (ice). $`T_\mathrm{vo} = 275`$ K,
$`T_\mathrm{ro} = 425`$ K and $`T_\mathrm{tr} = 680`$ K are constants; $`T_\mathrm{ice}`$,
$`T_\mathrm{ir}`$, $`T_\mathrm{pyr}`$ and $`T_\mathrm{ol}`$ are interpolated
linearly in $`\log_{10}\rho`$ from an eight-point table at
$`\rho = 10^{-18}`$–$`10^{-4}`$ g cm⁻³ (109–244 K for water ice, 835–1908 K
for iron, 920–1621 K for orthopyroxene, 929–1774 K for olivine) and held at
the end values outside it (Pollack et al. 1994, Table 3). The water-ice row and
the organics are the accretion-disk values of that table, while the
coefficients of $`V`$ are the molecular-cloud mass fractions of its Table 2
divided by the bulk densities. $`V(\rho, 0) = 5.333\times10^{-3}`$ cm³ g⁻¹, the constant
by which the grain number is normalized. $`x_k`$ is evaluated in the second form,
which does not lose precision where the step is small. The dust has evaporated
where $`V(\rho, T_\mathrm{gr})/V(\rho, 0) < 10^{-18}`$; there
$`V = \kappa_\mathrm{gr} = 0`$. $`V`$ is the
$`f_\mathrm{gr}/\rho_\mathrm{gr}`$ of Chapter 6 (§6.1.7).

**Bulk density.** Each term of $`V`$ is the volume $`V_k x_k`$ of one component.
With the bulk densities $`\rho_k`$ of the components (Semenov et al. 2003,
Table 1, after Pollack et al. 1994: iron 7.87, olivine 3.49, orthopyroxene
3.40, troilite 4.83, refractory organics 1.50, volatile organics 1.00 and
water ice 0.92 g cm⁻³), the dust mass at $`T_\mathrm{gr} \to 0`$ is
$`9.39\times10^{-3}`$ per gram of gas, the dust-to-gas mass ratio
$`9.4\times10^{-3}`$ of N21 (§2). The mean bulk density of the grains,

```math
\rho_\mathrm{dust}(\rho, T_\mathrm{gr}) = \frac{\sum_k \rho_k V_k x_k}{\sum_k V_k x_k} ,
```

is 1.76 g cm⁻³ with every component, 2.03 g cm⁻³ without the ice, and 3.75
and 3.81 g cm⁻³ once the organics (425 K) and the troilite (680 K) have
evaporated. The iron term gains, when the troilite evaporates, the iron of the
troilite ($`1.18\times10^{-4} \times 4.83 \times 55.85/87.91/7.87 = 0.46\times10^{-4}`$).
The grain–grain rates of §5.1.3 take the grain masses from $`\rho_\mathrm{dust}`$.

**Size distribution.** The grains follow the broken power law of N21 (§2,
after Mathis, Rumpl & Nordsieck 1977),

```math
n(a) \propto
\begin{cases}
(a/a_\mathrm{mid})^{-3.5}, & a_\mathrm{min} \le a \le a_\mathrm{mid}, \\
(a/a_\mathrm{mid})^{-5.5}, & a_\mathrm{mid} \le a \le a_\mathrm{max},
\end{cases}
\qquad a_\mathrm{min} = 5\times10^{-7},\ a_\mathrm{mid} = 10^{-4},\ a_\mathrm{max} = 5\times10^{-4}\ \mathrm{cm},
```

averaged over 15 and 5 bins equally spaced in $`\ln a`$ in the two segments
(N21, §2). The grain abundance is

```math
y_\mathrm{gr} = \frac{Z\, V(\rho, 0)\,(1 + 4y_\mathrm{He})\, m_\mathrm{p}}{\langle \tfrac{4\pi}{3} a^3 \rangle}
= 2.6\times10^{-10}\, Z ,
```

and $`y_\mathrm{gr}\langle\pi a^2\rangle = 9.65\times10^{-22}\,Z`$ cm².  Here $`y_\mathrm{He}`$ is the reference
8.33 × 10⁻², with either choice of the mass per H nucleus: $`Z`$ fixes the
dust per H nucleus, and $`V`$ and $`\kappa_\mathrm{gr}`$ are per gram of gas of
the reference composition (with `Composition`, the per-gram dust of a cell is
larger by $`(1 + 4y_\mathrm{He})\,m_\mathrm{p}/m_\mathrm{H}`$; docs/parameters.md,
Mass per H nucleus).

**Opacity.** The Planck mean opacity of the dust at $`Z_\odot`$,
$`\kappa_\mathrm{gr}(\rho, T_\mathrm{gr})`$ [cm² g⁻¹], is a fifth-order
polynomial in $`T_\mathrm{gr}`$ in each of five temperature ranges, joined by
the steps $`x_k`$ at $`T_\mathrm{ice}`$, $`T_\mathrm{vo}`$, $`T_\mathrm{ro}`$,
$`T_\mathrm{tr}`$ and $`\min[\max(T_\mathrm{ir}, T_\mathrm{pyr}), \max(T_\mathrm{pyr}, T_\mathrm{ol})]`$. The polynomials are those of
Semenov et al. (2003; N21, §2), whose opacities cover 5 K to 10⁴ K (their
abstract and §4).

Below 5 K the opacity continues the value at 5 K as $`T_\mathrm{gr}^2`$:

```math
\kappa_\mathrm{gr}(\rho, T_\mathrm{gr}) = \kappa_\mathrm{gr}(\rho, 5\ \mathrm{K})
\left(\frac{T_\mathrm{gr}}{5\ \mathrm{K}}\right)^2 , \qquad T_\mathrm{gr} < 5\ \mathrm{K} .
```

An absorption coefficient $`\kappa_\nu \propto \nu^\beta`$ has a Planck mean
$`\propto T^\beta`$. A grain small against the wavelength absorbs with a cross
section $`\propto \nu\, \mathrm{Im}[(\epsilon - 1)/(\epsilon + 2)]`$, and a
dielectric function with $`\mathrm{Im}\,\epsilon \propto \nu`$ at low frequency
gives $`\beta = 2`$. The exponent is an assumption: the polynomial has
$`d\ln\kappa_\mathrm{gr}/d\ln T = 2.34`$ at 5 K, and continuing with that
slope instead would give a value 0.088 dex lower at 2.725 K. The polynomial
of the lowest range, continued below 5 K, would lie 0.148 dex below the
$`T^2`$ form at 2.725 K and be negative below 1.21 K. The grains are below
5 K only where the CMB is near or below 5 K ($`T_\mathrm{rad} = 5`$ K at
$`z = 0.835`$).

Chapter 6 (§6.1.7) gives
how $`\kappa_\mathrm{gr}`$ and $`V`$ enter the continuum cooling and the grain
temperature.

### 5.1.2 Grain-surface reactions

The rate coefficients follow N21 (Appendix B, eqs. B1–B19) in the forms
below. The grain cross section per H nucleus,
$`y_\mathrm{gr}\langle\sigma_\mathrm{gr}\rangle`$ of N21, is

```math
\alpha_\mathrm{gr} = 10^{-21}\ \mathrm{cm^2}\ Z\, \frac{V(\rho, T_\mathrm{gr})}{V(\rho, 2.725\ \mathrm{K})} .
```

The number 10⁻²¹ cm² is the geometric cross section of the N21 grain model,
rounded. The whole size distribution of §5.1.1 (N21, eq. 11, p. 3396, taken as
the number of grains per size) has $`\langle a^2\rangle = 4.7\,a_\mathrm{min}^2`$
and $`\pi\langle a^2\rangle = 3.7\times10^{-12}`$ cm²; times the grain fraction
$`y_\mathrm{gr} = 2.6\times10^{-10}\,Z`$ (N21, p. 3403) this is the
$`9.65\times10^{-22}\,Z`$ cm² of §5.1.1, and 10⁻²¹ is 3.6 % larger. N21 gives no
numerical value of $`\sigma_\mathrm{gr}`$; the rounding is ours.
$`\alpha_\mathrm{gr}`$ enters the surface chemistry only (adsorption, eq. B1, and
the number of adsorption sites below); the gas–dust energy exchange of Chapter 6
uses its own coefficient.

Hollenbach & McKee (1979, hereafter HM79, eq. 3.8, p. 564) and Omukai (2000,
hereafter O00, Table 1, reaction 23) instead give the H₂ formation rate as a
coefficient fitted to the observed rate of the Galaxy,
$`3\times10^{-17}\,T_2^{1/2}`$ and $`6.0\times10^{-17}\,(T/300)^{1/2}`$ cm³ s⁻¹
(times $`f_a`$ and the sticking probability; $`T_2 = T/100`$ K). With
$`\tfrac12\alpha_\mathrm{gr} S v_\mathrm{H}`$ and $`S = 1`$, the ARCHE form is
7.25×10⁻¹⁸ $`T^{1/2}Z`$ cm³ s⁻¹, 2.4 times the HM79 coefficient and 2.1 times
that of O00 at $`Z = 1`$. Read in the same way, with $`f_a = 1`$, the two
coefficients correspond to 4.1×10⁻²² and 4.8×10⁻²² cm² per H nucleus. For O00
the difference is not one of the size distribution: the cross section per grain
volume of its distribution (8.11×10⁴ cm⁻¹, Chapter 6, §6.1.7) with the
$`V(\rho, 0)`$ of §5.1.1 gives 9.6×10⁻²² cm², as for N21. It lies in the H₂
formation coefficient, which is half of what that cross section gives when every
H atom that sticks forms H₂.

The adsorption-site density in the full network is
$`n_\mathrm{s} = 4\alpha_\mathrm{gr} n_\mathrm{H}/d_\mathrm{pp}^2`$ in cm⁻³:
the grain surface, four times the geometric cross-section, divided by the
area of one site, with the site spacing $`d_\mathrm{pp} = 3\times10^{-8}`$ cm
(N21, p. 3414 below eq. B5, with the cross-section of eq. B1, p. 3412).
The sites therefore follow $`Z V/V_0`$ through the same cross-section as
adsorption, so that the coverages below compare the adsorbed amounts with
the surface they adsorb on. The factor $`V/V_0`$ follows N21's assumption
that grains evaporate keeping the MRN distribution (p. 3410); geometric
shrinkage at a fixed grain number would give $`\sigma \propto (V/V_0)^{2/3}`$.
For cold solar grains ($`Z = 1`$, $`V = V_0`$),
$`n_\mathrm{s} = 4\times10^{-5}\,n_\mathrm{H}/9`$ cm⁻³, the normalization of
Esplugues et al. (2016, p. A52-3, eq. 4) and Hocuk et al. (2016, p. 2602,
eq. A3). With no sites all grain-surface coefficients are zero.

The surface fractions are $`f_\mathrm{ice} = \min(n[\mathrm{H_2O(p)}]/n_\mathrm{s}, 1)`$, $`f_\mathrm{bare} = 1 - f_\mathrm{ice}`$
(N21, eq. B8), $`f_\mathrm{chem} = (n[\mathrm{H(c)}] + n[\mathrm{D(c)}])/n_\mathrm{s}`$
(eq. B5) and the H₂-ice fraction $`f_\mathrm{H_2,ice} = \min(n[\mathrm{H_2(p)}]/n_\mathrm{s}, 1)`$.
Chemisorption needs an empty site, a fraction
$`f_\mathrm{empty} = \max(0, 1 - f_\mathrm{chem})`$ of the sites (the
$`1 - f_\mathrm{chem}`$ of eqs. B4 and B6). A site holds one H or D atom, but
$`n_\mathrm{s}`$ follows $`V/V_0`$ while the chemisorbed atoms do not, so
$`f_\mathrm{chem}`$ exceeds 1 when the grains shrink faster than H(c) and D(c)
leave, at trial states of the solver, or in a state given by the caller. No atom is then chemisorbed, and the
excess leaves by desorption and by the reactions with H(c) and D(c) below.

**Adsorption** (surface rows 1–21; N21 eq. B1):

```math
k_\mathrm{ads}(\mathrm{X}) = \alpha_\mathrm{gr}\, S(T, T_\mathrm{gr})\, v_\mathrm{X}
\quad [\mathrm{cm^3\ s^{-1}}],
\qquad v_\mathrm{X} = \sqrt{\frac{8k_\mathrm{B}T}{\pi m_\mathrm{X}}},
\qquad
S = \left[1 + 0.04\,(T + T_\mathrm{gr})^{1/2} + 2\times10^{-3}\,T + 8\times10^{-6}\,T^2\right]^{-1},
```

with $`T`$ and $`T_\mathrm{gr}`$ in K: the sticking probability of Hollenbach &
McKee (1979) as written by N21 (eq. B2). Direct chemisorption of H (surface
row 2) multiplies $`k_\mathrm{ads}`$ by

```math
P_\mathrm{chem} = e^{-E_\mathrm{act}/T} + \exp\!\left[-\frac{2\Delta}{\hbar}\left(2 m k_\mathrm{B} E_\mathrm{act}\right)^{1/2}\right]
```

and $`f_\mathrm{empty}`$ (N21, eqs. B3–B4), with $`E_\mathrm{act} = 1000`$ K
(Hocuk et al. 2016, Table C4), $`\Delta = 1`$ Å and $`m`$ the mass of the
incoming atom. The second term is tunnelling through a rectangular barrier of
width $`\Delta`$ (Hocuk et al. 2016, eq. A7, with 1 Å). The first uses the gas
temperature: the atom arrives with the kinetic energy of the gas, and the
fraction of a Maxwellian flux onto the surface whose energy normal to it
exceeds $`E_\mathrm{act}`$ is $`e^{-E_\mathrm{act}/T}`$ (as in Esplugues et
al. 2016, eq. A.3). An atom that has come to the grain temperature is
physisorbed and reaches a chemisorption site through rows 117 and 120 at
$`T_\mathrm{gr}`$ (below). N21 (eq. B3) write $`T_\mathrm{gr}`$ and
$`\Delta \sim 3`$ Å; 3 Å is the distance between the physisorption and
chemisorption sites in the mobility $`\alpha_\mathrm{pc}`$ below (Esplugues
et al. 2016, eq. A.8), and neither Esplugues et al. (2016) nor Hocuk et al.
(2016) give it as the width of this barrier. For H the tunnelling term is
$`2.5\times10^{-6}`$, and it exceeds the thermal term only below $`T = 78`$ K,
so the width matters only there.

**Physisorbed to chemisorbed** (surface rows 117 and 120; N21, eqs. B6–B7,
after Cazaux & Tielens 2010):

```math
k_\mathrm{pc} = \alpha_\mathrm{pc} f_\mathrm{empty},
\qquad
\alpha_\mathrm{pc} = \nu_0\left[8\sqrt{\pi T_\mathrm{gr}}\,
 \frac{\sqrt{E_\mathrm{c} - E_\mathrm{p}}}{E_\mathrm{c} - E_\mathrm{s}}\,
 e^{-2\Delta\sqrt{2 m k_\mathrm{B}(E_\mathrm{p} - E_\mathrm{s})}/\hbar}
 + 4\sqrt{\frac{E_\mathrm{p} - E_\mathrm{s}}{E_\mathrm{c} - E_\mathrm{s}}}\,
 e^{-(E_\mathrm{p} - E_\mathrm{s})/T_\mathrm{gr}}\right]
\quad [\mathrm{s^{-1}}],
```

with $`E_\mathrm{c} = 10^4`$ K, $`E_\mathrm{p} = 500`$ K (H) or 558 K (D),
$`E_\mathrm{s} = 200`$ K, $`\Delta = 3`$ Å and $`m`$ the mass of H or D.

**Thermal desorption** (surface rows 22–42; N21 eq. B9):

```math
k_\mathrm{des}(\mathrm{X}) = \nu_0\left[f_\mathrm{bare}\, e^{-E_\mathrm{bare}/T_\mathrm{gr}}
 + f_\mathrm{ice}\, e^{-E_\mathrm{ice}/T_\mathrm{gr}}\right]
\quad [\mathrm{s^{-1}}],
```

with the binding energies of Esplugues et al. (2019, Table A3) and, for D and
HD, Thi et al. (2020) (N21, Appendix B); species without an ice value use
$`E_\mathrm{bare}`$ alone. For H₂ and HD the bracket is weighted by
$`1 - f_\mathrm{H_2,ice}`$ and the term $`f_\mathrm{H_2,ice}\,e^{-E_\mathrm{H_2-H_2}/T_\mathrm{gr}}`$
is added, with $`E_\mathrm{H_2-H_2} = 100`$ K for H₂ (N21, §B1.2, after Nakano
1971) and 158 K for HD. Chemisorbed H and D desorb with $`E = 10^4`$ K.

**Two-body reactions** (surface rows 43–116; N21 eqs. B10–B16):

```math
k_\mathrm{2body}(\mathrm{X}, \mathrm{Y}) = \frac{\nu_0}{n_\mathrm{s}}\,
 P_\mathrm{react}\left[P_\mathrm{bare}\,\delta_\mathrm{bare} + P_\mathrm{ice}\,\delta_\mathrm{ice}\right]
\quad [\mathrm{cm^3\ s^{-1}}],
\qquad
P_\mathrm{bare} = f_\mathrm{bare}\left[e^{-2E_\mathrm{bare,X}/3T_\mathrm{gr}} + e^{-2E_\mathrm{bare,Y}/3T_\mathrm{gr}}\right],
```

and $`P_\mathrm{ice}`$ likewise with $`f_\mathrm{ice}`$ and $`E_\mathrm{ice}`$.
$`\delta_\mathrm{bare}`$ and $`\delta_\mathrm{ice}`$ are the fractions of the
products that desorb from bare and icy surfaces, or one minus them for a row
whose products stay on the grain (Esplugues et al. 2019, Table A4; N21,
Appendix B). For reactions with an activation barrier
$`E_\mathrm{act}`$,

```math
P_\mathrm{react} = \frac{P_\mathrm{cross}}{P_\mathrm{cross} + P_\mathrm{bare} + P_\mathrm{ice}},
\qquad
P_\mathrm{cross} = \max\!\left[e^{-E_\mathrm{act}/T_\mathrm{gr}},
 \ e^{-2\Delta\sqrt{2 m_\mathrm{red}k_\mathrm{B}E_\mathrm{act}}/\hbar}\right],
\qquad \Delta = 1\ \text{Å},
```

and $`P_\mathrm{react} = 1`$ otherwise. For O(p) + CO(p) → CO₂ (surface rows
57 and 73), $`E_\mathrm{act} = 650`$ K (Esplugues et al. 2019, Table A4).
Reactions of two identical reactants are divided by 2.

**H₂ and HD formation with gas-phase or chemisorbed partners** (surface
rows 118, 119 and 121–126; N21 eqs. B17–B19): $`k = k_\mathrm{ads}\,P_\mathrm{chem}/n_\mathrm{s}`$
[cm⁶ s⁻¹] for a gas-phase atom hitting a chemisorbed one, $`k = \alpha_\mathrm{pc}/n_\mathrm{s}`$ [cm³ s⁻¹] for a
physisorbed atom moving onto a chemisorbed one, and $`k = k_\mathrm{ads}/n_\mathrm{s}`$ [cm⁶ s⁻¹] for a gas-phase atom hitting a
physisorbed one.

**Closed forms.** The closed rates of H₂ and HD formation (N21, eqs. B23–B24
and B28–B29) are

```math
k_\mathrm{gr}(\mathrm{H_2}) = \tfrac{1}{2} k_\mathrm{ads}(\mathrm{H})\left[1 + \frac{k_\mathrm{des}(\mathrm{H_p})}{\alpha_\mathrm{pc}(\mathrm{H})}\right]^{-1},
\qquad
k_\mathrm{gr}(\mathrm{HD}) = k_\mathrm{ads}(\mathrm{D})\left[1 + \frac{k_\mathrm{des}(\mathrm{D_p})}{\alpha_\mathrm{pc}(\mathrm{D})}\right]^{-1}
\quad [\mathrm{cm^3\ s^{-1}}],
```

where $`k_\mathrm{des}`$ is the bare-surface desorption, $`\alpha_\mathrm{pc}`$ the
mobility above, and $`k_\mathrm{ads}(\mathrm{D})`$ is evaluated with the mass of D (D itself is not
adsorbed in the surface rows). They are not grain-table rows.

**H₂ and HD formation rates.** The H and D atoms that stick to grains without
desorbing again arrive at the rates (per H nucleus)

```math
\Phi_\mathrm{H} = 2 k_\mathrm{gr}(\mathrm{H_2})\, y_\mathrm{H}\, n_\mathrm{H},
\qquad
\Phi_\mathrm{D} = k_\mathrm{gr}(\mathrm{HD})\, y_\mathrm{D}\, n_\mathrm{H}
\quad [\mathrm{s^{-1}}]
```

(N21, eqs. B20, B25). The atoms fill the chemisorption sites through
H(p) → H(c) and D(p) → D(c), and the sites are emptied by H(p) + H(c) → H₂,
H(p) + D(c) → HD and D(p) + H(c) → HD. In steady state the fractions of the
sites holding H and D are
$`\theta_\mathrm{H} = \Phi_\mathrm{H}^2/Q`$ and
$`\theta_\mathrm{D} = \Phi_\mathrm{D}(\Phi_\mathrm{H} + \Phi_\mathrm{D})/Q`$ with
$`Q = 2\Phi_\mathrm{H}^2 + 2\Phi_\mathrm{H}\Phi_\mathrm{D} + \Phi_\mathrm{D}^2`$ [s⁻²].
This steady state is solved without assuming that D atoms are rare; N21 give
the limit of rare D atoms (eqs. B21–B29). The formation rates are

```math
R(\mathrm{H_2}) = \frac{\Phi_\mathrm{H}^3}{Q},
\qquad
R(\mathrm{HD}) = \frac{\Phi_\mathrm{H}\Phi_\mathrm{D}(2\Phi_\mathrm{H} + \Phi_\mathrm{D})}{Q}
\quad [\mathrm{s^{-1}}].
```

When D atoms are much rarer than H atoms ($`\Phi_\mathrm{D} \ll \Phi_\mathrm{H}`$),
half the chemisorption sites hold H and the rates reduce to
$`k_\mathrm{gr}(\mathrm{H_2})\, y_\mathrm{H}\, n_\mathrm{H}`$ and
$`k_\mathrm{gr}(\mathrm{HD})\, y_\mathrm{D}\, n_\mathrm{H}`$ (N21, eqs. B21–B22,
B26–B27); the relative corrections are $`-r`$ and $`-r/2`$ with
$`r = \Phi_\mathrm{D}/\Phi_\mathrm{H}`$. When the gas holds few H atoms the
chemisorbed H is not replenished, and HD formation is limited by the supply of
H: $`R(\mathrm{HD}) \le \min(\Phi_\mathrm{H}, \Phi_\mathrm{D})`$, and
$`R(\mathrm{HD}) \to \Phi_\mathrm{H} \to 0`$ as $`y_\mathrm{H} \to 0`$. Every H atom
that sticks returns as H₂ or HD: $`2R(\mathrm{H_2}) + R(\mathrm{HD}) = \Phi_\mathrm{H}`$.
The D(p) balance is that of N21 (eq. B25), and D₂ formation is not included
(D₂ is not a species); both matter only where $`r \gtrsim 1`$.

$`R(\mathrm{HD})`$ is the rate of network row 144 (H + D → HD). In the minimal
metal network $`R(\mathrm{H_2})`$ is the rate of network row 23 (2H → H₂ on
grains) and of the grain H₂ formation heat; in `Nakauchi2021` row 23 has
coefficient 0, H₂ forms through the surface rows, and $`\Phi_\mathrm{H}`$ enters
row 144 only.

**Cosmic-ray desorption** (surface rows 131–151). For each species of rows
22–42,

```math
k_\mathrm{CR}(\mathrm{X}) = \left[3.16\times10^{-19}\, k_\mathrm{des}(\mathrm{X}; T_\mathrm{cr}) + 2.07\times10^{-16}\ \mathrm{s^{-1}}\right]
\frac{\zeta_\mathrm{CR}}{1.36\times10^{-17}\ \mathrm{s^{-1}}}
\quad [\mathrm{s^{-1}}],
```

where $`k_\mathrm{des}(\mathrm{X}; T_\mathrm{cr})`$ is the thermal desorption
rate at $`T_\mathrm{cr}`$ (default 70 K, runtime parameter `METAL_T_CR_DES`). The first term is the
cosmic-ray heating of the grains of Hasegawa & Herbst (1993); the second,
the same for every species, is the desorption by cosmic-ray-induced UV
photons (Hocuk et al. 2016; N21, §B1.2).

### 5.1.3 Grain charging

The grains carry the charges 0, ±1 and ±2 (N21, §B3); the five charge states
are written Gr, Gr⁺, Gr²⁺, Gr⁻ and Gr²⁻. The rate coefficients
are averaged over the size distribution with the bins of §5.1.1.

**Gas–grain collisions** (network rows 841–982; N21 eqs. B30–B31, after
Draine & Sutin 1987): a particle X of charge $`q_\mathrm{x}`$ and a grain of
charge $`q_\mathrm{gr}`$ collide at

```math
k = \left\langle \pi a^2 \tilde J(\tau, \nu)\right\rangle_a v_\mathrm{X}
\quad [\mathrm{cm^3\ s^{-1}}],
\qquad \tau = \frac{a k_\mathrm{B}T}{(q_\mathrm{x} q_\mathrm{e})^2},
\qquad \nu = \frac{q_\mathrm{gr}}{q_\mathrm{x}},
```

```math
\tilde J = 1 + \sqrt{\frac{\pi}{2\tau}}\ (\nu = 0),
\qquad
\tilde J = \left(1 - \frac{\nu}{\tau}\right)\left[1 + \sqrt{\frac{2}{\tau - 2\nu}}\right]\ (\nu < 0),
\qquad
\tilde J = \left[1 + (4\tau + 3\nu)^{-1/2}\right]^2 e^{-\theta_\nu/\tau}\ (\nu > 0),
```

with $`\theta_\nu = \nu/(1 + \nu^{-1/2})`$ (Draine & Sutin 1987, eqs. 3.3–3.5
and 2.4a). The form for $`\nu > 0`$ is their fit to the exact result, within
4% for $`\nu \ge 1`$; N21 (eq. B31) print it without the square.

The rates are multiplied by the probability that the colliding particle sticks,
in the model of Umebayashi & Nakano (1980, §2.3): 1 for the ions, whose charge
passes to the grain once they reach it (also Draine & Sutin 1987, §IIc;
Weingartner & Draine 2001, §3.2); $`S_\mathrm{e} = 0.6`$ for electrons on Gr
and Gr⁻ (network rows 873 and 947; the value of Nakano, Nishi & Umebayashi
2002, §3.2); and 1 for electrons on Gr⁺ and Gr²⁺ (rows 907 and 911), which
recombine with an adsorbed ion. N21 (eq. B30) write the sticking probability
$`S(T, T_\mathrm{gr})`$ of eq. B2 for every particle; that is the probability
that a neutral atom is accommodated on the surface, not that a charge is
transferred. $`S_\mathrm{e}`$ is uncertain: 0.3–1.0 from the phonons a hopping
electron excites (Umebayashi & Nakano 1980, Table 1), and
$`\approx 0.5(1 - e^{-a/10\,\text{Å}})`$ from the elastic reflection of half
the electrons (Weingartner & Draine 2001, eqs. 27–30). Where grains carry most
of the charge, $`n_\mathrm{e}/n_\mathrm{i} \approx (S_\mathrm{i} m_\mathrm{e}/S_\mathrm{e} m_\mathrm{i})^{1/2}`$
(Nakano et al. 2002, eq. 28), so there $`y_\mathrm{e} \propto S_\mathrm{e}^{-1/2}`$.

**Grain–grain collisions** (network rows 987–990; N21 eq. B32):

```math
k(q_1, q_2) = \left\langle \pi (a_1 + a_2)^2
 \sqrt{\frac{8k_\mathrm{B}T}{\pi\mu_{12}}}\,
 \frac{\tilde J(\tau_1, \nu_1) + \tilde J(\tau_2, \nu_2)}{2}\right\rangle_{a_1, a_2}
\quad [\mathrm{cm^3\ s^{-1}}],
```

with $`\tau_i = (a_1 + a_2)k_\mathrm{B}T/(q_i q_\mathrm{e})^2`$, $`\nu_1 = q_2/q_1`$, $`\nu_2 = q_1/q_2`$ and the reduced mass $`\mu_{12}`$ of two grains of
the bulk density $`\rho_\mathrm{dust}(\rho, T_\mathrm{gr})`$ of §5.1.1
(1.76–3.81 g cm⁻³; $`k \propto \rho_\mathrm{dust}^{-1/2}`$).

**Thermionic emission** (network rows 983–986; N21 eq. B33, after Desch &
Turner 2015):

```math
k_\mathrm{TE} = \left\langle 4\pi a^2 \lambda_\mathrm{R}\,
 \frac{4\pi m_\mathrm{e}(k_\mathrm{B}T_\mathrm{gr})^2}{h^3}
 \exp\!\left[-\frac{W + (q_\mathrm{gr} + \tfrac{1}{2})\, q_\mathrm{e}^2/a}{k_\mathrm{B}T_\mathrm{gr}}\right]\right\rangle_a
\quad [\mathrm{s^{-1}}],
\qquad W = 5\ \mathrm{eV},\ \lambda_\mathrm{R} = 1/2,
```

where $`q_\mathrm{gr}`$ is the grain charge before the emission in units of $`q_\mathrm{e}`$: −2, −1, 0 and +1 for
Gr²⁻ → Gr⁻, Gr⁻ → Gr, Gr → Gr⁺ and Gr⁺ → Gr²⁺.
$`W + (q_\mathrm{gr} + \tfrac{1}{2})\,q_\mathrm{e}^2/a`$ is the work to take an
electron from a conducting sphere of charge $`q_\mathrm{gr} q_\mathrm{e}`$ to
infinity: $`W`$ plus the difference
$`(q_\mathrm{gr} + 1)^2 q_\mathrm{e}^2/2a - q_\mathrm{gr}^2 q_\mathrm{e}^2/2a`$ of
the electrostatic energies (Weingartner & Draine 2001, §2.1). N21 (eq. B33) and
Desch & Turner (2015, eq. 12) write $`W + q_\mathrm{gr} q_\mathrm{e}^2/a`$, with
$`q_\mathrm{gr}`$ the charge of the emitting grain in the latter; their grains carry
$`|q_\mathrm{gr}| \gtrsim 100`$,
where the half charge does not matter. For the smallest bin (6 nm),
$`q_\mathrm{e}^2/2a = 0.12`$ eV. For an insulator the half-charge term is
smaller by $`(\epsilon - 1)/\epsilon`$ (ibid.); this is not applied.

The work function is the larger uncertainty. $`W = 5`$ eV is the value of N21
and of Desch & Turner (2015, §2.3: quartz 5.0 eV, mica 4.8 eV); Weingartner &
Draine (2001, §2.1) take 8 eV for silicates and, for negative silicate grains,
an electron affinity lower by the band gap of 5 eV; metallic iron has
4.3–4.5 eV (Desch & Turner 2015). A change of $`W`$ by 1 eV changes
$`k_\mathrm{TE}`$ by $`e^{11.6} = 1.1\times10^{5}`$ at $`T_\mathrm{gr} = 1000`$ K.

### 5.1.4 Evaporation

As $`T_\mathrm{gr}`$ rises the grains lose volume, and the metals locked in
them return to the gas (N21, §2, after Finocchi & Gail 1997). Over each call
of the chemistry, with $`V`$ evaluated at the input state:

- the grain species, in every charge state, decay at the rate
  $`-\ln f/\Delta t`$, with $`f = \min[V/V_\mathrm{min}, 1]`$ and
  $`V_\mathrm{min}`$ the smallest relative volume reached so far (carried as
  a species), so the grains keep their size distribution and the
  evaporation is irreversible;
- above $`0.975\,T_\mathrm{pyr}`$ the locked C, O, Mg, Na and K return to the
  neutral atoms in proportion to the decrease of the silicate dust (N21, §2;
  Finocchi & Gail 1997), at a constant rate $`r`$ over the call; where the
  release is applied as an amount over a width $`h`$ (the start state of a
  Saha step and the targets of the conservation projection), a locked metal
  $`X_\mathrm{s}`$ gives its gas species $`\min(h r, y_{X_\mathrm{s}})`$, the
  same amount on both sides, so that rounding at $`h = \Delta t`$ neither
  drives the locked metal below 0 nor changes the element total;
- $`V_\mathrm{min}`$ moves at a constant rate to its value at the end of the
  call, $`\min(V_\mathrm{min}, V)`$ (0 only for a complete evaporation);
  where it is applied as an amount, it is bounded below by that end value, so
  that rounding cannot turn a small positive minimum into 0 (which would
  read as "not yet set"). Where it is not yet set, it starts from
  $`V(T_\mathrm{gr})`$ below $`0.975\,T_\mathrm{pyr}`$ and from
  $`V(0.975\,T_\mathrm{pyr})`$ at and above it, so that a cell that starts hot
  releases what a cell heated from $`0.975\,T_\mathrm{pyr}`$ does;
- the net charge of the lost grains goes to the electrons; while the metals
  are released in `Nakauchi2021`, a net positive charge is assigned to K⁺
  (removed from K). The K available over the call is the neutral K and what
  $`K_\mathrm{s}`$ releases; the charge it cannot supply goes to the electrons;
- where the dust has evaporated ($`V/V_0 < 10^{-18}`$, §5.1.1) the remaining
  grains are removed, and below $`V/V_0 = 10^{-10}`$ all grain reactions are
  switched off.

### 5.1.5 Grain temperature with the abundance-based gas continuum

With `METAL_CONT_EMISSION=abundances_tau`, the grain temperature balances
the gas–grain collisional transfer, the net radiative exchange with the gas and
the escape to the ambient radiation field. The gas spectrum uses the cell's
abundances. Each trial grain temperature adds the grey dust absorption at that
temperature before the Rosseland mean is computed. Chapter 6
([§6.2.7](06_cooling_heating.md#627-gas-continuum-with-grey-dust)) gives the
source and balance equations.

---

## 5.2 Implementation: reaction tables

Table 5.1: 144 of the 148 grain-surface reactions of `Nakauchi2021` (surface rows 1–127
and 131–151), with the number of the same reaction in N21 (Table B1, column
"N21") and the source N21 give for its parameters. X(p) is physisorbed, X(c)
chemisorbed, X without a suffix in the gas phase. Rows 131–151 are the
cosmic-ray desorption of the species of rows 22–42, which N21 count but do not
number ("—"). The numbers 128 and 129 belong to the closed forms of §5.1.2,
which are not table rows, and 130 is unused. The rate coefficient of surface
row $`n`$ is held in network slot $`990 + n`$ (the slot of row 135 is 1125, whether
the table lists rows 128–130 or not); a row is addressed by its number, not by its
position in the implementation's `kGrain` list, which lags the number by 3 from row 131 on. D and HD are not adsorbed:
rows 4–6 (D → D(p), D → D(c), HD → HD(p)) and 127 (D + H(p) → HD) have zero
rate and are not listed; HD forms on grains through network row 144 with the
closed form of §5.1.2.

| Row | Reaction | N21 | Source of the parameters (N21) |
|---:|---|---:|---|
| 1 | H → H(p) | 1 | Esplugues et al. 2019 |
| 2 | H → H(c) | 20 | Esplugues et al. 2019 |
| 3 | H₂ → H₂(p) | 2 | Esplugues et al. 2019 |
| 7 | O → O(p) | 5 | Esplugues et al. 2019 |
| 8 | O₂ → O₂(p) | 6 | Esplugues et al. 2019 |
| 9 | OH → OH(p) | 7 | Esplugues et al. 2019 |
| 10 | CO → CO(p) | 8 | Esplugues et al. 2019 |
| 11 | CO₂ → CO₂(p) | 9 | Esplugues et al. 2019 |
| 12 | H₂O → H₂O(p) | 10 | Esplugues et al. 2019 |
| 13 | HO₂ → HO₂(p) | 11 | Esplugues et al. 2019 |
| 14 | H₂O₂ → H₂O₂(p) | 12 | Esplugues et al. 2019 |
| 15 | HCO → HCO(p) | 13 | Esplugues et al. 2019 |
| 16 | H₂CO → H₂CO(p) | 14 | Esplugues et al. 2019 |
| 17 | C → C(p) | 15 | Esplugues et al. 2019 |
| 18 | CH → CH(p) | 16 | Esplugues et al. 2019 |
| 19 | CH₂ → CH₂(p) | 17 | Esplugues et al. 2019 |
| 20 | CH₃ → CH₃(p) | 18 | Esplugues et al. 2019 |
| 21 | CH₄ → CH₄(p) | 19 | Esplugues et al. 2019 |
| 22 | H(p) → H | 24 | Esplugues et al. 2019 |
| 23 | H(c) → H | 43 | Esplugues et al. 2019 |
| 24 | H₂(p) → H₂ | 25 | Esplugues et al. 2019 |
| 25 | D(p) → D | 26 | Thi et al. 2020 |
| 26 | D(c) → D | 44 | Thi et al. 2020 |
| 27 | HD(p) → HD | 27 | Thi et al. 2020 |
| 28 | O(p) → O | 28 | Esplugues et al. 2019 |
| 29 | O₂(p) → O₂ | 29 | Esplugues et al. 2019 |
| 30 | OH(p) → OH | 30 | Esplugues et al. 2019 |
| 31 | CO(p) → CO | 31 | Esplugues et al. 2019 |
| 32 | CO₂(p) → CO₂ | 32 | Esplugues et al. 2019 |
| 33 | H₂O(p) → H₂O | 33 | Esplugues et al. 2019 |
| 34 | HO₂(p) → O + OH | 34 | Esplugues et al. 2019 |
| 35 | H₂O₂(p) → H₂O₂ | 35 | Esplugues et al. 2019 |
| 36 | HCO(p) → HCO | 36 | Esplugues et al. 2019 |
| 37 | H₂CO(p) → H₂CO | 37 | Esplugues et al. 2019 |
| 38 | C(p) → C | 38 | Esplugues et al. 2019 |
| 39 | CH(p) → CH | 39 | Esplugues et al. 2019 |
| 40 | CH₂(p) → CH₂ | 40 | Esplugues et al. 2019 |
| 41 | CH₃(p) → CH₃ | 41 | Esplugues et al. 2019 |
| 42 | CH₄(p) → CH₄ | 42 | Esplugues et al. 2019 |
| 43 | H(p) + H(p) → H₂(p) | 45 | Esplugues et al. 2019 |
| 44 | H(p) + D(p) → HD(p) | 46 | Thi et al. 2020 |
| 45 | H(p) + O(p) → OH(p) | 47 | Esplugues et al. 2019 |
| 46 | H(p) + OH(p) → H₂O(p) | 48 | Esplugues et al. 2019 |
| 47 | H(p) + O₂(p) → HO₂(p) | 49 | Esplugues et al. 2019 |
| 48 | H(p) + CO(p) → HCO(p) | 50 | Esplugues et al. 2019 |
| 49 | H(p) + HO₂(p) → H₂O₂(p) | 51 | Esplugues et al. 2019 |
| 50 | H(p) + HCO(p) → H₂CO(p) | 52 | Esplugues et al. 2019 |
| 51 | H(p) + C(p) → CH(p) | 53 | Esplugues et al. 2019 |
| 52 | H(p) + CH(p) → CH₂(p) | 54 | Esplugues et al. 2019 |
| 53 | H(p) + CH₂(p) → CH₃(p) | 55 | Esplugues et al. 2019 |
| 54 | H(p) + CH₃(p) → CH₄(p) | 56 | Esplugues et al. 2019 |
| 55 | O(p) + O(p) → O₂(p) | 57 | Esplugues et al. 2019 |
| 56 | O(p) + C(p) → CO(p) | 58 | Esplugues et al. 2019 |
| 57 | O(p) + CO(p) → CO₂(p) | 59 | Esplugues et al. 2019 |
| 58 | OH(p) + OH(p) → H₂O₂(p) | 60 | Esplugues et al. 2019 |
| 59 | H(p) + H(p) → H₂ | 61 | Esplugues et al. 2019 |
| 60 | H(p) + D(p) → HD | 62 | Thi et al. 2020 |
| 61 | H(p) + O(p) → OH | 63 | Esplugues et al. 2019 |
| 62 | H(p) + OH(p) → H₂O | 64 | Esplugues et al. 2019 |
| 63 | H(p) + O₂(p) → HO₂ | 65 | Esplugues et al. 2019 |
| 64 | H(p) + CO(p) → HCO | 66 | Esplugues et al. 2019 |
| 65 | H(p) + HO₂(p) → H₂O₂ | 67 | Esplugues et al. 2019 |
| 66 | H(p) + HCO(p) → H₂CO | 68 | Esplugues et al. 2019 |
| 67 | H(p) + C(p) → CH | 69 | Esplugues et al. 2019 |
| 68 | H(p) + CH(p) → CH₂ | 70 | Esplugues et al. 2019 |
| 69 | H(p) + CH₂(p) → CH₃ | 71 | Esplugues et al. 2019 |
| 70 | H(p) + CH₃(p) → CH₄ | 72 | Esplugues et al. 2019 |
| 71 | O(p) + O(p) → O₂ | 73 | Esplugues et al. 2019 |
| 72 | O(p) + C(p) → CO | 74 | Esplugues et al. 2019 |
| 73 | O(p) + CO(p) → CO₂ | 75 | Esplugues et al. 2019 |
| 74 | OH(p) + OH(p) → H₂O₂ | 76 | Esplugues et al. 2019 |
| 75 | H(p) + H₂O(p) → H₂(p) + OH(p) | 77 | Esplugues et al. 2019 |
| 76 | H(p) + HO₂(p) → OH(p) + OH(p) | 78 | Esplugues et al. 2019 |
| 77 | H(p) + HO₂(p) → OH + OH | 79 | Esplugues et al. 2019 |
| 78 | H(p) + H₂O₂(p) → OH(p) + H₂O(p) | 80 | Esplugues et al. 2019 |
| 79 | H(p) + H₂O₂(p) → OH + H₂O(p) | 81 | Esplugues et al. 2019 |
| 80 | H(p) + H₂O₂(p) → OH + H₂O | 82 | Esplugues et al. 2019 |
| 81 | H(p) + HCO(p) → H₂(p) + CO(p) | 83 | Esplugues et al. 2019 |
| 82 | H(p) + HCO(p) → H₂ + CO(p) | 84 | Esplugues et al. 2019 |
| 83 | H(p) + HCO(p) → H₂ + CO | 85 | Esplugues et al. 2019 |
| 84 | H(p) + H₂CO(p) → H₂(p) + HCO(p) | 86 | Esplugues et al. 2019 |
| 85 | H(p) + H₂CO(p) → H₂ + HCO(p) | 87 | Esplugues et al. 2019 |
| 86 | H(p) + H₂CO(p) → H₂ + HCO | 88 | Esplugues et al. 2019 |
| 87 | H(p) + CO₂(p) → OH(p) + CO(p) | 89 | Esplugues et al. 2019 |
| 88 | H(p) + CH(p) → H₂(p) + C(p) | 90 | Esplugues et al. 2019 |
| 89 | H(p) + CH(p) → H₂ + C(p) | 91 | Esplugues et al. 2019 |
| 90 | H(p) + CH(p) → H₂ + C | 92 | Esplugues et al. 2019 |
| 91 | H(p) + CH₂(p) → H₂(p) + CH(p) | 93 | Esplugues et al. 2019 |
| 92 | H(p) + CH₂(p) → H₂ + CH(p) | 94 | Esplugues et al. 2019 |
| 93 | H(p) + CH₂(p) → H₂ + CH | 95 | Esplugues et al. 2019 |
| 94 | H(p) + CH₃(p) → H₂(p) + CH₂(p) | 96 | Esplugues et al. 2019 |
| 95 | H(p) + CH₄(p) → H₂(p) + CH₃(p) | 97 | Esplugues et al. 2019 |
| 96 | O(p) + OH(p) → H(p) + O₂(p) | 98 | Esplugues et al. 2019 |
| 97 | O(p) + OH(p) → H + O₂(p) | 99 | Esplugues et al. 2019 |
| 98 | O(p) + OH(p) → H + O₂ | 100 | Esplugues et al. 2019 |
| 99 | O(p) + HO₂(p) → O₂(p) + OH(p) | 101 | Esplugues et al. 2019 |
| 100 | O(p) + HO₂(p) → O₂ + OH(p) | 102 | Esplugues et al. 2019 |
| 101 | O(p) + HO₂(p) → O₂ + OH | 103 | Esplugues et al. 2019 |
| 102 | O(p) + HCO(p) → H(p) + CO₂(p) | 104 | Esplugues et al. 2019 |
| 103 | O(p) + HCO(p) → H + CO₂(p) | 105 | Esplugues et al. 2019 |
| 104 | O(p) + HCO(p) → H + CO₂ | 106 | Esplugues et al. 2019 |
| 105 | O(p) + H₂CO(p) → H₂(p) + CO₂(p) | 107 | Esplugues et al. 2019 |
| 106 | O(p) + H₂CO(p) → H₂ + CO₂(p) | 108 | Esplugues et al. 2019 |
| 107 | O(p) + H₂CO(p) → H₂ + CO₂ | 109 | Esplugues et al. 2019 |
| 108 | H₂(p) + OH(p) → H(p) + H₂O(p) | 110 | Esplugues et al. 2019 |
| 109 | H₂(p) + OH(p) → H + H₂O(p) | 111 | Esplugues et al. 2019 |
| 110 | OH(p) + CO(p) → H(p) + CO₂(p) | 112 | Esplugues et al. 2019 |
| 111 | OH(p) + CO(p) → H + CO₂(p) | 113 | Esplugues et al. 2019 |
| 112 | OH(p) + CO(p) → H + CO₂ | 114 | Esplugues et al. 2019 |
| 113 | OH(p) + HCO(p) → H₂(p) + CO₂(p) | 115 | Esplugues et al. 2019 |
| 114 | OH(p) + HCO(p) → H₂ + CO₂(p) | 116 | Esplugues et al. 2019 |
| 115 | OH(p) + HCO(p) → H₂ + CO₂ | 117 | Esplugues et al. 2019 |
| 116 | H₂(p) + HO₂(p) → H(p) + H₂O₂(p) | 118 | Esplugues et al. 2019 |
| 117 | H(p) → H(c) | 22 | Hocuk et al. 2016 |
| 118 | H + H(c) → H₂ | 122 | Hocuk et al. 2016 |
| 119 | H(p) + H(c) → H₂ | 125 | Hocuk et al. 2016 |
| 120 | D(p) → D(c) | 23 | Thi et al. 2020 |
| 121 | H + D(c) → HD | 123 | Thi et al. 2020 |
| 122 | D + H(c) → HD | 124 | Thi et al. 2020 |
| 123 | H(p) + D(c) → HD | 126 | Thi et al. 2020 |
| 124 | H(c) + D(p) → HD | 127 | Thi et al. 2020 |
| 125 | H + H(p) → H₂ | 119 | Thi et al. 2020 |
| 126 | H + D(p) → HD | 120 | Thi et al. 2020 |
| 131 | H(p) → H | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 132 | H(c) → H | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 133 | H₂(p) → H₂ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 134 | D(p) → D | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 135 | D(c) → D | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 136 | HD(p) → HD | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 137 | O(p) → O | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 138 | O₂(p) → O₂ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 139 | OH(p) → OH | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 140 | CO(p) → CO | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 141 | CO₂(p) → CO₂ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 142 | H₂O(p) → H₂O | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 143 | HO₂(p) → O + OH | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 144 | H₂O₂(p) → H₂O₂ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 145 | HCO(p) → HCO | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 146 | H₂CO(p) → H₂CO | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 147 | C(p) → C | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 148 | CH(p) → CH | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 149 | CH₂(p) → CH₂ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 150 | CH₃(p) → CH₃ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |
| 151 | CH₄(p) → CH₄ | — | Hasegawa & Herbst 1993; Hocuk et al. 2016 |

Table 5.2: grain-charging reactions of `Nakauchi2021` (network rows
841–990), grouped by the reaction types of N21 (Table B2). X runs over the
listed species in the order of the rows. The products of a molecular ion
are listed below the table.

| Network rows | N21 | Reaction | X |
|---|---|---|---|
| 841–870 | G1 | X⁺ + Gr → products + Gr⁺ | H⁺, H₂⁺, H₃⁺, He⁺, HeH⁺, D⁺, HD⁺, C⁺, C₂⁺, CH⁺, CH₂⁺, CH₃⁺, CH₄⁺, CH₅⁺, O⁺, O₂⁺, OH⁺, CO⁺, H₂O⁺, HCO⁺, O₂H⁺, H₃O⁺, H₂CO⁺, HOCO⁺, H₂COH⁺, Li⁺, LiH⁺, K⁺, Na⁺, Mg⁺ |
| 871–872 | G2 | X²⁺ + Gr → X + Gr²⁺ | He²⁺, Li²⁺ |
| 873–876 | G3 | X⁻ + Gr → products + Gr⁻ | e⁻, H⁻, D⁻, Li⁻ |
| 877–906 | G4 | X⁺ + Gr⁺ → products + Gr²⁺ | as rows 841–870 |
| 907–910 | G5 | X⁻ + Gr⁺ → products + Gr | as rows 873–876 |
| 911–914 | G6 | X⁻ + Gr²⁺ → products + Gr⁺ | as rows 873–876 |
| 915–944 | G7 | X⁺ + Gr⁻ → products + Gr | as rows 841–870 |
| 945–946 | G8 | X²⁺ + Gr⁻ → X + Gr⁺ | He²⁺, Li²⁺ |
| 947–950 | G9 | X⁻ + Gr⁻ → products + Gr²⁻ | as rows 873–876 |
| 951–980 | G10 | X⁺ + Gr²⁻ → products + Gr⁻ | as rows 841–870 |
| 981–982 | G11 | X²⁺ + Gr²⁻ → X + Gr | He²⁺, Li²⁺ |
| 983–986 | G16–G19 | Gr²⁻ → Gr⁻ + e⁻, Gr⁻ → Gr + e⁻, Gr → Gr⁺ + e⁻, Gr⁺ → Gr²⁺ + e⁻ | — |
| 987–990 | G12, G13, G14, G15 | Gr⁺ + Gr⁻ → 2Gr, Gr⁺ + Gr²⁻ → Gr + Gr⁻, Gr²⁺ + Gr²⁻ → 2Gr, Gr²⁺ + Gr⁻ → Gr + Gr⁺ | — |

The products of the molecular ions are: H₂⁺ → 2H, H₃⁺ → H + H₂,
HeH⁺ → H + He, HD⁺ → H + D, C₂⁺ → 2C, CH⁺ → H + C, CH₂⁺ → H₂ + C,
CH₃⁺ → H₂ + CH, CH₄⁺ → H + CH₃, CH₅⁺ → H₂ + CH₃, O₂⁺ → 2O, OH⁺ → H + O,
CO⁺ → C + O, H₂O⁺ → H₂ + O, HCO⁺ → H + CO, O₂H⁺ → H + O₂, H₃O⁺ → H₂ + OH,
H₂CO⁺ → H₂CO, HOCO⁺ → OH + CO, H₂COH⁺ → H + H₂CO, LiH⁺ → H + Li; an electron
is absorbed by the grain.

---

## References

Asplund et al. (2009); Cazaux & Tielens (2010); Desch & Turner (2015); Draine
& Sutin (1987); Esplugues et al. (2016, 2019); Finocchi & Gail (1997);
Hasegawa & Herbst (1993); Hocuk et al. (2016); Hollenbach & McKee (1979,
HM79); Mathis et al. (1977); Nakano (1971); Nakano et al. (2002); Nakauchi et al.
(2021, N21); Omukai (2000, O00); Pollack et al. (1994); Semenov et al. (2003);
Thi et al. (2020); Umebayashi & Nakano (1980); Weingartner & Draine (2001). Full entries are in
[references.md](references.md).
