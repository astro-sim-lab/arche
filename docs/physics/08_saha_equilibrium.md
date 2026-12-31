[← 7. External irradiation](07_external_irradiation.md) · [Contents](README.md) · [9. Magnetic diffusivities →](09_magnetic_diffusivity.md)

# 8. Saha equilibrium

Above a threshold density $`n_\mathrm{Saha}`$, and from 2000 K on, the kinetic
network is replaced by chemical equilibrium. The gas-phase composition is then
the Saha state $`y^\mathrm{S}(T)`$, fixed by the temperature, the density and the
element budgets, and the step solves the energy equation for $`T`$ alone. Elsewhere
the gas-phase reactions are reversed by detailed balance (Chapter 3, §3.1.2;
Nakauchi, Omukai & Susa 2019, hereafter N19; 2021, hereafter N21, §2), except the
reverse rates replaced in Chapter 3, §3.2.2.

The default threshold is $`n_\mathrm{Saha} = 10^{18}`$ cm⁻³. With non-thermal ionization (cosmic rays or X-rays) the Saha regime is used
only where that ionization moves the electron abundance of the Saha state by
less than a tolerance (§8.2.2).

The source code is in `solve/integrator.h` (`saha_regime`, `saha_step`),
`solve/chemreact.h` (`saha_nonthermal_shift`), `core/saha_newton.h` and
`models/{primordial,metal_grain}/equilibrium.h`.

Notation local to this chapter: row $`j`$ is a reaction of Table 3.1 or Table
8.2 and $`K_j`$ its equilibrium constant (§8.1.1); $`y_{X,\mathrm{tot}}`$ is the
gas-phase budget of element $`X`$ per H nucleus; $`y^\mathrm{S}`$ is the Saha
composition; $`y^0`$, $`T^0`$ and $`\varepsilon^0`$ are the abundances, the
temperature and the specific internal energy at the start of a step of width
$`\Delta t`$ [s]. $`h`$ is the Planck constant.

---

## 8.1 Governing equations

### 8.1.1 Equilibrium constants

Each Saha row $`j`$ is a formation reaction $`R_1 + R_2 \rightarrow P_1\,(+\,P_2)`$
that releases the energy $`\Delta E_j`$ [erg] (Table 3.1, Table 8.2). Its
equilibrium constant is the detailed-balance constant of N19 (eq. 12) and N21
(eq. 8):

```math
K_j(T) = \left(\frac{2\pi k_\mathrm{B} T}{h^2}\right)^{\frac{3}{2}(M_j - N_j)}
C_j\, \frac{z(R_1)\, z(R_2)}{z(P_1)\, z(P_2)}\, e^{-\Delta E_j / k_\mathrm{B} T},
```

where $`M_j`$ and $`N_j`$ are the numbers of reactants and products (a photon is
not counted), $`z`$ are the internal partition functions (Chapter 2,
§§2.1.4–2.1.6) and
$`C_j = (m_{R_1} m_{R_2} / m_{P_1} m_{P_2})^{3/2}`$ [g$`^{3(M_j - N_j)/2}`$] is the
mass factor, tabulated to 6 significant digits from the catalog masses
([README](README.md), §4). The reverse rate of the network is
$`k_\mathrm{rev} = k_\mathrm{fwd} K_j`$, times $`1 - e^{-\tau_\mathrm{cont}}`$ for a
photoprocess (Chapter 3, §3.1.2). The Saha state assumes the limit
$`\tau_\mathrm{cont} \gg 1`$, in which the radiation is the local blackbody.
In equilibrium the rates of the reaction and of its reverse are then equal, so

```math
K_j = \frac{n_{R_1}\, n_{R_2}}{n_{P_1}\, (n_{P_2})} .
```

$`K_j`$ has the unit cm⁻³ for a two-body formation of one product
($`M_j - N_j = 1`$) and is dimensionless for an exchange ($`M_j = N_j = 2`$). For
an ionization stage, $`K_j = n_\mathrm{e} n_{X^+} / n_X`$ is the Saha
equation.

### 8.1.2 Unknowns and balances

The relations of §8.1.1 express every gas-phase abundance in terms of a few
free abundances. The rest follow in closed form.

- Primordial models: the unknowns are $`y_\mathrm{e}`$ and $`y_\mathrm{H}`$. The
  balances are charge neutrality and the H budget.
- Metal models: the unknowns are $`y_\mathrm{e}`$, $`y_\mathrm{H}`$, $`y_\mathrm{C}`$
  and $`y_\mathrm{O}`$. The balances are charge neutrality and the H, C and O
  budgets. An unknown whose element budget is zero is held fixed.

He, D, Li, Na, K and Mg each appear in one chain of species. Their neutral
atom follows from the element budget once $`y_\mathrm{e}`$ and $`y_\mathrm{H}`$
are known. Table 8.1 gives the relations for the full primordial network.

Table 8.1: Saha relations of `Nakauchi2019` (23 species). $`K_j`$ is the
equilibrium constant of row $`j`$ of Table 3.1. $`y_\mathrm{e}`$ and $`y_\mathrm{H}`$
are the unknowns; $`D_X`$ is the sum of the other terms of the budget of element
$`X`$ divided by $`y_X`$.

| Species | Relation | Rows |
|---|---|---|
| H⁺ | $`y_\mathrm{H^+} = K_2\, y_\mathrm{H} / (n_\mathrm{H} y_\mathrm{e})`$ | 2 |
| H⁻ | $`y_\mathrm{H^-} = n_\mathrm{H} y_\mathrm{H} y_\mathrm{e} / K_7`$ | 7 |
| H₂ | $`y_\mathrm{H_2} = n_\mathrm{H} y_\mathrm{H}^2 / (K_7 K_8)`$ | 7, 8 |
| H₂⁺ | $`y_\mathrm{H_2^+} = n_\mathrm{H} y_\mathrm{H} y_\mathrm{H^+} / K_9`$ | 9 |
| H₃⁺ | $`y_\mathrm{H_3^+} = y_\mathrm{H_2} y_\mathrm{H_2^+} / (y_\mathrm{H} K_{26})`$ | 26 |
| He, He⁺, He²⁺ | $`y_\mathrm{He^+} = K_4 y_\mathrm{He} / (n_\mathrm{H} y_\mathrm{e})`$, $`y_\mathrm{He^{2+}} = K_6 y_\mathrm{He^+} / (n_\mathrm{H} y_\mathrm{e})`$ | 4, 6 |
| HeH⁺ | $`y_\mathrm{HeH^+} = n_\mathrm{H} y_\mathrm{H^+} y_\mathrm{He} / K_{46}`$ | 46 |
| D, D⁺, D⁻ | $`y_\mathrm{D^+} = K_{51} y_\mathrm{D} / (n_\mathrm{H} y_\mathrm{e})`$, $`y_\mathrm{D^-} = n_\mathrm{H} y_\mathrm{D} y_\mathrm{e} / K_{63}`$ | 51, 63 |
| HD, HD⁺ | $`y_\mathrm{HD} = n_\mathrm{H} y_\mathrm{H} y_\mathrm{D} / K_{54}`$, $`y_\mathrm{HD^+} = n_\mathrm{H} y_\mathrm{H^+} y_\mathrm{D} / K_{60}`$ | 54, 60 |
| Li, Li⁺, Li²⁺, Li³⁺ | $`y_\mathrm{Li^+} = K_{101} y_\mathrm{Li} / (n_\mathrm{H} y_\mathrm{e})`$, then rows 121 and 122 in the same form | 101, 121, 122 |
| Li⁻ | $`y_\mathrm{Li^-} = n_\mathrm{H} y_\mathrm{Li} y_\mathrm{e} / K_{104}`$ | 104 |
| LiH, LiH⁺ | $`y_\mathrm{LiH} = n_\mathrm{H} y_\mathrm{H} y_\mathrm{Li} / K_{118}`$, $`y_\mathrm{LiH^+} = n_\mathrm{H} y_\mathrm{H^+} y_\mathrm{Li} / K_{113}`$ | 118, 113 |
| He, D, Li (neutral) | $`y_X = y_{X,\mathrm{tot}} / (1 + D_X)`$ | — |

The two balances are

```math
\sum_i q_i\, y_i^\mathrm{S} + q_\mathrm{gr} = 0, \qquad
\sum_i a_{\mathrm{H},i}\, y_i^\mathrm{S} = y_{\mathrm{H,tot}},
```

where $`q_i`$ is the charge number of species $`i`$, $`a_{\mathrm{H},i}`$ its number
of H atoms and $`q_\mathrm{gr}`$ the charge carried by the dust grains (zero in
the primordial models). The metal models add the C and O budgets in the same
form.

### 8.1.3 Element budgets

The budgets $`y_{X,\mathrm{tot}}`$ are those of the state at the start of the
step, summed over the gas-phase species that the Saha solver writes. The
charge balance imposes exact neutrality of gas and grains; only the grain
charge $`q_\mathrm{gr}`$ is taken from the start state. The budgets are not a
fixed reference composition: in a hydrodynamics code the advection of the
abundances moves them. In the metal models the grain charge
states, the ice mantles and the dust reservoirs keep their values in a Saha
step, so the elements and the charge they hold stay out of the gas-phase
budgets. Where grains evaporate in the step, the budgets are
taken after the step's release from the grains (Chapter 5, §5.1.4).

---

## 8.2 Implementation

### 8.2.1 Choice of regime

A step is taken in the Saha regime when

1. `use_saha` is true (the default), and
2. $`n_\mathrm{H} >`$ `saha_threshold_nH` $`= n_\mathrm{Saha}`$ (default
   $`10^{18}`$ cm⁻³), and
3. $`T \ge 2000`$ K, and
4. there is no non-thermal ionization ($`\zeta_\mathrm{CR} = \zeta_\mathrm{X} = 0`$),
   or the shift $`\delta_\mathrm{e}`$ of §8.2.2 at the start of the step is at
   most `saha_nonthermal_tol` (default $`10^{-3}`$; 0 means never).

The choice is made at the start of every attempted step from $`(y^0, T^0)`$.

The Saha state assumes that the reactions reach equilibrium within the step
(approximation). A collapsing cloud is hot at these densities: it heats up nearly
adiabatically until H₂ begins to dissociate near 2000 K, and the reactions are then
fast. Density alone does not ensure this. Colder gas of the same density, for example
in a disk, keeps its CO for longer than a free-fall time, while the Saha state turns
it into CH₄. Condition 3 leaves such gas to the network. The value is a constant of
the code (`kSahaMinT`).

Where the Saha state cannot be computed (§8.2.4), the network is used: for that
step if the test of condition 4 finds this at $`T^0`$, and for the rest of the call
if a Saha step finds it. `SolveStatus::saha_unsolved_attempts` counts the attempts
taken by the network for this reason.

With `use_saha = false` the kinetic network is solved at every density. The
Saha solvers contain approximations made for $`n_\mathrm{H} > 10^{18}`$ cm⁻³
(the neutral He of `Nakauchi2019_Minimal`, §8.2.5), so a lower
threshold leaves the range they were built for.

### 8.2.2 Non-thermal ionization test

At the Saha state $`y^\mathrm{S}(T^0)`$ the right-hand side of the network is
evaluated twice: with the caller's $`\zeta_\mathrm{CR}`$ and $`\zeta_\mathrm{X}`$
($`r_\mathrm{e}`$) and with both set to zero ($`r_\mathrm{e}^{(0)}`$). Their
difference is the electron production by the non-thermal ionization alone.
Treated as a perturbation of the Saha state, it shifts the electron abundance
by

```math
\delta_\mathrm{e} = \frac{\left| r_\mathrm{e} - r_\mathrm{e}^{(0)} \right|}
{\left| \partial r_\mathrm{e} / \partial y_\mathrm{e} \right| y_\mathrm{e}},
```

where $`r_\mathrm{e}`$ [s⁻¹] is $`dy_\mathrm{e}/dt`$, the derivative is taken at
fixed other abundances, and the denominator is the net loss rate of the
electrons at $`y^\mathrm{S}`$ (the recombination rate where recombination
dominates). Production terms that grow with $`y_\mathrm{e}`$ reduce it and
raise $`\delta_\mathrm{e}`$. The denominator is in s⁻¹, and
$`\delta_\mathrm{e}`$ is dimensionless. The difference is used, not
$`r_\mathrm{e}`$ itself, so that only the non-thermal production is measured:
the thermal rates of the network at $`y^\mathrm{S}`$ need not cancel exactly,
for example where a reverse rate is interpolated between the $`v = 0`$ and LTE
limits (Chapter 3, §3.1.3). For two-body recombination of electrons and ions with $`y_\mathrm{e} = y_+`$, the
destruction rate is $`\propto y_\mathrm{e}^2`$; linearizing the balance gives a
shift of $`\delta_\mathrm{e}/2`$ (derivation). $`\delta_\mathrm{e}`$ thus
overestimates the shift by a factor 2, and the test keeps the kinetic network
in the doubtful cases.
Where the denominator is not positive, $`\delta_\mathrm{e} = \infty`$ and the
network is used. The last value of $`\delta_\mathrm{e}`$ is reported in
`SolveStatus::saha_nonthermal_shift`.

### 8.2.3 Temperature

In a Saha step the only unknown is $`T`$. The composition at a trial
temperature is $`y^\mathrm{S}(T)`$, and $`T`$ is the root of the energy equation
used by the kinetic steps,

```math
\varepsilon\!\left(y^\mathrm{S}(T), T\right) - \varepsilon^0
 + \Delta t\left[\Lambda_\mathrm{chem} + \tfrac{1}{2}\left(\Lambda_\mathrm{rad}^0 + \Lambda_\mathrm{rad}(T)\right) - \Gamma\right] = 0,
```

where $`\varepsilon`$ [erg g⁻¹] follows from the equation of state (Chapter 2,
§2.1.2).
The rates are per unit mass [erg g⁻¹ s⁻¹]:
$`\Lambda_\mathrm{rad} = \Lambda_\mathrm{line} + \Lambda_\mathrm{cont}`$ at the
start ($`^0`$) and at the end of the step, the cosmic-ray
heating $`\Gamma = \Gamma_\mathrm{CR}`$, and the chemical cooling
$`\Lambda_\mathrm{chem}`$, evaluated from $`y^\mathrm{S}(T) - y^0`$ less the
step's release from the grains (Chapter 6). The X-ray heating
$`\Gamma_\mathrm{X}`$ enters after the step, with the X-ray ionization
(Chapter 7). The compression work is
applied by the caller (Chapter 1). The root is bracketed and then refined by
secant steps within the bracket to a relative width of $`10^{-14}`$ in $`T`$
([numerics](../numerics/01_implicit_step.md), §1.1.3).
The step size follows the same step-doubling error control as the kinetic
steps ([numerics](../numerics/README.md), Chapters 1 and 3).

The Lyman–Werner photodissociation of H₂ and HD and the photodetachment of
H⁻ are not part of the Saha state. After an accepted Saha step they are
applied by operator splitting over $`\Delta t`$, at fixed $`\varepsilon`$, and $`T`$ is
recomputed from the equation of state (Chapter 7). The end state of such a
step is therefore not exactly the Saha state.

### 8.2.4 Solution of the balances

The balances of §8.1.2 are solved by Newton's method in $`u = \ln y`$ for the
unknowns, which keeps them positive. A step is limited to
$`\max |\Delta u| \le 2`$ and halved where the balances are not finite. The
iteration has converged when $`\sum_j |f_j / y_j| \le 10^{-10}`$, with $`f_j`$ the
residual of balance $`j`$, or when a step moves no unknown by more than
$`10^{-12}`$ in $`\ln y`$. It starts from the current $`y_\mathrm{e}`$ and
$`y_\mathrm{H}`$. If it fails, it is repeated from a start that depends on $`T`$,
$`n_\mathrm{H}`$ and the budgets only: $`y_\mathrm{H}`$ from
$`y_\mathrm{H} + 2 n_\mathrm{H} y_\mathrm{H}^2 / (K_7 K_8) = y_{\mathrm{H,tot}}`$,
$`y_\mathrm{e}`$ from the main positive ions, and $`y_\mathrm{C}`$ and
$`y_\mathrm{O}`$ at their budgets. If both fail, the step is taken by the network
(§8.2.1).

### 8.2.5 Metal and minimal networks

**`Nakauchi2021`.** The Saha state covers the 63 gas-phase species with 53
rows: the 18 rows of Table 3.1 and the 35 rows of Table 8.2. The relations
have the forms of Table 8.1:

- formation of one product, $`y_{P} = n_\mathrm{H}\, y_{R_1} y_{R_2} / K_j`$;
- ionization stage, $`y_{X^+} = K_j\, y_X / (n_\mathrm{H} y_\mathrm{e})`$;
- exchange, $`K_j = y_{R_1} y_{R_2} / (y_{P_1} y_{P_2})`$ solved for the species
  the row determines (e.g. $`y_\mathrm{H_2CO} = K_{112}\, y_\mathrm{H_2} y_\mathrm{HCO} / y_\mathrm{H}`$);
- dissociative recombination $`\mathrm{e^-} + XY^+ \rightarrow X + Y`$,
  $`y_{XY^+} = K_j\, y_X y_Y / y_\mathrm{e}`$.

Na, K and Mg have only the neutral atom and the singly charged ion, so
$`y_{X^+} = y_{X,\mathrm{tot}} / (1 + n_\mathrm{H} y_\mathrm{e} / K_j)`$
(rows 703, 701 and 718).

Table 8.2: Saha rows of `Nakauchi2021` beyond those of Table 3.1, and the
species each determines. The 18 rows of Table 3.1 are also used, with row 46
numbered 641 and the Li rows 101, 104, 113, 118, 121 and 122 numbered 801,
804, 813, 818, 821 and 822. ΔE is the energy released by the reaction [erg].

| Row | Reaction | Species determined | ΔE [erg] |
|---:|---|---|---:|
| 185 | H + C → CH + γ | CH | 5.55836 × 10⁻¹² |
| 186 | C + C → C₂ + γ | C₂ | 9.99787 × 10⁻¹² |
| 187 | C + O → CO + γ | CO | 1.77977 × 10⁻¹¹ |
| 193 | H + O → OH + γ | OH | 7.06931 × 10⁻¹² |
| 194 | O + O → O₂ + γ | O₂ | 8.19609 × 10⁻¹² |
| 295 | H + C⁺ → CH⁺ + γ | CH⁺ | 6.64079 × 10⁻¹² |
| 298 | H₂ + C⁺ → CH₂⁺ + γ | CH₂⁺ | 6.82349 × 10⁻¹² |
| 340 | H₂ + CH₃⁺ → CH₅⁺ + γ | CH₅⁺ | 2.93729 × 10⁻¹² |
| 507 | e⁻ + C⁺ → C + γ | C⁺ | 1.81470 × 10⁻¹¹ |
| 514 | e⁻ + CH₃⁺ → CH₃ + γ | CH₃⁺ | 1.57647 × 10⁻¹¹ |
| 515 | e⁻ + O⁺ → O + γ | O⁺ | 2.18189 × 10⁻¹¹ |
| 530 | e⁻ + H₂CO⁺ → H₂CO + γ | H₂CO⁺ | 1.74545 × 10⁻¹¹ |
| 538 | H₂ + C → CH₂ + γ | CH₂ | 5.32199 × 10⁻¹² |
| 642 | H + OH → H₂O + γ | H₂O | 8.17078 × 10⁻¹² |
| 643 | H₂ + CH → CH₃ + γ | CH₃ | 7.34789 × 10⁻¹² |
| 644 | C + C⁺ → C₂⁺ + γ | C₂⁺ | 9.08202 × 10⁻¹² |
| 645 | C + O⁺ → CO⁺ + γ | CO⁺ | 1.71635 × 10⁻¹¹ |
| 701 | e⁻ + K⁺ → K + γ | K, K⁺ | 6.95434 × 10⁻¹² |
| 703 | e⁻ + Na⁺ → Na + γ | Na, Na⁺ | 8.23461 × 10⁻¹² |
| 718 | e⁻ + Mg⁺ → Mg + γ | Mg, Mg⁺ | 1.22506 × 10⁻¹¹ |
| 112 | H + H₂CO → H₂ + HCO | H₂CO | 1.14219 × 10⁻¹² |
| 115 | H + O₂H → O + H₂O | O₂H | 3.70921 × 10⁻¹² |
| 136 | H₂ + CH₃ → H + CH₄ | CH₄ | 9.94663 × 10⁻¹⁵ |
| 184 | H + HCO → H₂ + CO | HCO | 6.17347 × 10⁻¹² |
| 201 | O + HCO → H + CO₂ | CO₂ | 7.73522 × 10⁻¹² |
| 213 | H⁺ + CH₄ → H + CH₄⁺ | CH₄⁺ | 1.57016 × 10⁻¹² |
| 518 | e⁻ + OH⁺ → H + O | OH⁺ | 1.37852 × 10⁻¹¹ |
| 521 | e⁻ + H₂O⁺ → H + OH | H₂O⁺ | 1.20448 × 10⁻¹¹ |
| 523 | e⁻ + H₃O⁺ → H + H₂O | H₃O⁺ | 1.04133 × 10⁻¹¹ |
| 527 | e⁻ + HCO⁺ → H + CO | HCO⁺ | 1.20419 × 10⁻¹¹ |
| 533 | e⁻ + H₂COH⁺ → H + H₂CO | H₂COH⁺ | 1.00843 × 10⁻¹¹ |
| 534 | e⁻ + O₂⁺ → O + O | O₂⁺ | 1.11492 × 10⁻¹¹ |
| 535 | e⁻ + O₂H⁺ → H + O₂ | O₂H⁺ | 1.48540 × 10⁻¹¹ |
| 536 | e⁻ + HOCO⁺ → H + CO₂ | HOCO⁺ | 1.29192 × 10⁻¹¹ |
| 602 | H + H₂O₂ → OH + H₂O | H₂O₂ | 4.78179 × 10⁻¹² |

The source of each ΔE is that of the same row in the metal network
(Chapter 4).

**`Nakauchi2019_Minimal`.** The Saha state covers the 15 species with rows 2,
7, 8, 9, 26, 51, 54, 101 and 118. He is held neutral: $`y_\mathrm{He^+} = 0`$
and $`y_\mathrm{He} = y_{\mathrm{He,tot}}`$, so He⁺ is not in the charge balance
(approximation).

**`Nakauchi2021_Minimal`.** The Saha state covers the 31 gas-phase species
with rows 2, 4, 7, 8, 9, 26, 51, 54, 184, 185, 187, 193, 194, 507, 515, 518,
521, 523, 527, 538, 642, 718 and 801, in the forms above. He⁺ is kept.

---

## References

Nakauchi et al. (2019, N19, 2021, N21). Full entries are in
[references.md](references.md).
