[← 2. Thermodynamics](02_thermodynamics.md) · [Contents](README.md) · [4. Metal network →](04_metal_network.md)

# 3. Primordial network

The primordial model `Nakauchi2019` follows 23 species of H, He, D and Li:
H, H₂, e⁻, H⁺, H₂⁺, H₃⁺, H⁻, He, He⁺, He²⁺, HeH⁺, D, HD, D⁺, HD⁺, D⁻,
Li, LiH, Li⁺, Li⁻, LiH⁺, Li²⁺ and Li³⁺. Its network is that of Nakauchi,
Omukai & Susa (2019, hereafter N19, Table 1), 107 reversible reactions and 9
cosmic-ray reactions, together with the collisional ionization of Li by H₂
(§3.2.7). The reverse rate coefficients follow from detailed balance
(N19, eq. 10), except where §3.2.2 replaces them. Chapter 8 describes the
high-density regime in which the composition is the Saha equilibrium instead.
Nakauchi, Omukai & Susa (2021) are cited as N21.

The network is stored as 139 rows (`models/primordial/reactions.h`); Table 3.2
gives the N19 label of each row. All rate
coefficients are in CGS: s⁻¹ for one-body, cm³ s⁻¹ for two-body and cm⁶ s⁻¹
for three-body reactions.

Notation local to this chapter: $`T`$ is the gas temperature in K,
$`T_{300} \equiv T/300\ \mathrm{K}`$, $`T_\mathrm{e} \equiv k_\mathrm{B}T/1\ \mathrm{eV}`$,
and $`\log_{10}`$ and $`\ln`$ are the decimal and natural logarithms.

---

## 3.1 Governing equations

### 3.1.1 Rate equations

For a reaction $`j`$ with reactants $`a, b, \dots`$, the rate per unit volume is
$`k_j n_a n_b \cdots`$, and its reverse has rate coefficient $`k_{j,\mathrm{rev}}`$.
With $`y_i = n_i/n_\mathrm{H}`$,

```math
\frac{dy_i}{dt} = \sum_j \nu_{ij}\, n_\mathrm{H}^{\,M_j - 1} \left(k_j \prod_{a \in R_j} y_a
 - k_{j,\mathrm{rev}} n_\mathrm{H}^{\,N_j - M_j} \prod_{b \in P_j} y_b \right),
```

where $`R_j`$ and $`P_j`$ are the $`M_j`$ reactants and $`N_j`$ products of reaction
$`j`$ (photons are not counted) and $`\nu_{ij}`$ is the net number of particles $`i`$ that it creates. The
abundances advance at fixed $`n_\mathrm{H}`$ within a chemistry step
(Chapter 1).

### 3.1.2 Detailed balance

For $`R_1 + \dots + R_M \rightarrow P_1 + \dots + P_N`$ (N19, eq. 11; a
photon is not counted in $`N`$) the reverse rate coefficient is
$`k_\mathrm{rev} = k_\mathrm{fwd} K_\mathrm{eq}(T)`$ (N19, eq. 10), with

```math
K_\mathrm{eq}(T) = \left(\frac{2\pi k_\mathrm{B} T}{h^2}\right)^{\frac{3}{2}(M-N)}
\left(\frac{m_{R_1}\cdots m_{R_M}}{m_{P_1}\cdots m_{P_N}}\right)^{3/2}
\frac{z(R_1)\cdots z(R_M)}{z(P_1)\cdots z(P_N)}\, e^{-\Delta E/k_\mathrm{B}T}
\qquad \text{(N19, eq. 12)},
```

where $`z`$ are the internal partition functions (Chapter 2, §§2.1.4–2.1.6). Each row
stores the energy $`\Delta E`$ released by the forward reaction (positive for an
exothermic forward reaction), so that $`e^{-\Delta E/k_\mathrm{B}T}`$ is the Saha
factor (e.g. $`e^{-13.6\ \mathrm{eV}/k_\mathrm{B}T}`$ for row 2), and the mass factor
$`(\prod_i m_{R_i} / \prod_i m_{P_i})^{3/2}`$. The values of $`\Delta E`$ follow from
the species energies defined by the Saha rows (Table 3.1).

**Photodissociation.** For a forward reaction that emits a photon (radiative
association, recombination or charge transfer), the reverse photoprocess by the
local blackbody field is
reduced by the continuum optical depth $`\tau_\mathrm{cont}`$ (N19, eq. 13):

```math
k_\mathrm{rev} = \left(1 - e^{-\tau_\mathrm{cont}}\right) k_\mathrm{fwd} K_\mathrm{eq}(T).
```

$`1 - e^{-\tau}`$ is evaluated as $`\tau - \tau^2/2`$ for
$`\tau \le 10^{-3}`$, so $`k_\mathrm{rev} \propto \tau`$ in thin gas.
$`\tau_\mathrm{cont}`$ is taken on the column $`\rho L`$ of the continuum cooling
(`ChemShielding::cnt_column`; Chapter 6, §§6.1.2 and 6.1.7), so the cooling and the photoprocesses
of a cell see the same length; for $`\rho L = 0`$ the photoprocesses vanish.

**Hydrogen entrance states.** Let $`b_n=x_n/x_n^{\rm LTE}`$, where $`x_n`$ is the
fraction of neutral H in shell $`n`$. A forward branch of fraction $`f_n`$ that
produces H(1s) + H($`n`$) contributes $`k_{\rm fwd}K_{\rm eq}f_n b_1 b_n`$
to the reverse rate. For He + H($`n`$) the factor is $`b_n`$. Each factor tends
to one in LTE. The implementation combines the entrance energy and the
endothermic threshold before exponentiating, so it can evaluate a
photoexcited entrance channel even when its Boltzmann weight underflows.

The kernel solves local statistical equilibrium for five H shells at the
current temperature and electron and neutral-H densities. It includes
collisions, spontaneous and stimulated transitions, pumping by the external
spectrum, and 2s two-photon decay. Line escape follows Omukai (2001, Appendix B) using a
half-Jeans core radius (at the current temperature, whatever the columns the host
passes), the local free-fall time and zero continuum absorption
at the line. It neglects chemical injection into individual excited shells
and time-dependent line transport. Grain extinction in the atomic lines
and an external line spectrum distinct from the supplied continuum are
outside this closure.

For mutual neutralization (rows 15, 64, 65 and 82), the adopted low-energy branching fractions
into shells 1, 2 and 3 are 0.000011, 0.025 and 0.974989. These approximate
low-energy cross-section ratios, with the shell-2 fraction estimated near
0.3 eV (Stenrup, Larson & Elander 2009). For dissociative recombination (rows 17, 36 and 62),
the model uses one excited H($`n=2`$) fragment, the low-energy, vibrationally cold ion
approximation (van der Zande et al. 1996 for H₂⁺; Tanabe et al. 1994 for HeH⁺). The
total forward coefficient and equilibrium partition
functions retain the network's internal-state averaging. Accurate predictions
for vibrationally excited ions require state-resolved rates. The
chemistry energy equation continues to use the net species changes.

The deuterium rows (62, 64, 65 and 82) take the fractions of the H rows and the
populations $`b_n`$ of H also for the levels of D (an approximation: the Lyα line of D is
less opaque than that of H, so in gas where H traps it the excited levels of D
are populated less). In low-density gas both are far below LTE and the
$`n = 1`$ term sets the weight of the neutralization rows. Without the weights
D would act as a catalyst of the ionization of H in an external field that destroys H⁻:
H + D → H⁺ + D⁻ or H⁻ + D⁺ (the reverses of rows 65 and 82), charge exchange with H
(D⁻ + H → D + H⁻, D⁺ + H → D + H⁺) and H⁻ + γ → H + e return D and leave H⁺ + e.

**Photon reverse of case-B recombination** (`ChemParams::photo_reverse_levels`,
default `populations`). Row 2 (H⁺ + e → H + γ) is case B, i.e. recombination
into $`n \ge 2`$; its reverse is photoionization from $`n \ge 2`$. Detailed
balance per level in the diluted field $`(1 - e^{-\tau})B_\nu(T)`$, written
against total neutral H with the $`K_\mathrm{eq}`$ of the row, gives

```math
k_{\mathrm{rev},2} = \left(1 - e^{-\tau_\mathrm{cont}}\right) k_{\mathrm{fwd},2} K_\mathrm{eq}\, W,\qquad
W = b_2\left[4s f_{2s} + \tfrac{4}{3}(1-s) f_{2p}\right] + f_3 b_3 + f_4 b_4 + \left(f_5 + f_{>5}\right) b_5,
```

with $`f_n = \alpha_n/\alpha_\mathrm{B}`$ the fraction of case-B recombination
that goes directly into level $`n`$ ($`2s`$ and $`2p`$ separately, $`n \ge 3`$
summed over $`l`$ and the $`l`$ sublevels taken statistically),
$`f_{>5} = 1 - f_{2s} - f_{2p} - f_3 - f_4 - f_5`$, and $`s`$ the share of 2s
in $`n = 2`$ from the excitation solve (1/4 when collisional $`l`$-mixing
dominates, below 1/4 when 2s two-photon decay empties it). In LTE every
$`b = 1`$ and $`s = 1/4`$, so $`W = 1`$ and the reverse above is recovered.
This is the level-resolved form of Omukai (2001, App. B, eqs. B52, C2, C3:
photoionization with the actual level populations, recombination with the LTE
weights). `lte` sets $`W = 1`$. With
`PhotoReverseField::Mix` ([parameters.md](../parameters.md#photon-reverse-field-metal_photo_reverse_field)) the grain term, a field at
$`T_\mathrm{gr}`$, carries $`W`$ with $`b_n`$ taken against LTE at
$`T_\mathrm{gr}`$ and $`f_n(T_\mathrm{gr})`$.

Levels above $`n = 5`$ are taken at $`b_5`$, for the following reason
(derivation, to order of magnitude). A level fed by recombination and emptied by photoionization (rate
$`\Gamma_n`$) and radiative decay ($`A_n`$) returns a fraction
$`\Gamma_n/(\Gamma_n + A_n)`$ of its recombinations by photoionization; at
3700 K, $`\Gamma_n^\mathrm{LTE} \sim 10^{4}`$–$`10^{5}\ \mathrm{s^{-1}}`$
against $`A_n \sim 10^{5}`$–$`10^{7}\ \mathrm{s^{-1}}`$ for $`n = 6`$–20, so
the fraction is about 0.03–0.1. Levels in Saha equilibrium with the actual
$`n_e n_p`$ ($`b = n_e n_p/(n_\mathrm{HI}K_\mathrm{eq})`$) would return all of
them (times $`1 - e^{-\tau}`$), which overestimates the term at these
temperatures and would cancel most of the net recombination in cold,
dust-thick gas, where the field cannot ionize these levels. The excitation
solve has no recombination feeding, so where recombination sets the
population of $`n \ge 3`$ the weight of these levels is low.

The reverse of row 7 (H⁻ + γ → H + e) is not changed: the photodetachment
rate per H⁻ does not depend on the H level populations. The D recombination
(row 51, also case B) keeps $`W = 1`$; through D⁺ + H → D + H⁺ it adds an
ionization channel of order $`y(\mathrm{D})/(y(\mathrm{H})\,W)`$ of the H one
(about $`10^{-3}`$ for $`W = 0.02`$).

$`f_n(T)`$ is a table at $`\log_{10} T = 1.0, 1.1, \dots, 6.0`$ (held at the
ends, linear in $`\log T`$ between nodes; `hydrogen_excitation.h`,
`recombination_fractions_table`). It is computed by
`tools/python/gen_h_level_recombination.py` from the exact non-relativistic
hydrogenic bound-free cross sections (dipole length form, Bethe & Salpeter
1957, §§69–71; Coulomb functions integrated numerically) and the Milne
relation, and divided by the case-B fit of row 2 (Hui & Gnedin 1997). Checks:
the threshold cross section of 1s is 6.304×10⁻¹⁸ cm²; at 10⁴ K the ten
$`\alpha_{nl}`$ with $`n \le 4`$ agree with Osterbrock & Ferland (2006,
Table 2.1) within 0.5 % (the rounding of that table); $`\sum_{n \ge 2}\alpha_n`$
(exact to $`n = 12`$, a Kramers tail scaled to $`n = 12`$ above) is
0.988–1.005 $`\alpha_\mathrm{B}`$ of the fit between 10 K and 10⁶ K, the
difference being absorbed in $`f_{>5}`$. Halving the radial step or doubling
the outer radius changes $`f_n`$ by at most 3.4×10⁻⁴ (relative). At 3700 K
(interpolated) $`f_{2s} = 0.069`$, $`f_{2p} = 0.174`$, $`f_3 = 0.155`$,
$`f_4 = 0.108`$, $`f_5 = 0.079`$, $`f_{>5} = 0.416`$.

The weight is evaluated with the populations of the current iterate and is
held fixed in the Jacobian, as the entrance-state factors of rows 15, 17,
36, 62, 64, 65 and 82.

### 3.1.3 Interpolation between the v = 0 and LTE limits

Collisional dissociation rates are interpolated between the limit in which
H₂ is in its vibrational ground state ($`v = 0`$) and the LTE limit (Glover &
Abel 2008, hereafter GA08, §2.1.3):

```math
\log_{10} k = \frac{n_\mathrm{H}/n_\mathrm{cr}}{1 + n_\mathrm{H}/n_\mathrm{cr}} \log_{10} k_\mathrm{LTE}
 + \frac{1}{1 + n_\mathrm{H}/n_\mathrm{cr}} \log_{10} k_{v=0},
```

```math
\frac{1}{n_\mathrm{cr}} = \frac{y_\mathrm{H}}{n_\mathrm{cr,H}} + \frac{2 y_\mathrm{H_2}}{n_\mathrm{cr,H_2}} + \frac{y_\mathrm{He}}{n_\mathrm{cr,He}},
```

with $`T_4 = T/10^4`$ K and

- $`n_\mathrm{cr,H} = 10^{\,3.0 - 0.416 \log_{10} T_4 - 0.327 (\log_{10} T_4)^2}`$ cm⁻³,
- $`n_\mathrm{cr,H_2} = 10^{\,4.845 - 1.3 \log_{10} T_4 + 1.62 (\log_{10} T_4)^2}`$ cm⁻³,
- $`n_\mathrm{cr,He} = 10^{\,5.0792 [1 - 1.23\times10^{-5} (T - 2000)]}`$ cm⁻³.

For the HD reactions $`n_\mathrm{cr}`$ is multiplied by 100 (GA08, §2.1.7).

---

## 3.2 Implementation

### 3.2.1 Direction of each pair

Each reversible reaction is evaluated in one direction, and the other follows
from detailed balance (N19, eq. 10). Where the network table holds both
directions as separate rows, the forward rate of one of them is zero. Those
rows (11, 13, 20, 25, 40, 41, 43, 53, 58, 59, 67, 71, 74, 75, 93–97, 109 and
120) carry no rate of their own and are not listed in Table 3.2. Row 23 is
empty in the primordial network; in the metal network it is the
grain-catalysed H₂ formation (Chapter 4, §4.2.4).

For H₂⁺ + He ⇌ H + HeH⁺ the exothermic direction, row 31 (Glover & Savin
2009, hereafter GS09, TR37), is evaluated; the fit of the endothermic
direction, row 25 (GS09 TR33), has an activation temperature below the
reaction's $`|\Delta E|/k_\mathrm{B}`$ = 9749 K (§3.2.3).

### 3.2.2 Reverse rates replaced after detailed balance

The reverse rates of the following reactions replace those of detailed
balance.

| Row of the forward reaction | Reverse reaction | Reverse rate coefficient (cm³ s⁻¹ or cm⁶ s⁻¹; T in K) |
|---|---|---|
| 8 (H⁻ + H → H₂ + e) | H₂ + e → H⁻ + H | interpolation (§3.1.3) between GA08 No. 23, $`2.7\times10^{-8} T^{-1.27} e^{-43000/T}`$ ($`v=0`$), and $`k_8 K_\mathrm{eq}`$ (LTE) |
| 15, 17, 36, 62, 64, 65, 82 | ion-pair formation or associative ionization | entrance-state weighting (§3.1.2) |
| 2 (H⁺ + e → H + γ, case B) | photoionization from $`n \ge 2`$ | $`(1-e^{-\tau})k_\mathrm{fwd}K_\mathrm{eq}\,W`$ (§3.1.2, `photo_reverse_levels = populations`) |
| 19 (3H → H₂ + H) | H₂ + H → 3H | interpolation between GA08 No. 9 ($`v=0`$) and $`k_{19} K_\mathrm{eq}`$ (LTE) |
| 12, 21, 37 (H₂ + e, H₂, He → 2H + …) | three-body H₂ formation | $`k_\mathrm{LTE} K_\mathrm{eq}`$ with the LTE branch of GA08 Nos. 8, 10, 11 |
| 47, 48, 49 (HD + e, He, H₂ → H + D + …) | three-body HD formation | $`k_\mathrm{LTE} K_\mathrm{eq}`$ with the LTE branch of GA08 Nos. 111, 110, 109 (= Nos. 111, 11, 10) |
| 50 (HD + H → 2H + D) | 2H + D → HD + H | $`k_{19}`$ (three-body HD formation taken equal to three-body H₂ formation); the LTE branch of row 50 is $`k_{19}/K_{\mathrm{eq},50}`$ |
| 68 (D⁻ + H → HD + e) | HD + e → H + D⁻ | interpolation with $`n_\mathrm{cr,HD}`$ between GA08 No. 57, $`1.35\times10^{-9} T^{-1.27} e^{-43000/T}`$, and $`k_{68} K_\mathrm{eq}`$ |
| 1, 3 (H, He + e → ion + 2e) | three-body recombination | 0 when $`n_\mathrm{H} < n_\mathrm{cr}`$ (§3.1.3) |

The three-body formation rates of H₂ with H₂ or He as third body thus follow
from the LTE dissociation rates. For the reactions of this table, $`k_\mathrm{fwd}/k_\mathrm{rev}`$ differs from
$`K_\mathrm{eq}`$ unless $`n_\mathrm{H} \gg n_\mathrm{cr}`$, so the network does not
relax to the Saha equilibrium there.

### 3.2.3 Temperature limits

An endothermic reaction needs a collision energy of at least its
$`|\Delta E|`$, so the effective activation temperature
$`E_\mathrm{eff} = -\mathrm{d}\ln k/\mathrm{d}(1/T)`$ of its rate satisfies
$`E_\mathrm{eff} \ge |\Delta E|/k_\mathrm{B} - 1.5\,T`$ for reactants without
internal energy (Tolman 1920; Truhlar 1978). Below the temperature
$`T_\mathrm{h}`$ where a fit's $`E_\mathrm{eff}`$ reaches this bound, the fit is
held at its threshold: the prefactor $`k\,e^{|\Delta E|/k_\mathrm{B}T}`$ keeps its
value at $`T_\mathrm{h}`$, so that

```math
k(T) = k(T_\mathrm{h})\, \exp\!\left[-\frac{|\Delta E|}{k_\mathrm{B}}\left(\frac{1}{T} - \frac{1}{T_\mathrm{h}}\right)\right], \qquad T < T_\mathrm{h},
```

with $`|\Delta E|`$ of the reaction table. The reverse rate from detailed
balance then varies below $`T_\mathrm{h}`$ only through the partition functions
and the translational factor of $`K_\mathrm{eq}`$. At and above
$`T_\mathrm{h}`$ the fit is used unchanged. A fit used for a second reaction (D
for H) keeps its $`T_\mathrm{h}`$ and is held with the second reaction's own
$`|\Delta E|`$.

- **Collisional ionization of H, He, He⁺ and D** (rows 1, 3, 5, 69; GA08
  Nos. 12, 17, 18): $`T_\mathrm{h}`$ = 7496.5, 9354.9 and 32914.8 K for H (and
  D), He and He⁺ ($`|\Delta E|/k_\mathrm{B}`$ = 157803, 285325 and 631485 K).
- **LiH radiative association** (row 118; Bovino et al. 2011, hereafter B11, No. 3): the fit has a minimum at
  $`T_\ast = [13193^3/(3 \times 4065)]^{1/2}`$ K = 13722.2 K. Above $`T_\ast`$
  the rate is held at its value at $`T_\ast`$.
- **H⁻ + e → H + 2e and D⁻ + e** (rows 14, 79; GA08 No. 14):
  $`T_\mathrm{h}`$ = 112.2 K.
- **H⁻ + H → 2H + e and D⁻ + H** (rows 38, 80; GA08 No. 15): the fit for
  $`T_\mathrm{e} \ge 0.1`$ eV, with $`T_\mathrm{h}`$ = 2816.3 K. The branch that GA08
  gives below 0.1 eV, $`2.5634\times10^{-9}T_\mathrm{e}^{1.78186}`$ cm³ s⁻¹, is not
  used.
- For rows 14, 38, 79 and 80, $`T_\mathrm{h}`$ is computed from the H⁻ fits
  with $`|\Delta E|/k_\mathrm{B}`$ = 8754.36 K; rows 79 and 80 are held with their
  own $`|\Delta E|/k_\mathrm{B}`$ = 8757.40 K. Row 69 is held with its own
  $`|\Delta E|/k_\mathrm{B}`$ = 157846 K.
- **H + D → HD + γ** (row 54; GA08 No. 36): the branch for $`T \le 200`$ K
  is also used below 10 K in the primordial model; the metal model sets the
  rate to zero below 10 K.

- **Positive-exponential fits.** The full network holds rows 29 and 89 at
  11,648 K, row 33 at 15,132 K, and rows 123 and 124 at 22,491 K. Holding
  each fit at its minimum keeps the high-temperature rate bounded and
  non-negative, with continuous value and slope at the join. These
  implementation choices provide no physical prediction outside the source
  ranges. Above 10,000 K, the prescription likely overestimates the mutual
  neutralization rates. Row 57 has a separate hold with a slope discontinuity,
  described in §3.2.9.

### 3.2.4 Cosmic-ray reactions

Following the UMIST database (McElroy et al. 2013; N19 ref. 11), the rates
scale with the cosmic-ray ionization rate $`\zeta_\mathrm{CR}`$ normalized to
$`\zeta_0 = 1.36\times10^{-17}`$ s⁻¹ (Prasad & Huntress 1980):

- direct reactions (rows 131–136): $`k = \alpha\,\zeta_\mathrm{CR}/\zeta_0`$;
- reactions with cosmic-ray-induced photons (rows 137–139):
  $`k = \alpha\,(\zeta_\mathrm{CR}/\zeta_0)\,g_j/(1-\omega)`$, with
  $`\alpha = 1.3\times10^{-17}`$ s⁻¹, the grain albedo $`\omega = 0.6`$ and the
  dimensionless efficiency $`g_j`$ of reaction $`j`$ (0.2, 250 and 0.2 for rows
  137, 138 and 139; the factor $`\gamma`$ of Gredel et al. 1989).

$`\zeta_\mathrm{CR}`$ is attenuated by the column of the core (Chapter 7).

### 3.2.5 Saha rows

The 18 rows of Table 3.1 define the species energies and serve the
high-density Saha regime (Chapter 8). The ionization and dissociation
energies are those listed in N19 (§2), who take them from the KIDA database
(H- and He-bearing species), the Active Thermochemical Tables (D-bearing
species) and the NIST-JANAF tables (Li-bearing species, except LiH⁺ from
Stancil et al. 1996).

Table 3.1: Saha rows of the primordial network: 16 formation reactions and two
exchange reactions (rows 8 and 26). ΔE is the energy released by the
reaction.

| Row | Reaction | ΔE [eV] | ΔE/k_B [K] |
|---:|---|---:|---:|
| 2 | e⁻ + H⁺ → H + γ | 13.5984 | 157803 |
| 4 | e⁻ + He⁺ → He + γ | 24.5874 | 285325 |
| 6 | e⁻ + He²⁺ → He⁺ + γ | 54.4172 | 631485 |
| 7 | H + e⁻ → H⁻ + γ | 0.7544 | 8754 |
| 9 | H + H⁺ → H₂⁺ + γ | 2.6507 | 30760 |
| 46 | H⁺ + He → HeH⁺ + γ | 1.8106 | 21011 |
| 51 | e⁻ + D⁺ → D + γ | 13.6021 | 157846 |
| 54 | H + D → HD + γ | 4.5137 | 52380 |
| 60 | H⁺ + D → HD⁺ + γ | 2.6677 | 30957 |
| 63 | e⁻ + D → D⁻ + γ | 0.7547 | 8757 |
| 101 | e⁻ + Li⁺ → Li + γ | 5.3917 | 62568 |
| 104 | e⁻ + Li → Li⁻ + γ | 0.6180 | 7172 |
| 113 | H⁺ + Li → LiH⁺ + γ | 8.3516 | 96917 |
| 118 | H + Li → LiH + γ | 2.4145 | 28019 |
| 121 | e⁻ + Li²⁺ → Li⁺ + γ | 75.6415 | 877783 |
| 122 | e⁻ + Li³⁺ → Li²⁺ + γ | 122.4559 | 1421042 |
| 8 | H + H⁻ → H₂ + e⁻ | 3.7237 | 43211 |
| 26 | H₂ + H₂⁺ → H + H₃⁺ | 1.6793 | 19487 |

### 3.2.6 Reaction table

Table 3.2 lists every row with a rate coefficient. "N19" gives the N19 label,
and "rev" marks a row that carries the reverse of that N19 reaction. The
source column names the reference that gives the expression. "Fit of GA08 No. n" means the polynomial fit printed in GA08
Table A1 for reaction n; the coefficients in the code are those of the source.
"= row n" means the same law as row n.

Rows 2 and 6 use case B. Direct captures to the ground state are
omitted because their photons are assumed to reionize the same species
locally. Row 4 uses a mixture of cases A and B plus dielectronic
recombination. The treatment of the binding energy in the gas heat
(§6.2.6) makes a separate assumption about the escape of radiation.

Table 3.2: rows of the primordial network, their rate coefficients and sources.
Rate coefficients in s⁻¹, cm³ s⁻¹ or cm⁶ s⁻¹ for one-, two- or three-body
reactions; $`T`$ in K, $`T_\mathrm{e}`$ in eV. GA08 is Glover & Abel (2008), GS09
Glover & Savin (2009) and B11 Bovino et al. (2011). GS09 reaction codes: TR charge
transfer, MN mutual neutralization, AD associative detachment, DR dissociative
recombination, RA radiative association.

| Row | Reaction | N19 | Rate coefficient | Source |
|---:|---|---|---|---|
| 1 | H + e → H⁺ + 2e | H15 | $`\exp[\sum_{i=0}^{8} a_i (\ln T_\mathrm{e})^i]`$; limits §3.2.3 | GA08 No. 12 (Janev et al. 1987) |
| 2 | H⁺ + e → H + γ | H1 | $`2.753\times10^{-14}(315614/T)^{1.500}[1 + (115188/T)^{0.407}]^{-2.242}`$ (case B) | GA08 No. 13 (Ferland et al. 1992) |
| 3 | He + e → He⁺ + 2e | He3 | fit, 8th order in $`\ln T_\mathrm{e}`$; limits §3.2.3 | GA08 No. 17 (Janev et al. 1987) |
| 4 | He⁺ + e → He + γ | He1 | $`0.68 k_A + 0.32 k_B + k_\mathrm{di}`$; $`k_{A,B} = 10^{-11} T^{-1/2}(c_0 + c_1 \log_{10}T + c_2 \log_{10}^2 T + c_3 \log_{10}^3 T)`$, $`k_\mathrm{di} = 1.9\times10^{-3} T^{-1.5} e^{-473421/T}(1 + 0.3 e^{-94684/T})`$ | GA08 No. 19 and §2.1.4 |
| 5 | He⁺ + e → He²⁺ + 2e | He4 | fit, 8th order in $`\ln T_\mathrm{e}`$; limits §3.2.3 | GA08 No. 18 (Janev et al. 1987) |
| 6 | He²⁺ + e → He⁺ + γ | He5 | $`5.506\times10^{-14}(1262456/T)^{1.500}[1 + (460752/T)^{0.407}]^{-2.242}`$ (case B) | GA08 No. 20 (Ferland et al. 1992) |
| 7 | H + e → H⁻ + γ | H2 | $`10^{-17.845 + 0.762 x + 0.1523 x^2 - 0.03274 x^3}`$ ($`T < 6000`$ K), $`10^{-16.4199 + 0.1998 x^2 - 5.447\times10^{-3} x^4 + 4.0415\times10^{-5} x^6}`$; $`x = \log_{10}T`$ | GA08 No. 1 |
| 8 | H⁻ + H → H₂ + e | H3 | $`1.35\times10^{-9}\dfrac{T^{0.098493} + 0.32852 T^{0.5561} + 2.771\times10^{-7} T^{2.1826}}{1 + 6.191\times10^{-3} T^{1.0461} + 8.9712\times10^{-11} T^{3.0424} + 3.2576\times10^{-14} T^{3.7741}}`$ | Kreckel et al. (2010) |
| 9 | H + H⁺ → H₂⁺ + γ | H4 | $`10^{-18.20 - 3.194 x + 1.786 x^2 - 0.2072 x^3}`$, $`x = \log_{10}T`$ | Glover (2015a, App. A): fit of Latif et al. (2015), based on Coppola et al. (2011a) |
| 10 | H₂⁺ + H → H₂ + H⁺ | H5 | $`6.4\times10^{-10}`$ | GA08 No. 4 |
| 12 | H₂ + e → 2H + e | H16 | interpolation of $`4.49\times10^{-9}T^{0.11}e^{-101858/T}`$ and $`1.91\times10^{-9}T^{0.136}e^{-53407.1/T}`$ | GA08 No. 8 |
| 14 | H⁻ + e → H + 2e | H17 | fit, 8th order in $`\ln T_\mathrm{e}`$; limits §3.2.3 | GA08 No. 14 (Janev et al. 1987) |
| 15 | H⁻ + H⁺ → 2H | H11 | $`2.4\times10^{-6} T^{-1/2}(1 + T/20000)`$ | GA08 No. 5 and §2.1.1 (Croft et al. 1999) |
| 16 | H⁻ + H⁺ → H₂⁺ + e | H18 | $`6.9\times10^{-9}T^{-0.35}`$ ($`T \le 8000`$ K), $`9.6\times10^{-7}T^{-0.90}`$ | GA08 No. 16 |
| 17 | H₂⁺ + e → 2H | H12 | $`1.0\times10^{-8}`$ ($`T < 617`$ K), $`1.32\times10^{-6}T^{-0.76}`$ | GA08 No. 6 |
| 18 | H₂⁺ + H⁻ → H + H₂ | H19 | $`1.4\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 21 |
| 19 | 3H → H + H₂ | H6 | $`6\times10^{-32}T^{-1/4} + 2\times10^{-31}T^{-1/2}`$ | Forrey (2013) |
| 21 | 2H₂ → 2H + H₂ | H7 | interpolation of $`5.996\times10^{-30}T^{4.1881}(1 + 6.761\times10^{-6}T)^{-5.6881}e^{-54657.4/T}`$ and $`1.3\times10^{-9}e^{-53300/T}`$ | GA08 No. 10 |
| 22 | 2H → H + e + H⁺ | H14 | $`1.2\times10^{-17}T^{1.2}e^{-157803/T}`$ | Lenzuni et al. (1991), as given by Glover (2015a, App. A) |
| 24 | H₂ + He⁺ → H + H⁺ + He | He2 | $`3.70\times10^{-14}e^{-35/T}`$ | GA08 No. 24 (Barlow 1984) |
| 26 | H₂ + H₂⁺ → H + H₃⁺ | H8 | $`2.24\times10^{-9}T_{300}^{0.042}e^{-T/46600}`$ | GS09 TR1 |
| 27 | H₃⁺ + H⁻ → 2H₂ | H23 | $`2.3\times10^{-7}T_{300}^{-0.5}`$ | GS09 MN18 |
| 28 | He⁺ + H → H⁺ + He | He6 | $`1.2\times10^{-15}T_{300}^{0.25}`$ | GA08 No. 26 |
| 29 | He⁺ + H⁻ → H + He | He7 | $`2.32\times10^{-7}T_{300}^{-0.52}e^{T/22400}`$ | GA08 No. 28 |
| 30 | He⁺ + H₂ → H₂⁺ + He | He8 | $`7.2\times10^{-15}`$ | GA08 No. 25 |
| 31 | HeH⁺ + H → H₂⁺ + He | He12 rev | $`1.04\times10^{-9}T_{300}^{0.13}e^{-T/33100}`$ | GS09 TR37 |
| 32 | HeH⁺ + H₂ → H₃⁺ + He | He13 | $`1.53\times10^{-9}T_{300}^{0.24}e^{-T/14800}`$ | GS09 TR39 |
| 33 | H₂⁺ + H⁻ → H₃⁺ + e | H20 | $`2.7\times10^{-10}T_{300}^{-0.485}e^{T/31200}`$ | GS09 AD13 |
| 34 | H₃⁺ + e → H + H₂ | H9 | $`2.34\times10^{-8}T_{300}^{-0.52}`$ | GS09 DR4 |
| 35 | H₃⁺ + e → 3H | H10 | $`4.36\times10^{-8}T_{300}^{-0.52}`$ | GS09 DR5 |
| 36 | HeH⁺ + e → H + He | He14 | $`3.0\times10^{-8}T_{300}^{-0.47}`$ | GS09 DR14 |
| 37 | H₂ + He → 2H + He | He9 | interpolation of $`10^{-27.029 + 3.801\log_{10}T - 29487/T}`$ and $`10^{-2.729 - 1.75\log_{10}T - 23474/T}`$ | GA08 No. 11 |
| 38 | H⁻ + H → 2H + e | H13 | fit, 9th order in $`\ln T_\mathrm{e}`$; limits §3.2.3 | GA08 No. 15 (Janev et al. 1987) |
| 39 | H₂⁺ + H⁻ → 3H | H24 | $`1.4\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 22 |
| 42 | H⁻ + He → H + e + He | He10 | $`4.1\times10^{-17}T^2e^{-19870/T}`$ | GA08 No. 29 |
| 44 | H + H₂⁺ → H₃⁺ + γ | H21 | $`1.5\times10^{-17}T_{300}^{1.8}e^{20/T}`$ | GS09 RA6 |
| 45 | H₂ + H⁺ → H₃⁺ + γ | H22 | $`1.0\times10^{-20}`$ | Stancil et al. (1998) |
| 46 | H⁺ + He → HeH⁺ + γ | He11 | $`8.0\times10^{-20}T_{300}^{-0.24}e^{-T/4000}`$ | GS09 RA25 |
| 47 | HD + e → H + D + e | D4 | interpolation ($`n_\mathrm{cr,HD}`$) of $`5.09\times10^{-9}T^{0.128}e^{-103258/T}`$ and $`1.04\times10^{-9}T^{0.218}e^{-53070.7/T}`$ | GA08 No. 111 |
| 48 | HD + He → H + D + He | D5 | as row 37, with $`n_\mathrm{cr,HD}`$ | GA08 No. 110 |
| 49 | HD + H₂ → H + D + H₂ | D6 | as row 21, with $`n_\mathrm{cr,HD}`$ | GA08 No. 109 |
| 50 | HD + H → 2H + D | D7 | interpolation ($`n_\mathrm{cr,HD}`$) of $`6.67\times10^{-12}T^{1/2}e^{-(1 + 63593/T)}`$ and $`k_{19}/K_{\mathrm{eq},50}`$, the LTE value from detailed balance with the three-body HD formation 2H + D → HD + H, which is taken equal to row 19 (§3.2.2), so that row 50 and its reverse are in detailed balance in the LTE limit | GA08 No. 108 (= No. 9; low-density limit) |
| 51 | D⁺ + e → D + γ | D8 | = row 2 | GA08 No. 33 |
| 52 | D + H⁺ → D⁺ + H | D1 | $`2.0\times10^{-10}T^{0.402}e^{-37.1/T} - 3.31\times10^{-17}T^{1.48}`$ ($`T < 2\times10^5`$ K), $`3.44\times10^{-10}T^{0.35}`$ | GA08 No. 34 |
| 54 | H + D → HD + γ | D9 | $`10^{-25}\sum_{i=0}^{5} b_i(\ln T)^i`$ ($`T < 200`$ K), $`10^{-25}\exp[\sum_{i=0}^{5} c_i(\ln T)^i]`$; §3.2.3 | GA08 No. 36 |
| 55 | D + H₂ → H + HD | D2 | $`10^{\sum_{i=0}^{5} d_i(\log_{10}T)^i}`$ ($`T < 2000`$ K), $`3.17\times10^{-10}e^{-5207/T}`$ | GA08 No. 37 |
| 56 | HD⁺ + H → H⁺ + HD | D10 | $`6.4\times10^{-10}`$ | GA08 No. 38 |
| 57 | D⁺ + H₂ → H⁺ + HD | D3 | $`(0.417 + 0.846\log_{10}T - 0.137\log_{10}^2T)\times10^{-9}`$ (`dplus_h2_rate = ga08`, the default); $`1.6`$, $`2.1`$ or $`1.5\times10^{-9}`$ (`constant`, `langevin`, `faure2024`) | GA08 No. 39; §3.2.9 |
| 60 | D + H⁺ → HD⁺ + γ | D11 | $`3.9\times10^{-19}T_{300}^{1.8}e^{20/T}`$ | GA08 No. 42 |
| 61 | H + D⁺ → HD⁺ + γ | D12 | $`3.9\times10^{-19}T_{300}^{1.8}e^{20/T}`$ | GA08 No. 43 |
| 62 | HD⁺ + e → H + D | D13 | $`7.2\times10^{-8}T^{-1/2}`$ | GA08 No. 44 |
| 63 | D + e → D⁻ + γ | D14 | = row 7 | GA08 No. 51 |
| 64 | D⁺ + D⁻ → 2D | D15 | = row 15 | GA08 No. 68 |
| 65 | H⁺ + D⁻ → H + D | D16 | = row 15 | GA08 No. 67 |
| 66 | H⁻ + D → H + D⁻ | D17 | $`6.4\times10^{-9}T_{300}^{0.41}`$ | GA08 No. 53 |
| 68 | D⁻ + H → HD + e | D18 | $`0.5 \times`$ row 8 | GA08 No. 55 (0.5 $`k_2`$), with $`k_2`$ from row 8 |
| 69 | D + e → D⁺ + 2e | D19 | = row 1 | GA08 No. 45 |
| 70 | He⁺ + D → D⁺ + He | D20 | $`1.1\times10^{-15}T_{300}^{0.25}`$ | GA08 No. 46 |
| 72 | H₂⁺ + D → H + HD⁺ | D21 | $`1.07\times10^{-9}T_{300}^{0.062}e^{-T/41400}`$ | GA08 No. 48 |
| 73 | HD⁺ + D → HD + D⁺ | D22 | $`6.4\times10^{-10}`$ | GA08 No. 49 |
| 76 | HD + e → D + H⁻ | D23 | $`1.35\times10^{-9}T^{-1.27}e^{-43000/T}`$ | GA08 No. 58 |
| 77 | H⁺ + D⁻ → HD⁺ + e | D24 | $`1.1\times10^{-9}T_{300}^{-0.4}`$ | GA08 No. 60 |
| 78 | D⁺ + H⁻ → HD⁺ + e | D25 | $`1.1\times10^{-9}T_{300}^{-0.4}`$ | GA08 No. 61 |
| 79 | D⁻ + e → D + 2e | D26 | = row 14; limits §3.2.3 | GA08 No. 63 |
| 80 | D⁻ + H → D + H + e | D27 | = row 38; limits §3.2.3 | GA08 No. 64 |
| 81 | D⁻ + He → D + He + e | D28 | $`1.5\times10^{-17}T^2e^{-19870/T}`$ | GA08 No. 65 |
| 82 | D⁺ + H⁻ → D + H | D29 | = row 15 | GA08 No. 66 |
| 83 | H₂⁺ + D⁻ → H₂ + D | D30 | $`1.7\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 69 |
| 84 | H₂⁺ + D⁻ → 2H + D | D31 | $`1.7\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 70 |
| 85 | HD⁺ + H⁻ → HD + H | D32 | $`1.5\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 71 |
| 86 | HD⁺ + H⁻ → D + 2H | D33 | $`1.5\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 72 |
| 87 | HD⁺ + D⁻ → HD + D | D34 | $`1.9\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 73 |
| 88 | HD⁺ + D⁻ → 2D + H | D35 | $`1.9\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 74 |
| 89 | He⁺ + D⁻ → He + D | D36 | $`3.03\times10^{-7}T_{300}^{-0.52}e^{T/22400}`$ | GA08 No. 79 |
| 90 | H₂⁺ + D → H₂ + D⁺ | D37 | $`6.4\times10^{-10}`$ | GA08 No. 81 |
| 91 | H₂⁺ + D → H⁺ + HD | D38 | $`1.0\times10^{-9}`$ | GA08 No. 82 |
| 92 | HD⁺ + H → H₂ + D⁺ | D39 | $`1.0\times10^{-9}`$ | GA08 No. 83 |
| 98 | He⁺ + HD → He + HD⁺ | D40 | $`7.2\times10^{-15}`$ | GA08 No. 101 |
| 99 | He⁺ + HD → H⁺ + He + D | D41 | $`1.85\times10^{-14}e^{-35/T}`$ | GA08 No. 102 |
| 100 | He⁺ + HD → H + He + D⁺ | D42 | $`1.85\times10^{-14}e^{-35/T}`$ | GA08 No. 103 |
| 101 | Li⁺ + e → Li + γ | Li1 | $`1.036\times10^{-11}[\sqrt{T/107.7}\,(1 + \sqrt{T/107.7})^{0.6612}(1 + \sqrt{T/1.177\times10^7})^{1.3388}]^{-1}`$ | B11 No. 11 (Verner & Ferland 1996) |
| 102 | H⁻ + Li⁺ → H + Li | Li2 | $`6.3\times10^{-9}T^{-1/2}(1 + T/14000)`$ | B11 No. 12 |
| 103 | H⁺ + Li⁻ → H + Li | Li6 | $`2.3\times10^{-6}T^{-1/2}`$ | B11 No. 14 |
| 104 | Li + e → Li⁻ + γ | Li7 | $`6.1\times10^{-17}T^{0.58}e^{-T/17200}`$ | B11 No. 8 |
| 105 | H⁺ + Li → H + Li⁺ | Li8 | $`2.5\times10^{-40}T^{7.9}e^{-T/1210}`$ | B11 No. 6 |
| 106 | H⁺ + Li → H + Li⁺ + γ | Li3 | $`1.7\times10^{-13}T^{-0.051}e^{-T/282000}`$ | B11 No. 7 |
| 107 | H⁻ + Li → LiH + e | Li9 | $`4.0\times10^{-10}`$ | B11 No. 4 |
| 108 | H + Li⁻ → LiH + e | Li10 | $`4.0\times10^{-10}`$ | B11 No. 13 |
| 110 | H⁺ + LiH → H + LiH⁺ | Li11 | $`1.0\times10^{-9}`$ | B11 No. 17 |
| 111 | H + LiH → H₂ + Li | Li4 | $`2.0\times10^{-12}T e^{-T/1200}`$ | B11 No. 15 |
| 112 | H + Li⁺ → LiH⁺ + γ | Li12 | $`1.4\times10^{-20}T^{-0.9}e^{-T/7000}`$ | B11 No. 10 |
| 113 | H⁺ + Li → LiH⁺ + γ | Li13 | $`5.3\times10^{-14}T^{-0.49}`$ | B11 No. 5 |
| 114 | H⁺ + LiH → H₂ + Li⁺ | Li14 | $`1.0\times10^{-9}`$ | B11 No. 18 |
| 115 | LiH⁺ + e → H + Li | Li15 | $`3.9\times10^{-6}T^{-0.70}e^{-T/1200}`$ | B11 No. 22 |
| 116 | H + LiH⁺ → H₂⁺ + Li | Li16 | $`9.0\times10^{-10}e^{-66400/T}`$ | B11 No. 20 |
| 117 | H + LiH⁺ → H₂ + Li⁺ | Li17 | $`8.7\times10^{-10}T^{0.040}e^{T/5.92\times10^8}`$ | B11 No. 19 |
| 118 | H + Li → LiH + γ | Li5 | $`4.0\times10^{-20}\exp[-T/4065 + (T/13193)^3]`$; §3.2.3 | B11 No. 3 |
| 119 | H₂⁺ + Li → H⁺ + LiH | Li18 | $`6.3\times10^{-10}e^{-2553/T}`$ ($`T < 500`$ K), $`7.2\times10^{-14}T^{1.18}e^{-1470/T}`$ | B11 No. 9 |
| 121 | Li²⁺ + e → Li⁺ + γ | Li19 | $`1.87\times10^{-11}T_{300}^{-0.641}e^{-T/1.76\times10^6} + 5.34\times10^{-8}T_{300}^{-1.23}e^{-9.23\times10^5/T}`$; note below the table | Lepp et al. (2002, Table 1, Nos. 11, 12) |
| 122 | Li³⁺ + e → Li²⁺ + γ | Li20 | $`4.83\times10^{-11}T_{300}^{-0.621}e^{-T/1.67\times10^6}`$ | Lepp et al. (2002) |
| 123 | D⁻ + Li⁺ → D + Li | Li21 | $`3.71\times10^{-7}T_{300}^{-0.51}e^{T/44100}`$ | Lepp et al. (2002) |
| 124 | D⁺ + Li⁻ → D + Li | Li22 | $`2.28\times10^{-7}T_{300}^{-0.51}e^{T/44100}`$ | Lepp et al. (2002) |
| 125 | Li + e → Li⁺ + 2e | Li23 | $`3.11\times10^{-8}T_{300}^{0.163}e^{-62700/T}`$ | Lepp et al. (2002) |
| 126 | Li⁺ + e → Li²⁺ + 2e | Li24 | $`5.67\times10^{-12}T_{300}^{0.715}e^{-8.77\times10^5/T}`$ | Lepp et al. (2002) |
| 127 | Li²⁺ + e → Li³⁺ + 2e | Li25 | $`1.70\times10^{-12}T_{300}^{0.709}e^{-1.42\times10^6/T}`$ | Lepp et al. (2002) |
| 128 | Li + 2H → LiH + H | Li26 | $`2.5\times10^{-29}/T`$ | Mizusawa et al. (2005, Table 1, No. 2) |
| 129 | Li + H + H₂ → LiH + H₂ | Li27 | $`4.1\times10^{-30}/T`$ | Mizusawa et al. (2005, Table 1, No. 3) |
| 130 | H₂ + Li → H₂ + e + Li⁺ | — | $`9.9\times10^{-9}T^{1/2}e^{-62568/T}`$ | Ashton & Hayhurst (1973) (§3.2.7) |
| 131 | H + CR → H⁺ + e | CR1 | $`5.98\times10^{-18}\,\zeta_\mathrm{CR}/\zeta_0`$ | McElroy et al. (2013) |
| 132 | H₂ + CR → H⁺ + H + e | CR2 | $`2.86\times10^{-19}\,\zeta_\mathrm{CR}/\zeta_0`$ | McElroy et al. (2013) |
| 133 | H₂ + CR → H₂⁺ + e | CR3 | $`1.20\times10^{-17}\,\zeta_\mathrm{CR}/\zeta_0`$ | McElroy et al. (2013) |
| 134 | H₂ + CR → 2H | CR4 | $`1.30\times10^{-18}\,\zeta_\mathrm{CR}/\zeta_0`$ | McElroy et al. (2013) |
| 135 | H₂ + CR → H⁺ + H⁻ | CR5 | $`3.90\times10^{-21}\,\zeta_\mathrm{CR}/\zeta_0`$ | McElroy et al. (2013) |
| 136 | He + CR → He⁺ + e | CR6 | $`6.50\times10^{-18}\,\zeta_\mathrm{CR}/\zeta_0`$ | McElroy et al. (2013) |
| 137 | H + CR photon → H⁺ + e | CR7 | $`\alpha(\zeta_\mathrm{CR}/\zeta_0)\,0.2/(1-\omega)`$ | McElroy et al. (2013) |
| 138 | H⁻ + CR photon → H + e | CR8 | $`\alpha(\zeta_\mathrm{CR}/\zeta_0)\,250/(1-\omega)`$ | McElroy et al. (2013) |
| 139 | He + CR photon → He⁺ + e | CR9 | $`\alpha(\zeta_\mathrm{CR}/\zeta_0)\,0.2/(1-\omega)`$ | McElroy et al. (2013) |

The reference numbers of N19 Table 1 for these rows are: (1) GA08, (2)
Kreckel et al. 2010, (3) Coppola et al. 2011b, (4) Forrey 2013, (5) GS09, (6)
Lenzuni et al. 1991, (7) Stancil et al. 1998, (8) B11, (9) Lepp et al. 2002,
(10) Mizusawa et al. 2005 and (11) McElroy et al. 2013.

Row 121 is the sum of radiative (first term) and dielectronic (second term)
recombination. Dielectronic capture excites the 1s electron of the hydrogenic ion
(1s–2p, $`1.07\times10^6`$ K), so it vanishes below about $`10^5`$ K, where radiative
recombination sets the rate.

### 3.2.7 Collisional ionization of Li by H₂

Row 130, H₂ + Li → H₂ + e + Li⁺, is the Li reaction of the collisional
ionization of alkali metals by H₂ (Ashton & Hayhurst 1973; N21, eq. 6). The
activation energy is the ionization energy of Li (row 101, 5.3917 eV).

### 3.2.8 Minimal network

`Nakauchi2019_Minimal` follows 15 species: H, H₂, e⁻, H⁺, H₂⁺, H₃⁺, H⁻, He,
He⁺, D, HD, D⁺, Li, LiH and Li⁺. Its reactions are the minimal network of N19
(§3.3, Table 2), the 18 reactions needed without cosmic rays and the 5 needed
only with them (H11, H12, H13, He1 and He2), together with row 130 and the 9
cosmic-ray rows.

Table 3.3: reactions of the minimal network, by row of Table 3.2. ∗: needed
only with cosmic rays (N19, Table 2).

| N19 Table 2 | Rows |
|---|---|
| H1–H10 | 2, 7, 8, 9, 10, 19, 21, 26, 34, 35 |
| D1–D3 | 52, 55, 57 |
| Li1–Li5 | 101, 102, 106, 111, 118 |
| H11∗, H12∗, H13∗, He1∗, He2∗ | 15, 17, 38, 4, 24 |
| — | 130, 131–139 |

The rate coefficients are those of Table 3.2. Of the reverse rates of
§3.2.2, the minimal network keeps those of rows 8, 15, 17, 19 and 21. It omits the
collisional ionization of H (rows 1 and 22) and He (row 3) and the H–He charge transfer
(row 28 and its reverse). In an external Lyman–Werner field the gas reaches ~8000 K, where
the collisional ionization of H supplies electrons for the H₂ formation, so the onset of
H₂ cooling differs from that of the full network.

### 3.2.9 D⁺ + H₂ → H⁺ + HD (row 57)

`ChemParams::dplus_h2_rate` selects the rate coefficient of row 57, the main source of
HD in cold gas. The default is `ga08`. Figure 3 of Galli & Palla (2002) shows
Gerlich's calculation points at about 30–600 K. Between 600 K and
10,000 K the polynomial is used outside this range. Above 10,000 K the code holds the rate at
1.609 × 10⁻⁹ cm³ s⁻¹, 0.77 times the Langevin rate of `langevin`
(2.1 × 10⁻⁹ cm³ s⁻¹). The rate is continuous at the hold and its slope jumps
to zero. A floor of zero applies to the polynomial at very low temperatures.

Table 3.4: options of `dplus_h2_rate`, with the rate coefficient k of row 57 and
the works that use it.

| `dplus_h2_rate` | k (cm³ s⁻¹) | Used by |
|---|---|---|
| `ga08` (default) | $`(0.417 + 0.846\log_{10}T - 0.137\log_{10}^2T)\times10^{-9}`$: 1.13, 1.37, 1.56, 1.64 × 10⁻⁹ at 10, 30, 100, 200 K | Glover & Abel (2008) No. 39 = Galli & Palla (2002) Table 1 (2), a fit to the calculation of Gerlich (1982) |
| `constant` | 1.6 × 10⁻⁹ at every T | AREPO `CHEMISTRY_SC` with `CHEM_HIRANO` |
| `langevin` | 2.1 × 10⁻⁹ at every T | Smith, Adams & Alge (1982, Table 1, k_L); Galli & Palla (1998) D8; Stancil, Lepp & Dalgarno (1998); KROME (Grassi et al. 2014); the original AREPO `CHEMISTRY_SC` |
| `faure2024` | 1.5 × 10⁻⁹ at every T | Faure et al. (2024, Table 1, D5), "representative" of Honvault & Scribano (2013a) and the experiments |

Table 3.5: values of k in the literature, in 10⁻⁹ cm³ s⁻¹.

| Source | Method | Value |
|---|---|---|
| Smith, Adams & Alge (1982), Table 1 | selected-ion flow tube (SIFT), normal H₂ | 2.2 (205 K), 1.7 (295 K), ±20 %; k_L = 2.1, adopted for interstellar-cloud temperatures, also for normal H₂ |
| Fehsenfeld et al. (1974), quoted by Bhowmick et al. (2018, §3.3) and Smith et al. (1982) | flowing afterglow, normal H₂ | about 1.0 (+0.5/−0.25) at 200–278 K; above 0.7 at 80 K (uncertain) |
| Villinger et al. (1982), quoted by Bhowmick et al. (§1) | drift tube | 1.1 (295 K) |
| Gerlich (1992), quoted by Honvault & Scribano (2013a) and Bhowmick et al. | merged beams | about 1.6, nearly constant, 180–350 K (a figure in the original) |
| Honvault & Scribano (2013b, the correction to 2013a), Table 1 | TIQM / SQM, j = 0, VLABP surface | TIQM 1.35 (10 K), 1.48 (20 K), 1.59 (50 K), 1.66 (100 K); SQM 1.75, 1.80, 1.83, 1.86 |
| Bhowmick et al. (2018), Table 2 | RPMD / QCT, ARTSP surface, R_N = 12 Å | RPMD 1.34, 1.91, 2.00, 2.01 and QCT 1.38, 1.53, 1.57, 1.60 at 20, 50, 75, 100 K |
| Bhowmick et al. (2018), Table 3 | RPMD at 20 K for R_N = 12, 20, 30 Å | 1.34, 1.79, 1.88 (at 50 K: 1.91, 1.78, 1.76) |
| Lara et al. (2015) | exact quantum, p-H₂ (j = 0) | σ_r/σ_L averaged over 1–150 K: 0.78; 0.78 × 2.1 = 1.6 (derived here; the paper prints no rate coefficient) |
| Gerlich & Schlemmer (2002), as tabulated by González-Lezana et al. (2013, Table I) | statistical theory | 1.44 (40 K), 1.48 (50 K), 1.57 (100 K) |
| McCarroll (2011), quoted by Bhowmick et al. (§3.3) | statistical mixing model | about 2.1 at 10 K for normal and para-H₂, rising slightly to 100 K; about 0.6 for ortho-H₂ |

The measurements span 1.0–2.2 × 10⁻⁹ and disagree with each other. The 16 values of
Bhowmick et al. (2018, Table 2: TIQM, SQM, QCT and RPMD at 20, 50, 75, 100 K) span
1.34–2.01 with mean 1.69; the RPMD value at 20 K is not converged in R_N (Table 3), and
without it the mean is 1.71. The TIQM, QCT and Lara values at 50–100 K (1.53–1.66) are
within 5 % of 1.6; the SQM values are 14–16 % above it, the RPMD values 19–26 % above.
The TIQM and SQM rows of González-Lezana et al. (2013, Table I) at 15 a₀ (0.57–1.44) are
not converged in the asymptotic range (§IV of that paper) and are not used. The
calculations are for p-H₂ (j = 0), or j = 0 and 1 for TIQM, not for the 3:1 mixture of
warm gas, and stop at 100–150 K. Of the networks in Table 3.4,
only Faure et al. (2024) is based on the calculations after 2013.

**Reverse reaction.** In every network HD + H⁺ → D⁺ + H₂ is the detailed-balance
reverse of row 57 (§3.1.2); the separate fit of table row 59 (GA08 No. 41,
$`1.1\times10^{-9}e^{-488/T}`$ cm³ s⁻¹, Galli & Palla 2002 Table 1 reaction 4) has no
forward rate (§3.2.1). The pair therefore stays in detailed balance with every choice,
and the reverse coefficient changes by the factor by which row 57 changes. With `ga08`
the detailed-balance reverse agrees with the No. 41 fit to 3 % at 50 K and 1–2 % at
100 K, and is 2.0–2.1 times it at 20 K; with `constant` it is 1.13 (50 K) and 1.04
(100 K) times the fit, 2.5–2.6 times at 20 K. The lower values are those of the metal
networks, whose reverse is 0.9 % lower than the primordial one at 20 K.

The effect of the choice on one-zone collapses is given in the
[release notes](../release_notes.md).

---

## References

Ashton & Hayhurst (1973); Barlow (1984); Bethe & Salpeter (1957); Bhowmick et al. (2018); Bovino et al.
(2011, B11); Coppola et al. (2011a, 2011b); Croft et al. (1999); Faure et al. (2024);
Fehsenfeld et al. (1974); Ferland et al. (1992); Forrey (2013); Galli & Palla (1998,
2002); Gerlich (1982, 1992); Gerlich & Schlemmer (2002); Glover (2015a); Glover & Abel
(2008, GA08); Glover & Savin (2009, GS09); González-Lezana et al. (2013); Grassi et al.
(2014); Gredel et al. (1989); Honvault & Scribano (2013a,
2013b); Hui & Gnedin (1997); Janev et al. (1987); Kreckel et al. (2010); Lara et al. (2015); Latif et al.
(2015); Lenzuni et al. (1991); Lepp et al. (2002); McCarroll (2011); McElroy et al.
(2013); Mizusawa et al. (2005); Nakauchi et al. (2019, N19, 2021, N21); Omukai (2001);
Osterbrock & Ferland (2006); Prasad &
Huntress (1980); Smith et al. (1982); Stancil et al. (1996, 1998); Stenrup et al.
(2009); Tanabe et al. (1994); Tolman (1920); Truhlar (1978); van der Zande et al.
(1996); Verner & Ferland (1996); Villinger et al. (1982). Full entries are in
[references.md](references.md).
