[← 3. Primordial network](03_primordial_network.md) · [Contents](README.md) · [5. Dust grains →](05_grains.md)

# 4. Metal network

The metal model `Nakauchi2021` follows the gas-phase chemistry of Nakauchi,
Omukai & Susa (2021, hereafter N21, §2) among 63 species of H, He, D, Li, C,
O, Na, K and Mg. Its reaction table (`models/metal_grain/reactions.h`) has
821 rows: 671 gas-phase rows and the 150 grain-charging rows 841–990. It also
has 53 Saha rows and 148 grain-surface rows. This chapter gives the gas-phase
rows and the Saha rows. Chapter 5 gives the grain-surface rows, the
grain-charging rows and the dust model, and Chapter 8 the high-density regime
in which the composition is the Saha equilibrium. The reduced model
`Nakauchi2021_Minimal` (§4.2.9) is cut out of the same table. Nakauchi,
Omukai & Susa (2019) are cited as N19.

The gas-phase rows have three sources: the primordial network of N19
(Table 1; Chapter 3), the collisional ionization of alkali metals by H₂
(Ashton & Hayhurst 1973; N21, eq. 6), and the UMIST database for
astrochemistry 2012 (RATE12; McElroy et al. 2013), which gives the original
reference of each reaction. Two rows without a RATE12 entry have other
sources, and rows 129 and 643 take other coefficients in place of their RATE12
fits (§4.2.4). All rate coefficients are in CGS: s⁻¹ for
one-body, cm³ s⁻¹ for two-body and cm⁶ s⁻¹ for three-body reactions; the
three-body reactions are those of the primordial network.

Notation local to this chapter: $`T`$ is the gas temperature in K, $`T_{300} \equiv T/300\ \mathrm{K}`$; α [cm³ s⁻¹ or s⁻¹], β and γ [K] are the coefficients of the RATE12 fits (§4.1.3), and γ is not the adiabatic exponent. In reaction equations γ is a photon. $`g`$ is the efficiency of a cosmic-ray-induced photoreaction. $`\log_{10}`$ and $`\ln`$ are the decimal
and natural logarithms.

---

## 4.1 Governing equations

### 4.1.1 Species

The 63 gas-phase species are H, H₂, e⁻, H⁺, H₂⁺, H₃⁺, H⁻, He, He⁺, He²⁺,
HeH⁺, D, HD, D⁺, HD⁺, D⁻, C, C₂, CH, CH₂, CH₃, CH₄, C⁺, C₂⁺, CH⁺, CH₂⁺,
CH₃⁺, CH₄⁺, CH₅⁺, O, O₂, OH, CO, H₂O, HCO, O₂H, CO₂, H₂CO, H₂O₂, O⁺, O₂⁺,
OH⁺, CO⁺, H₂O⁺, HCO⁺, O₂H⁺, H₃O⁺, H₂CO⁺, HOCO⁺, H₂COH⁺, Li, LiH, Li⁺, Li⁻,
LiH⁺, Li²⁺, Li³⁺, K, K⁺, Na, Na⁺, Mg and Mg⁺ (N21, §2). HOCO⁺ and H₂COH⁺ are
written HCO₂⁺ and H₃CO⁺ in RATE12. With the 5 grain charge states and the 21
grain-surface species of Chapter 5 they make 89 species. Six more hold the
C, O, Mg, Na and K locked in the dust and the grain-volume tracer of the
evaporation (Chapter 5, §5.1.4); they do not appear in any reaction row.

The elemental abundances of C, O, Na, K and Mg and their depletion into the
dust are given in Chapter 5 (§5.1.1); the initial state is in Chapter 1
(§1.2.1).

### 4.1.2 Rate equations and detailed balance

The rate equations and the reverse rate coefficients have the form of the
primordial network (Chapter 3, §§3.1.1–3.1.2): for a reaction of $`M`$ reactants $`R_i`$ and $`N`$ products $`P_i`$,

```math
k_\mathrm{rev} = k_\mathrm{fwd} K_\mathrm{eq}(T), \qquad
K_\mathrm{eq}(T) = \left(\frac{2\pi k_\mathrm{B} T}{h^2}\right)^{\frac{3}{2}(M-N)}
\left(\frac{m_{R_1}\cdots m_{R_M}}{m_{P_1}\cdots m_{P_N}}\right)^{3/2}
\frac{z(R_1)\cdots z(R_M)}{z(P_1)\cdots z(P_N)}\, e^{-\Delta E/k_\mathrm{B}T}
\qquad \text{(N21, eqs. 7–8)},
```

with the partition functions $`z`$ of Chapter 2. The reverse of a radiative process is reduced by $`1 - e^{-\tau_\mathrm{cont}}`$ (N21, eq. 9), with the continuum optical depth $`\tau_\mathrm{cont} = (\kappa_\mathrm{gas} + Z\kappa_\mathrm{gr})\rho L`$
on the column of the cooling (Chapter 6, §6.1.2; $`L = \lambda_\mathrm{J}/2`$ in the collapse applications). This is the field $`(1 - e^{-\tau_\mathrm{cont}})\,B_\nu(T)`$ of
`METAL_PHOTO_REVERSE_FIELD=tgas`. The default `mix`
weights the reverse at the gas temperature and at the grain temperature by the
shares of the gas and the grains in the continuum opacity, the grain term capped
by the gas term where $`T_\mathrm{gr} < T`$
([parameters.md](../parameters.md#photon-reverse-field-metal_photo_reverse_field)).

The metal network applies the H entrance-state factors of Chapter 3, §3.1.2,
to the reverse directions of full rows 15, 17, 36, 62, 64, 65 and 82. Its minimal network
retains full row 17 (compact row 7). The reverses of the neutralization of H⁻ with the ions of
Li, C, O, Na and Mg (rows 802, 297, 347, 705 and 720) keep the LTE populations of the
products, because the branching into their levels is not included.

**Heat of reaction.** Each row stores the energy ΔE [erg] released by its
forward reaction. ΔE follows from the ionization and dissociation energies of
the species (N21, Appendix A): those of the KIDA database (Wakelam et al.
2012) for the species of H, He, C, O, Na, Mg and K, the Active
Thermochemical Tables for the D-bearing species, and the NIST-JANAF tables
(Chase 1998) for the Li-bearing species, except LiH⁺ (Stancil et al. 1996).
The same energies define the 53 Saha rows (§4.2.7).

**Direction.** Where both directions of a reaction have a rate coefficient in
RATE12, the direction with ΔE > 0 is the forward one, and the reverse follows
from detailed balance (N21, §2).

### 4.1.3 Forms of the rate coefficients

The RATE12 rows use three forms (McElroy et al. 2013, eqs. 1–3):

```math
k = \alpha\, T_{300}^{\beta}\, e^{-\gamma/T}\ \ \mathrm{cm^3\,s^{-1}}
\quad \text{(two-body)},
```

```math
k = \alpha\, \frac{\zeta_\mathrm{CR}}{\zeta_0}\ \ \mathrm{s^{-1}}
\quad \text{(direct cosmic-ray ionization)},
```

```math
k = \alpha\, T_{300}^{\beta}\, \frac{\zeta_\mathrm{CR}}{\zeta_0}\,
\frac{g}{1 - \omega}\ \ \mathrm{s^{-1}}
\quad \text{(cosmic-ray-induced photoreactions)},
```

with $`\zeta_0 = 1.36\times10^{-17}`$ s⁻¹, $`\alpha = 1.3\times10^{-17}`$ s⁻¹ in the third form, the efficiency $`g`$ of the reaction (Gredel et al. 1989) and the grain albedo ω = 0.6 (Chapter 3, §3.2.4). $`\zeta_\mathrm{CR}`$ is the
attenuated cosmic-ray ionization rate of Chapter 7. A fit is extrapolated
outside its temperature range, except for the rows of §4.2.3; a reaction with
two fits uses each in its own temperature range.

The collisional ionization of K and Na by H₂ (Ashton & Hayhurst 1973; N21,
eq. 6) has the form of the Li reaction of the primordial network (Chapter 3,
§3.2.7):

```math
k = 9.9\times10^{-9}\, T^{1/2}\, e^{-I/k_\mathrm{B}T}\ \ \mathrm{cm^3\,s^{-1}}
\quad (T\ \text{in K}),
```

where $`I = -\Delta E`$ of the row is the ionization energy of the alkali
atom: 4.3406 eV for K (row 702) and 5.1396 eV for Na (row 717).

---

## 4.2 Implementation

### 4.2.1 Rows and their sources

Table 4.1: the 821 rows of the reaction table of `Nakauchi2021` by source.

| Rows | Reactions | Source | Listed in |
|---|---|---|---|
| 1–100, 801–830 | H, He, D and Li chemistry | N19, Table 1 (Chapter 3) | Table 4.2 |
| 101–543, 601–645, 701–730 | C, O, Na, K and Mg chemistry | RATE12 and the references it lists | Table 4.3 |
| 702, 717 | collisional ionization of K and Na by H₂ | Ashton & Hayhurst (1973) | Table 4.3 |
| 701, 704 | rows without a RATE12 entry | §4.2.4 | Table 4.3 |
| 129 | O + H₂CO → OH + HCO, in place of its RATE12 fit | Baulch et al. (2005); §4.2.4 | Table 4.3 |
| 643 | H₂ + CH → CH₃ + γ, in place of its RATE12 fit | Brownsword et al. (1997); §4.2.4 | Table 4.3 |
| 23, 144 | H₂ and HD formation on grains | N21, Appendix B (Chapter 5) | §4.2.4 |
| 544–552, 656–682 | cosmic-ray reactions | RATE12 | Table 4.4 |
| 841–990 | grain charging | N21, Table B2 (Chapter 5) | Chapter 5, Table 5.2 |

Rows whose forward rate is zero carry no rate of their own and are not
listed: rows 104, 105, 108, 110, 111, 113, 119–123, 127, 128, 131–133, 140,
143, 145–147, 159, 161, 170, 177, 180, 199, 321, 396, 407, 436, 462, 478,
601, 605, 609, 613, 616, 626, 641 and 728 of the metal chemistry, and rows 11,
13, 20, 25, 40, 41, 43, 53, 58, 59, 67, 71, 74, 75, 93–97, 809 and 820 of the H, He,
D and Li chemistry. For most of them the reverse reaction is another row,
which gives both directions by detailed balance (§4.1.2). Rows 199 and 641
repeat the reactions of rows 617 and 46, and rows 601 and 605 are both the
reverse of row 126. Rows 147, 613 and 616 (§4.2.4) and 728 have a zero rate.

### 4.2.2 Rows shared with the primordial network

Rows 1–100 are rows 1–100 of the primordial network, and rows 801–830 are
its rows 101–130, with the same reactants, products and rate coefficients
(Table 4.2), including the temperature limits (Chapter 3, §3.2.3). Row 23 is
the grain-catalysed H₂ formation (§4.2.4).

Table 4.2: rows of `Nakauchi2021` shared with the primordial network. Rate
coefficients in s⁻¹, cm³ s⁻¹ or cm⁶ s⁻¹ for one-, two- or three-body
reactions; $`T`$ in K, $`T_\mathrm{e}`$ in eV. "N19" is the label of the
reaction in N19, Table 1 ("rev": the row carries its reverse). GA08 is Glover
& Abel (2008), GS09 Glover & Savin (2009) and B11 Bovino et al. (2011); "GA08
No. n" is reaction n of GA08, Table A1.

| Row | Reaction | N19 | Rate coefficient | Source |
|---:|---|---|---|---|
| 1 | H + e → H⁺ + 2e | H15 | $`\exp[\sum_{i=0}^{8} a_i (\ln T_\mathrm{e})^i]`$; limits Chapter 3, §3.2.3 | GA08 No. 12 (Janev et al. 1987) |
| 2 | H⁺ + e → H + γ | H1 | $`2.753\times10^{-14}(315614/T)^{1.500}[1 + (115188/T)^{0.407}]^{-2.242}`$ (case B) | GA08 No. 13 (Ferland et al. 1992) |
| 3 | He + e → He⁺ + 2e | He3 | fit, 8th order in $`\ln T_\mathrm{e}`$; limits Chapter 3, §3.2.3 | GA08 No. 17 (Janev et al. 1987) |
| 4 | He⁺ + e → He + γ | He1 | $`0.68 k_A + 0.32 k_B + k_\mathrm{di}`$; $`k_{A,B} = 10^{-11} T^{-1/2}(c_0 + c_1 \log_{10}T + c_2 \log_{10}^2 T + c_3 \log_{10}^3 T)`$, $`k_\mathrm{di} = 1.9\times10^{-3} T^{-1.5} e^{-473421/T}(1 + 0.3 e^{-94684/T})`$ | GA08 No. 19 and §2.1.4 |
| 5 | He⁺ + e → He²⁺ + 2e | He4 | fit, 8th order in $`\ln T_\mathrm{e}`$; limits Chapter 3, §3.2.3 | GA08 No. 18 (Janev et al. 1987) |
| 6 | He²⁺ + e → He⁺ + γ | He5 | $`5.506\times10^{-14}(1262456/T)^{1.500}[1 + (460752/T)^{0.407}]^{-2.242}`$ (case B) | GA08 No. 20 (Ferland et al. 1992) |
| 7 | H + e → H⁻ + γ | H2 | $`10^{-17.845 + 0.762 x + 0.1523 x^2 - 0.03274 x^3}`$ ($`T < 6000`$ K), $`10^{-16.4199 + 0.1998 x^2 - 5.447\times10^{-3} x^4 + 4.0415\times10^{-5} x^6}`$; $`x = \log_{10}T`$ | GA08 No. 1 |
| 8 | H⁻ + H → H₂ + e | H3 | $`1.35\times10^{-9}\dfrac{T^{0.098493} + 0.32852 T^{0.5561} + 2.771\times10^{-7} T^{2.1826}}{1 + 6.191\times10^{-3} T^{1.0461} + 8.9712\times10^{-11} T^{3.0424} + 3.2576\times10^{-14} T^{3.7741}}`$ | Kreckel et al. (2010) |
| 9 | H + H⁺ → H₂⁺ + γ | H4 | $`10^{-18.20 - 3.194 x + 1.786 x^2 - 0.2072 x^3}`$, $`x = \log_{10}T`$ | Glover (2015a, App. A): fit of Latif et al. (2015), based on Coppola et al. (2011a) |
| 10 | H₂⁺ + H → H₂ + H⁺ | H5 | $`6.4\times10^{-10}`$ | GA08 No. 4 |
| 12 | H₂ + e → 2H + e | H16 | interpolation of $`4.49\times10^{-9}T^{0.11}e^{-101858/T}`$ and $`1.91\times10^{-9}T^{0.136}e^{-53407.1/T}`$ | GA08 No. 8 |
| 14 | H⁻ + e → H + 2e | H17 | fit, 8th order in $`\ln T_\mathrm{e}`$; limits Chapter 3, §3.2.3 | GA08 No. 14 (Janev et al. 1987) |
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
| 38 | H⁻ + H → 2H + e | H13 | fit, 9th order in $`\ln T_\mathrm{e}`$; limits Chapter 3, §3.2.3 | GA08 No. 15 (Janev et al. 1987) |
| 39 | H₂⁺ + H⁻ → 3H | H24 | $`1.4\times10^{-7}T_{300}^{-0.5}`$ | GA08 No. 22 |
| 42 | H⁻ + He → H + e + He | He10 | $`4.1\times10^{-17}T^2e^{-19870/T}`$ | GA08 No. 29 |
| 44 | H + H₂⁺ → H₃⁺ + γ | H21 | $`1.5\times10^{-17}T_{300}^{1.8}e^{20/T}`$ | GS09 RA6 |
| 45 | H₂ + H⁺ → H₃⁺ + γ | H22 | $`1.0\times10^{-20}`$ | Stancil et al. (1998) |
| 46 | H⁺ + He → HeH⁺ + γ | He11 | $`8.0\times10^{-20}T_{300}^{-0.24}e^{-T/4000}`$ | GS09 RA25 |
| 47 | HD + e → H + D + e | D4 | interpolation ($`n_\mathrm{cr,HD}`$) of $`5.09\times10^{-9}T^{0.128}e^{-103258/T}`$ and $`1.04\times10^{-9}T^{0.218}e^{-53070.7/T}`$ | GA08 No. 111 |
| 48 | HD + He → H + D + He | D5 | as row 37, with $`n_\mathrm{cr,HD}`$ | GA08 No. 110 |
| 49 | HD + H₂ → H + D + H₂ | D6 | as row 21, with $`n_\mathrm{cr,HD}`$ | GA08 No. 109 |
| 50 | HD + H → 2H + D | D7 | interpolation ($`n_\mathrm{cr,HD}`$) of $`6.67\times10^{-12}T^{1/2}e^{-(1 + 63593/T)}`$ and $`k_{19}/K_{\mathrm{eq},50}`$, the LTE value from detailed balance with the three-body HD formation 2H + D → HD + H, which is taken equal to row 19 (Chapter 3, §3.2.2), so that row 50 and its reverse are in detailed balance in the LTE limit | GA08 No. 108 (= No. 9; low-density limit) |
| 51 | D⁺ + e → D + γ | D8 | = row 2 | GA08 No. 33 |
| 52 | D + H⁺ → D⁺ + H | D1 | $`2.0\times10^{-10}T^{0.402}e^{-37.1/T} - 3.31\times10^{-17}T^{1.48}`$ ($`T < 2\times10^5`$ K), $`3.44\times10^{-10}T^{0.35}`$ | GA08 No. 34 |
| 54 | H + D → HD + γ | D9 | $`10^{-25}\sum_{i=0}^{5} b_i(\ln T)^i`$ ($`T < 200`$ K), $`10^{-25}\exp[\sum_{i=0}^{5} c_i(\ln T)^i]`$; Chapter 3, §3.2.3 | GA08 No. 36 |
| 55 | D + H₂ → H + HD | D2 | $`10^{\sum_{i=0}^{5} d_i(\log_{10}T)^i}`$ ($`T < 2000`$ K), $`3.17\times10^{-10}e^{-5207/T}`$ | GA08 No. 37 |
| 56 | HD⁺ + H → H⁺ + HD | D10 | $`6.4\times10^{-10}`$ | GA08 No. 38 |
| 57 | D⁺ + H₂ → H⁺ + HD | D3 | $`(0.417 + 0.846\log_{10}T - 0.137\log_{10}^2T)\times10^{-9}`$ (`dplus_h2_rate = ga08`, the default); $`1.6`$, $`2.1`$ or $`1.5\times10^{-9}`$ (`constant`, `langevin`, `faure2024`) | GA08 No. 39; Chapter 3, §3.2.9 |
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
| 79 | D⁻ + e → D + 2e | D26 | = row 14; limits Chapter 3, §3.2.3 | GA08 No. 63 |
| 80 | D⁻ + H → D + H + e | D27 | = row 38; limits Chapter 3, §3.2.3 | GA08 No. 64 |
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
| 801 | Li⁺ + e → Li + γ | Li1 | $`1.036\times10^{-11}[\sqrt{T/107.7}\,(1 + \sqrt{T/107.7})^{0.6612}(1 + \sqrt{T/1.177\times10^7})^{1.3388}]^{-1}`$ | B11 No. 11 (Verner & Ferland 1996) |
| 802 | H⁻ + Li⁺ → H + Li | Li2 | $`6.3\times10^{-9}T^{-1/2}(1 + T/14000)`$ | B11 No. 12 |
| 803 | H⁺ + Li⁻ → H + Li | Li6 | $`2.3\times10^{-6}T^{-1/2}`$ | B11 No. 14 |
| 804 | Li + e → Li⁻ + γ | Li7 | $`6.1\times10^{-17}T^{0.58}e^{-T/17200}`$ | B11 No. 8 |
| 805 | H⁺ + Li → H + Li⁺ | Li8 | $`2.5\times10^{-40}T^{7.9}e^{-T/1210}`$ | B11 No. 6 |
| 806 | H⁺ + Li → H + Li⁺ + γ | Li3 | $`1.7\times10^{-13}T^{-0.051}e^{-T/282000}`$ | B11 No. 7 |
| 807 | H⁻ + Li → LiH + e | Li9 | $`4.0\times10^{-10}`$ | B11 No. 4 |
| 808 | H + Li⁻ → LiH + e | Li10 | $`4.0\times10^{-10}`$ | B11 No. 13 |
| 810 | H⁺ + LiH → H + LiH⁺ | Li11 | $`1.0\times10^{-9}`$ | B11 No. 17 |
| 811 | H + LiH → H₂ + Li | Li4 | $`2.0\times10^{-12}T e^{-T/1200}`$ | B11 No. 15 |
| 812 | H + Li⁺ → LiH⁺ + γ | Li12 | $`1.4\times10^{-20}T^{-0.9}e^{-T/7000}`$ | B11 No. 10 |
| 813 | H⁺ + Li → LiH⁺ + γ | Li13 | $`5.3\times10^{-14}T^{-0.49}`$ | B11 No. 5 |
| 814 | H⁺ + LiH → H₂ + Li⁺ | Li14 | $`1.0\times10^{-9}`$ | B11 No. 18 |
| 815 | LiH⁺ + e → H + Li | Li15 | $`3.9\times10^{-6}T^{-0.70}e^{-T/1200}`$ | B11 No. 22 |
| 816 | H + LiH⁺ → H₂⁺ + Li | Li16 | $`9.0\times10^{-10}e^{-66400/T}`$ | B11 No. 20 |
| 817 | H + LiH⁺ → H₂ + Li⁺ | Li17 | $`8.7\times10^{-10}T^{0.040}e^{T/5.92\times10^8}`$ | B11 No. 19 |
| 818 | H + Li → LiH + γ | Li5 | $`4.0\times10^{-20}\exp[-T/4065 + (T/13193)^3]`$; Chapter 3, §3.2.3 | B11 No. 3 |
| 819 | H₂⁺ + Li → H⁺ + LiH | Li18 | $`6.3\times10^{-10}e^{-2553/T}`$ ($`T < 500`$ K), $`7.2\times10^{-14}T^{1.18}e^{-1470/T}`$ | B11 No. 9 |
| 821 | Li²⁺ + e → Li⁺ + γ | Li19 | $`1.87\times10^{-11}T_{300}^{-0.641}e^{-T/1.76\times10^6} + 5.34\times10^{-8}T_{300}^{-1.23}e^{-9.23\times10^5/T}`$; Chapter 3, §3.2.6 | Lepp et al. (2002, Table 1, Nos. 11, 12) |
| 822 | Li³⁺ + e → Li²⁺ + γ | Li20 | $`4.83\times10^{-11}T_{300}^{-0.621}e^{-T/1.67\times10^6}`$ | Lepp et al. (2002) |
| 823 | D⁻ + Li⁺ → D + Li | Li21 | $`3.71\times10^{-7}T_{300}^{-0.51}e^{T/44100}`$ | Lepp et al. (2002) |
| 824 | D⁺ + Li⁻ → D + Li | Li22 | $`2.28\times10^{-7}T_{300}^{-0.51}e^{T/44100}`$ | Lepp et al. (2002) |
| 825 | Li + e → Li⁺ + 2e | Li23 | $`3.11\times10^{-8}T_{300}^{0.163}e^{-62700/T}`$ | Lepp et al. (2002) |
| 826 | Li⁺ + e → Li²⁺ + 2e | Li24 | $`5.67\times10^{-12}T_{300}^{0.715}e^{-8.77\times10^5/T}`$ | Lepp et al. (2002) |
| 827 | Li²⁺ + e → Li³⁺ + 2e | Li25 | $`1.70\times10^{-12}T_{300}^{0.709}e^{-1.42\times10^6/T}`$ | Lepp et al. (2002) |
| 828 | Li + 2H → LiH + H | Li26 | $`2.5\times10^{-29}/T`$ | Mizusawa et al. (2005, Table 1, No. 2) |
| 829 | Li + H + H₂ → LiH + H₂ | Li27 | $`4.1\times10^{-30}/T`$ | Mizusawa et al. (2005, Table 1, No. 3) |
| 830 | H₂ + Li → H₂ + e + Li⁺ | — | $`9.9\times10^{-9}T^{1/2}e^{-62568/T}`$ | Ashton & Hayhurst (1973) (Chapter 3, §3.2.7) |

### 4.2.3 Temperature limits

- **High-temperature holds shared with the primordial network.** The
  full network holds rows 29 and 89 at 11,648 K, row 33 at 15,132 K,
  and rows 823 and 824 at 22,491 K. These five minimum holds bound the hot
  rates with continuous value and slope. See Chapter 3, §3.2.3 for the
  limits of the prescription and the unchecked source ranges. The default
  fit for row 57 is held at 10,000 K, with continuous value and a slope
  discontinuity (Chapter 3, §3.2.9).
- **Extrapolation of the two-body fits.** Outside its temperature range a fit
  is extrapolated, unless the extrapolated form is unphysical. Extrapolation is
  the rule because most fits with $`\gamma>0`$ describe an energy barrier: held
  at the lower end of their range, such reactions would go on at temperatures
  where the barrier stops them.
- **Fits held at the lower end of their range.** With $`\gamma<0`$ a fit grows
  as $`e^{|\gamma|/T}`$ towards low temperature, faster than any capture rate
  ($`\propto T^{-1/2}`$ at most). These rows keep the value at $`T_\mathrm{lo}`$
  below it, $`k(T)=k(T_\mathrm{lo})`$. The last column is the extrapolated
  coefficient over the held one at 3 K.

  | Row | Reaction | $`T_\mathrm{lo}`$ [K] | Extrapolated / held at 3 K |
  |---:|---|---:|---:|
  | 178 | O₂ + HCO → CO + O₂H | 200 | 240 |
  | 187 | C + O → CO + γ | 10 | 2.1×10⁴ |
  | 191 | C + O₂ → O + CO | 10 | 320 |
  | 195 | CH + O → H + CO | 10 | 2.5 |
  | 205 | OH + H₂CO → H₂O + HCO | 200 | 740 |
  | 263 | H₃⁺ + CO → H₂ + HCO⁺ | 10 | 2.6 |
  | 346 | H + O⁺ → H⁺ + O | 10 | 4.8 |
  | 367 | H₂ + CH₄⁺ → H + CH₅⁺ | 15 | 1.9×10⁴ |
  | 507 | e⁻ + C⁺ → C + γ | 10 | 86 |

  At 3 K the extrapolated row 367 would be 10⁴ times the Langevin rate
  $`2\pi e\,(\alpha_\mathrm{pol}/\mu)^{1/2}`$ of H₂ + CH₄⁺,
  1.57×10⁻⁹ cm³ s⁻¹. Rows 151, 604 and 643 (below 10 K), 203 and 206 (below 200 K)
  and 645 (below 2000 K) are held as well, although their extrapolation stays
  below the collision rate.
- **Fits held at the upper end of their range.** Rows 130
  ($`\propto T_{300}^{3.25}`$) and 160 ($`\propto T_{300}^{5.05}`$) are held above
  2500 K: extrapolated, they would pass 1×10⁻⁹ cm³ s⁻¹, about the collision rate,
  at 5700 K and 4700 K. Rows 256, 263 and 621 (above 400 K) and 312 (above
  1000 K) are held too.
- **Collisional dissociation held at its threshold.** Rows 102, 107, 109 and
  114 (H + CH, OH, H₂O, O₂ → H + fragments) and 134, 138, 139 and 142 (the same
  with H₂) have RATE12 fits $`\alpha e^{-\gamma/T}`$ with γ below the bond energy
  $`|\Delta E|/k_\mathrm{B}`$ (40200 against 40259 K for CH, 50900 against
  51203 K for OH, 52900 against 59181 K for H₂O, 52300 against 59364 K for
  O₂). Below the lower end $`T_\mathrm{lo}`$ of the RATE12 range (1340 K for CH,
  1696 K for OH, 1763 K for H₂O, 1743 K for O₂) each fit is held at its
  threshold as in Chapter 3, §3.2.3, with $`T_\mathrm{h} = T_\mathrm{lo}`$.
- **Reverse rates of rows 230 and 540.** Let $`F(T)`$ denote the database
  law in Table 4.3 and $`\Theta=-\Delta E/k_\mathrm{B}>0`$ the forward
  endothermicity from the reaction table. The backward equilibrium constant
  is $`K_b=B(T)e^{\Theta/T}`$, where $`B`$ contains the translational,
  mass and internal partition-function factors. The paired coefficients obey
  $`k_r=k_f K_b`$.

  - **Row 230 (H⁻ + CO ⇌ HCO + e⁻, $`\Theta=1502.80`$ K).**
    The thermal reverse is $`k_r=\min(F K_b,C)`$ and the forward is
    $`k_f=k_r/K_b`$. The spin-allowed cap is
    $`C=k_s/4`$, where
    $`k_s=\hbar^2\sqrt{2\pi/(m_e^3 k_\mathrm{B}T)}`$ is the Maxwell
    average of the s-wave unitarity limit $`\sigma=\pi/k^2`$ for
    electron reduced mass $`m_e`$. The electron and HCO(²A′) have singlet
    and triplet weights 1 and 3. Only the singlet correlates with
    H⁻(¹S) + CO(¹Σ⁺). Martinez et al. (2010, Table 1) measured
    $`2.0\times10^{-11}`$ cm³ s⁻¹ at 300 K. With the reaction-table
    thermochemistry, detailed balance applied to that value gives a reverse
    about 16 times $`k_s=4.98\times10^{-7}`$ cm³ s⁻¹ at 300 K. The
    spin-allowed cap gives $`k_f\simeq3.2\times10^{-13}`$ cm³ s⁻¹
    there, about 1/60 of the measurement. Above about 1185 K the cap no
    longer binds and $`k_f=F`$. Both coefficients are in cm³ s⁻¹. The
    reaction-table $`\Theta`$ is 1502.80 K; the Active Thermochemical Tables
    (version 1.228) give 1434 K at 0 K, which would raise $`K_b`$ by
    $`e^{68.8\,\mathrm{K}/T}`$ (a factor 1.26 at 300 K).
  - **Row 540 (H⁺ + H₂CO ⇌ H + H₂ + CO⁺, $`\Theta=3801.69`$ K).**
    Sen et al. (1992, Table 1) report a CO⁺ branching ratio of 0.14 for
    D⁺ + H₂CO at 298 K and list the channel as endothermic by
    +34.8 kJ mol⁻¹. The database normalization is the branch fraction
    times the estimated total rate. The thermal forward includes the
    threshold $`k_f=Fe^{-\Theta/T}`$ in cm³ s⁻¹. The Boltzmann factor
    cancels in the reverse $`k_r=FB`$ in cm⁶ s⁻¹. At 300 K the thermal
    forward is $`3.3\times10^{-15}`$ cm³ s⁻¹, $`3.1\times10^{-6}`$ of
    $`F`$. The measurement used D⁺ formed by electron impact in a
    low-pressure ion cyclotron resonance cell; Sen et al. do not discuss why
    the endothermic channel appears at 298 K.

  Each coefficient is exponentiated from its own final logarithm. Outside
  the database range 10–41,000 K both laws use $`F`$ and the network's
  partition functions unchanged; as $`T\to0`$ the row-230 reverse follows
  $`C\propto T^{-1/2}`$ and both forwards vanish.

### 4.2.4 Special rows

- **Grain-catalysed H₂ and HD formation** (rows 23 and 144). The rates are
  those of the grain surface (Chapter 5, §5.1.2). Row 23 is zero in
  `Nakauchi2021`, which forms H₂ through the grain-surface species; in
  `Nakauchi2021_Minimal` it takes the closed form of N21 (eq. B23). Row 144
  takes the closed form of N21 (eq. B28) for H + D → HD in both models. The
  rates are $`R(\mathrm{H_2})`$ (row 23) and $`R(\mathrm{HD})`$ (row 144) of
  Chapter 5, §5.1.2: $`k\, y_\mathrm{H}\, n_\mathrm{H}`$ and $`k\,
  y_\mathrm{D}\, n_\mathrm{H}`$ when D atoms are much rarer than H atoms, with
  HD formation limited by the supply of H atoms otherwise. Both reactions are
  irreversible (N21, Table 1, R6 and R11).
- **Four products** (row 273). He⁺ + CH₄ → CH⁺ + He + H₂ + H has four
  products; the table holds three, and the fourth, H, is added in the rate
  equations and in the reverse rate, which uses ΔE = 7.80×10⁻¹² erg (4.87 eV).
- **Mutual neutralization of H₃O⁺ and HCO⁺ with H⁻** (rows 427, 428 and 459).
  - Row 427 is H⁻ + H₃O⁺ → 2H + H₂O, the single channel of RATE12 (entry
    4926), with 7.51×10⁻⁸ $`T_{300}^{-0.5}`$ cm³ s⁻¹.
  - Rows 459 and 428 are the two channels of H⁻ + HCO⁺ in RATE12, → 2H + CO
    (entry 4930) and → H + HCO (entry 4931), with 3.76×10⁻⁸
    $`T_{300}^{-0.5}`$ cm³ s⁻¹ each.
  - The coefficients and the channels are estimates (Harada & Herbst 2008;
    accuracy class D in RATE12). The total of each ion is that of the other
    mutual neutralizations with H⁻ of the same source (rows 297, 347, 705 and
    720).
- **Rows without a RATE12 entry** (rows 701 and 704).
  - Row 704, H⁺ + Na → H + Na⁺ with 1.20×10⁻⁹ cm³ s⁻¹, is the KIDA value
    (Wakelam et al. 2012). KIDA marks it as an estimate taken from the OSU
    database, for 10–280 K.
  - Row 701, K⁺ + e⁻ → K + γ with 3.0×10⁻¹¹ $`T^{-1/2}`$ cm³ s⁻¹, is the radiative
    recombination coefficient that Desch & Turner (2015, §2.2) use for K⁺.
- **HCO + O₂ → CO₂ + OH** (row 616) has zero rate in both directions. RATE12 has
  7.6×10⁻¹³ cm³ s⁻¹, 15 % of row 178 (HCO + O₂ → CO + O₂H) at 300 K. Baulch et
  al. (2005, p. 1302) expect CO + O₂H to dominate under all conditions of
  combustion: in the calculation they follow, the adduct decomposes to these
  products only, and direct abstraction gives them too. The measured yield of
  CO₂ + OH is below 4×10⁻³ at 298 K, an upper limit. Row 178 is within 6 % of
  their total rate at 300 K.
- **H + OH → H₂O + γ** (row 642). The RATE12 fit (20–300 K,
  method C, accuracy B) reproduces Table 1 of Field, Adams & Smith (1980, p. 5)
  with a ratio of 0.73–1.58 to its 11 values. The table is an estimate, not a
  measurement: $`k_\mathrm{rad} = k_\mathrm{3rd} k_3/k_2`$ with the H + OH + He
  three-body coefficient $`k_\mathrm{3rd}`$ measured at 230–300 K and
  extrapolated to 20 K as a "working hypothesis", $`k_2`$ (stabilisation of
  H₂O* by He) set to 4×10⁻¹¹ cm³ s⁻¹ at 300 K with a temperature dependence
  taken from an analogous potential (a factor of 18 lower at 40 K), and an
  assumed $`k_3 = 10^3`$ s⁻¹. The authors call the extrapolation "the major
  weakness of the analysis" (p. 6) and estimate a factor of 2–3 from $`k_2(T)`$
  alone; they call the values conservative (p. 8). ARCHE has the row because
  N21 takes the reaction from UMIST (N21, p. 3396, eq. 19, p. 3399). We know
  of no later calculation or measurement, but the value is disputed. The KIDA
  network (Wakelam et al. 2024) has 4.0×10⁻¹⁸ $`T_{300}^{-2}`$ cm³ s⁻¹
  (10–280 K, uncertainty factor 10, not reviewed by its experts): the same
  within 3 % at 300 K, but 18, 70 and 89 times lower than row 642 at 100, 50 and
  20 K, and at most 110 times lower, at 28 K. Rawlings et al. (2024, Appendix
  B1) call the RATE12 rate "probably anomalous" (Millar, private communication),
  without giving the evidence, and use the KIDA form, from the OSU database.
  Which of the two is closer to the true rate is open. The form is not clamped
  outside 20–300 K; it has its maximum at $`T = 90/5.22 = 17`$ K, 3.3×10⁻¹⁴
  cm³ s⁻¹ at 10 K and 9.0×10⁻²¹ cm³ s⁻¹ at 1000 K.
- **H₂ + CH → CH₃ + γ** (row 643). Brownsword et al. (1997) calculate this
  radiative association and recommend their values multiplied by the ratio of
  measured to calculated collisional association: 6×10⁻¹⁷, 1.3×10⁻¹⁶,
  1.8×10⁻¹⁶ and 2.5×10⁻¹⁶ cm³ s⁻¹ at 80, 40, 20 and 10 K. RATE12 has a fit
  close to the values without this factor, 0.07–0.19 times the recommended
  ones. The row uses a fit made here to the four recommended values and to the
  values at 160 and 300 K (their Table 4, tunneling and the potential of Troe)
  times the same ratio (Table 3; 1.4 and 1.2),

  $`\displaystyle k = 1.13\times10^{-17}\, T_{300}^{-1.372}\, e^{-16.16/T}\ \mathrm{cm^3\,s^{-1}},`$

  which is within 15 % of the six values. It is held below 10 K. The ratio rises
  from 1.2 at 300 K to about 3 at 40 K, which is below the range of the
  measurements (53–744 K); below 53 K the rate rests on that extrapolation.
- **O + H₂CO** (rows 129 and 613). Both rows follow the evaluation of
  Baulch et al. (2005, p. 846), which has the single channel OH + HCO.
  - Row 129, O + H₂CO → OH + HCO, takes their preferred coefficient,
    $`1.78\times10^{-11}\,T_{300}^{0.57}e^{-1390/T}`$ cm³ s⁻¹ for
    250–2200 K, which rests on measurements at 250–748 K and 1875–2240 K.
    It is 1.73×10⁻¹³ cm³ s⁻¹ at 300 K and 2.62×10⁻¹¹ cm³ s⁻¹ at 2000 K.
    The RATE12 fit of the row (entry 5608,
    $`1.07\times10^{-11}\,T_{300}^{1.17}e^{-1242/T}`$ cm³ s⁻¹) is 0.98
    times it at 300 K, 2.0 times at 2000 K and 2.1 times at 2200 K, where
    Baulch et al. give an uncertainty of ±0.3 in log k.
  - Row 613, O + H₂CO → H + OH + CO, has zero rate at all temperatures in
    both directions. The UMIST database 2006 (RATE06; Woodall et al. 2007,
    entry 338) gives it 1.00×10⁻¹⁰ cm³ s⁻¹ (Dean & Kistiakowsky 1971), 580
    and 3.8 times the evaluated total at 300 K and 2000 K.

### 4.2.5 Collisional ionization of alkali metals by H₂

Rows 702 (K), 717 (Na) and 830 (Li) are the reactions of N21 (eq. 6) with the
rate coefficient of §4.1.3.

### 4.2.6 Cosmic-ray reactions

The 36 cosmic-ray rows (Table 4.4) are direct ionizations (rows 544–552) and
cosmic-ray-induced photoreactions (rows 656–682) of RATE12. Row 668 (CO + CR
photon → C + O) has $`\beta = 1.17`$; all others have $`\beta = 0`$. The H,
H⁻, He and H₂ rows (544, 545, 548–551 and 676–678) are also rows 131–139 of
the primordial network (Chapter 3, §3.2.4).

### 4.2.7 Saha rows

The 53 Saha rows define the species energies of the high-density regime
(Chapter 8, Table 8.2, which lists the reactions and ΔE). Each Saha row has
the number, the reactants and the products of a gas-phase row of Table 4.2
or Table 4.3; its ΔE has the sources of §4.1.2. The rows are 2, 4, 6, 7, 8,
9, 26, 51, 54, 60, 63, 112, 115, 136, 184, 185, 186, 187, 193, 194, 201,
213, 295, 298, 340, 507, 514, 515, 518, 521, 523, 527, 530, 533, 534, 535,
536, 538, 602, 641, 642, 643, 644, 645, 701, 703, 718, 801, 804, 813, 818,
821 and 822. Row 641 has no rate of its own in the kinetic network (§4.2.1);
its equilibrium constant does not depend on a rate.

### 4.2.8 Reaction tables

Table 4.3 lists the two-body rows of the metal chemistry and Table 4.4 the
cosmic-ray rows. The source of a RATE12 row is the reference that the UMIST
database gives for it; where it gives none, the source is RATE12 itself
(McElroy et al. 2013). A row with two fits lists the reference of each.

Table 4.3: two-body gas-phase rows 101–543, 601–645 and 701–730 of
`Nakauchi2021`, except the rows of §4.2.1 without a rate of their own.
α [cm³ s⁻¹], β and γ [K] are the coefficients of the form
$`\alpha T_{300}^\beta e^{-\gamma/T}`$; other forms are written out, with $`T`$ in K and the coefficient in cm³ s⁻¹, and "—" marks an empty cell. $`I_\mathrm{K}`$ and $`I_\mathrm{Na}`$ are the ionization energies of §4.1.3.
The notes refer to §§4.2.3–4.2.4.

| Row | Reaction | α | β | γ [K] | Source | Note |
|---:|---|---:|---:|---:|---|---|
| 101 | H + CH → H₂ + C | 1.31e-10 | 0 | 80 | Mallard et al. 1994 | — |
| 102 | H + CH → H + H + C | 6.00e-9 | 0 | 40200 | McElroy et al. 2013 | held below 1340 K (§4.2.3) |
| 103 | H + CH₂ → H₂ + CH | 2.2e-10 | 0 | 0 | Baulch et al. 2005 | — |
| 106 | H + OH → H₂ + O | 6.99e-14 | 2.80 | 1950 | Mallard et al. 1994 | — |
| 107 | H + OH → H + H + O | 6.00e-9 | 0 | 50900 | McElroy et al. 2013 | held below 1696 K (§4.2.3) |
| 109 | H + H₂O → H + H + OH | 5.80e-9 | 0 | 52900 | McElroy et al. 2013 | held below 1763 K (§4.2.3) |
| 112 | H + H₂CO → H₂ + HCO | 4.85e-12 | 1.9 | 1379 | Mallard et al. 1994 | — |
| 114 | H + O₂ → H + O + O | 6.00e-9 | 0 | 52300 | McElroy et al. 2013 | held below 1743 K (§4.2.3) |
| 115 | H + O₂H → O + H₂O | 5.00e-11 | 0 | 866 | Mallard et al. 1994 | — |
| 116 | H + O₂H → H₂ + O₂ | 2.06e-11 | 0.84 | 277 | Mallard et al. 1994 | — |
| 117 | H + O₂H → OH + OH | 1.66e-10 | 0 | 413 | Mallard et al. 1994 | — |
| 118 | H + H₂O₂ → H₂ + O₂H | 8.00e-11 | 0 | 4000 | Mallard et al. 1994 | — |
| 124 | CH + O → C + OH | 2.52e-11 | 0 | 2381 | Mallard et al. 1994 | — |
| 125 | CH₂ + O → CH + OH | 4.98e-10 | 0 | 6000 | Mallard et al. 1994 | — |
| 126 | CH₂ + O → H + HCO | 5.01e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 129 | O + H₂CO → OH + HCO | 1.78e-11 | 0.57 | 1390 | Baulch et al. 2005 | §4.2.4 |
| 130 | O + H₂O₂ → OH + O₂H | 8.54e-14 | 3.25 | 1200 | Mallard et al. 1994 | held above 2500 K (§4.2.3) |
| 134 | H₂ + CH → H + H₂ + C | 6.00e-9 | 0 | 40200 | McElroy et al. 2013 | held below 1340 K (§4.2.3) |
| 135 | H₂ + CH₂ → H + CH₃ | 5.18e-11 | 0.17 | 6400 | Mallard et al. 1994 | — |
| 136 | H₂ + CH₃ → H + CH₄ | 6.86e-14 | 2.74 | 4740 | Mallard et al. 1994 | — |
| 137 | H₂ + OH → H + H₂O | 2.05e-12 | 1.52 | 1736 | Mallard et al. 1994 | — |
| 138 | H₂ + OH → H + H₂ + O | 6.00e-9 | 0 | 50900 | McElroy et al. 2013 | held below 1696 K (§4.2.3) |
| 139 | H₂ + H₂O → H + H₂ + OH | 5.80e-9 | 0 | 52900 | McElroy et al. 2013 | held below 1763 K (§4.2.3) |
| 141 | H₂ + O₂ → OH + OH | 3.16e-10 | 0 | 21890 | Mallard et al. 1994 | — |
| 142 | H₂ + O₂ → H₂ + O + O | 6.00e-9 | 0 | 52300 | McElroy et al. 2013 | held below 1743 K (§4.2.3) |
| 144 | H + D → HD | closed form (Chapter 5, §5.1.2) | — | — | Nakauchi et al. 2021, eq. B28 (coefficient) | rate limited by the H supply (§4.2.4, Chapter 5, §5.1.2) |
| 148 | CH + OH → H + HCO | 1.44e-11 | 0.50 | 5000 | Mitchell 1984 | — |
| 149 | CH + HCO → CH₂ + CO | 2.87e-12 | 0.70 | 500 | Mitchell 1984 | — |
| 150 | CH + H₂CO → CH₂ + HCO | 9.21e-12 | 0.70 | 2000 | Mitchell 1984 | — |
| 151 | CH + O₂ → O + HCO | $`7.60\times10^{-12} T_{300}^{-0.48}`$ for $`10 < T < 300`$ K, $`7.60\times10^{-12}`$ for $`T \ge 300`$ K, the 10 K value below 10 K | — | — | Bocherel et al. 1996 | — |
| 152 | CH + O₂H → CH₂ + O₂ | 2.94e-13 | 0.50 | 7550 | Mitchell 1984 | — |
| 153 | CH + O₂H → OH + HCO | 1.44e-11 | 0.50 | 3000 | Mitchell 1984 | — |
| 154 | CH + CO₂ → CO + HCO | 2.94e-13 | 0.50 | 3000 | Mitchell 1984 | — |
| 155 | CH₂ + CH₂ → CH + CH₃ | 4.00e-10 | 0 | 5000 | Mallard et al. 1994 | — |
| 156 | CH₂ + CH₄ → CH₃ + CH₃ | 7.13e-12 | 0 | 5050 | Mallard et al. 1994 | — |
| 157 | CH₂ + HCO → CH₃ + CO | 3.00e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 158 | CH₂ + H₂CO → CH₃ + HCO | 3.30e-13 | 0 | 3270 | Mitchell 1984 | — |
| 160 | CH₃ + H₂CO → CH₄ + HCO | 1.34e-15 | 5.05 | 1636 | Mallard et al. 1994 | held above 2500 K (§4.2.3) |
| 162 | CH₂ + OH → CH₃ + O | 1.44e-11 | 0.50 | 3000 | Mitchell 1984 | — |
| 163 | CH₂ + OH → CH + H₂O | 1.44e-11 | 0.50 | 3000 | Mitchell 1984 | — |
| 164 | CH₂ + OH → H + H₂CO | 3.00e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 165 | CH₃ + OH → CH₂ + H₂O | 1.20e-10 | 0 | 1400 | Mallard et al. 1994 | — |
| 166 | CH₄ + OH → CH₃ + H₂O | 3.77e-13 | 2.42 | 1162 | Mallard et al. 1994 | — |
| 167 | OH + OH → O + H₂O | 1.65e-12 | 1.14 | 50 | Baulch et al. 1992 | — |
| 168 | OH + CO → H + CO₂ | 2.81e-13 | 0 | 176 | Frost et al. 1993 | — |
| 169 | OH + H₂O₂ → H₂O + O₂H | 5.26e-12 | 0 | 307 | Mallard et al. 1994 | — |
| 171 | O₂ + CO → O + CO₂ | 5.99e-12 | 0 | 24075 | Mallard et al. 1994 | — |
| 172 | CO + O₂H → OH + CO₂ | 5.60e-10 | 0 | 12160 | Mallard et al. 1994 | — |
| 173 | CH₂ + O₂ → OH + HCO | 4.10e-11 | 0 | 750 | Mallard et al. 1994 | — |
| 174 | CH₂ + O₂ → O + H₂CO | 3.65e-11 | -3.3 | 1443 | Mallard et al. 1994 | — |
| 175 | CH₃ + O₂ → CH₂ + O₂H | 5.30e-12 | 0 | 34975 | Mitchell 1984 | — |
| 176 | CH₃ + O₂ → OH + H₂CO | 5.64e-13 | 0 | 4500 | Mallard et al. 1994 | — |
| 178 | O₂ + HCO → CO + O₂H | 4.64e-12 | 0.7 | -25.6 | Mallard et al. 1994 | held below 200 K (§4.2.3) |
| 179 | CH₃ + O₂H → CH₄ + O₂ | 6.00e-12 | 0 | 0 | Mallard et al. 1994 | — |
| 181 | HCO + O₂H → O₂ + H₂CO | 5.00e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 182 | O₂H + H₂CO → HCO + H₂O₂ | 3.30e-12 | 0 | 5870 | Mallard et al. 1994 | — |
| 183 | O₂H + O₂H → O₂ + H₂O₂ | 1.0e-12 | 0 | 0 | Mallard et al. 1994 | — |
| 184 | H + HCO → H₂ + CO | 1.50e-10 | 0 | 0 | Baulch et al. 2005 | — |
| 185 | H + C → CH + γ | 1.00e-17 | 0 | 0 | Prasad & Huntress 1980 | — |
| 186 | C + C → C₂ + γ | 4.36e-18 | 0.35 | 161.3 | Andreazza & Singh 1997 | — |
| 187 | C + O → CO + γ | 4.69e-19 | 1.52 | -50.5 | Singh et al. 1999 | held below 10 K (§4.2.3) |
| 188 | C + CH → H + C₂ | 6.59e-11 | 0 | 0 | Smith et al. 2004 | — |
| 189 | C + OH → H + CO | 1.00e-10 | 0 | 0 | Smith et al. 2004 | — |
| 190 | C + HCO → CH + CO | 1.00e-10 | 0 | 0 | Smith et al. 2004 | — |
| 191 | C + O₂ → O + CO | 5.56e-11 | 0.41 | -26.9 | Smith et al. 2004 | held below 10 K (§4.2.3) |
| 192 | CH₃ + HCO → CH₄ + CO | 2.00e-10 | 0 | 0 | Mallard et al. 1994 | — |
| 193 | H + O → OH + γ | 9.90e-19 | -0.38 | 0 | McElroy et al. 2013 | — |
| 194 | O + O → O₂ + γ | 4.90e-20 | 1.58 | 0 | Prasad & Huntress 1980 | — |
| 195 | CH + O → H + CO | $`6.02\times10^{-11} T_{300}^{0.10} e^{4.50/T}`$ for $`T < 2000`$ K, $`1.02\times10^{-10} e^{-914/T}`$ above | — | — | Baulch et al. 2005 | held below 10 K (§4.2.3) |
| 196 | CH + O → e⁻ + HCO⁺ | 1.09e-11 | -2.19 | 165.1 | MacGregor & Berry 1973 | — |
| 197 | CH₂ + O → H + H + CO | 1.33e-10 | 0 | 0 | Mallard et al. 1994 | — |
| 198 | CH₃ + O → H + H₂CO | 1.30e-10 | 0 | 0 | Mallard et al. 1994 | — |
| 200 | C₂ + O → C + CO | 2.00e-10 | -0.12 | 0 | Wakelam et al. 2012 | — |
| 201 | O + HCO → H + CO₂ | 5.00e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 202 | O + HCO → OH + CO | 5.00e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 203 | O + O₂H → O₂ + OH | $`5.76\times10^{-11} T_{300}^{-0.3} e^{-7.5/T}`$ for $`T > 200`$ K, the 200 K value below | — | — | Mallard et al. 1994 | — |
| 204 | OH + HCO → CO + H₂O | 1.70e-10 | 0 | 0 | Mallard et al. 1994 | — |
| 205 | OH + H₂CO → H₂O + HCO | $`7.76\times10^{-12} T_{300}^{0.82} e^{30.6/T}`$ for $`T > 200`$ K, the 200 K value below | — | — | Mallard et al. 1994 | — |
| 206 | OH + O₂H → O₂ + H₂O | $`8.58\times10^{-11} T_{300}^{-0.56} e^{-14.8/T}`$ for $`T > 200`$ K, the 200 K value below | — | — | Mallard et al. 1994 | — |
| 207 | HCO + HCO → CO + H₂CO | 3.00e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 208 | H⁺ + CH → H + CH⁺ | 1.90e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 209 | H⁺ + CH₂ → H₂ + CH⁺ | 1.40e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 210 | H⁺ + CH₂ → H + CH₂⁺ | 1.40e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 211 | H⁺ + CH₃ → H + CH₃⁺ | 3.40e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 212 | H⁺ + CH₄ → H₂ + CH₃⁺ | 2.30e-9 | 0 | 0 | Huntress 1975 | — |
| 213 | H⁺ + CH₄ → H + CH₄⁺ | 1.50e-9 | 0 | 0 | Huntress 1975 | — |
| 214 | H⁺ + OH → H + OH⁺ | 2.10e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 215 | H⁺ + H₂O → H + H₂O⁺ | 6.90e-9 | -0.5 | 0 | Smith et al. 1992 | — |
| 216 | H⁺ + C₂ → H + C₂⁺ | 3.10e-9 | 0 | 0 | McElroy et al. 2013 | — |
| 217 | H⁺ + HCO → H₂ + CO⁺ | 9.40e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 218 | H⁺ + HCO → H₂⁺ + CO | 9.40e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 219 | H⁺ + HCO → H + HCO⁺ | 9.40e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 220 | H⁺ + H₂CO → H + H₂CO⁺ | 2.96e-9 | -0.5 | 0 | Sen et al. 1992 | — |
| 221 | H⁺ + H₂CO → H₂ + HCO⁺ | 3.57e-9 | -0.5 | 0 | Sen et al. 1992 | — |
| 222 | H⁺ + O₂ → H + O₂⁺ | 2.00e-9 | 0 | 0 | Smith et al. 1992 | — |
| 223 | H⁺ + CO₂ → O + HCO⁺ | 3.50e-9 | 0 | 0 | Smith et al. 1992 | — |
| 224 | H⁻ + C → e⁻ + CH | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 225 | H⁻ + O → e⁻ + OH | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 226 | H⁻ + CH → e⁻ + CH₂ | 1.00e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 227 | H⁻ + CH₂ → e⁻ + CH₃ | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 228 | H⁻ + CH₃ → e⁻ + CH₄ | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 229 | H⁻ + OH → e⁻ + H₂O | 1.00e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 230 | H⁻ + CO → e⁻ + HCO | 2.00e-11 | 0 | 0 | Martinez et al. 2010 | spin-allowed s-wave reverse cap and detailed-balance forward (§4.2.3) |
| 231 | H⁻ + HCO → e⁻ + H₂CO | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 232 | H₂⁺ + C → H + CH⁺ | 2.40e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 233 | H₂⁺ + O → H + OH⁺ | 1.50e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 234 | H₂⁺ + CH → H₂ + CH⁺ | 7.10e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 235 | H₂⁺ + CH → H + CH₂⁺ | 7.10e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 236 | H₂⁺ + CH₂ → H + CH₃⁺ | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 237 | H₂⁺ + CH₂ → H₂ + CH₂⁺ | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 238 | H₂⁺ + CH₄ → H₂ + CH₄⁺ | 1.40e-9 | 0 | 0 | Kim & Huntress 1975 | — |
| 239 | H₂⁺ + CH₄ → H + CH₅⁺ | 1.14e-10 | 0 | 0 | Kim & Huntress 1975 | — |
| 240 | H₂⁺ + CH₄ → H + H₂ + CH₃⁺ | 2.30e-9 | 0 | 0 | Kim & Huntress 1975 | — |
| 241 | H₂⁺ + OH → H₂ + OH⁺ | 7.60e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 242 | H₂⁺ + OH → H + H₂O⁺ | 7.60e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 243 | H₂⁺ + H₂O → H₂ + H₂O⁺ | 3.90e-9 | -0.5 | 0 | Kim & Huntress 1975 | — |
| 244 | H₂⁺ + H₂O → H + H₃O⁺ | 3.40e-9 | -0.5 | 0 | Kim & Huntress 1975 | — |
| 245 | H₂⁺ + C₂ → H₂ + C₂⁺ | 1.10e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 246 | H₂⁺ + CO → H₂ + CO⁺ | 6.44e-10 | 0 | 0 | Kim & Huntress 1975 | — |
| 247 | H₂⁺ + CO → H + HCO⁺ | 2.16e-9 | 0 | 0 | Kim & Huntress 1975 | — |
| 248 | H₂⁺ + HCO → H₃⁺ + CO | 1.00e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 249 | H₂⁺ + HCO → H₂ + HCO⁺ | 1.00e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 250 | H₂⁺ + H₂CO → H₂ + H₂CO⁺ | 1.40e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 251 | H₂⁺ + H₂CO → H + H₂ + HCO⁺ | 1.40e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 252 | H₂⁺ + O₂ → H + O₂H⁺ | 1.90e-9 | 0 | 0 | Kim & Huntress 1975 | — |
| 253 | H₂⁺ + O₂ → H₂ + O₂⁺ | 8.00e-10 | 0 | 0 | Kim & Huntress 1975 | — |
| 254 | H₂⁺ + CO₂ → H + HOCO⁺ | 2.35e-9 | 0 | 0 | McAllister & Pitman 1976 | — |
| 255 | H₃⁺ + C → H₂ + CH⁺ | 2.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 256 | H₃⁺ + O → H₂ + OH⁺ | $`7.98\times10^{-10} T_{300}^{-0.16} e^{-1.4/T}`$ for $`T < 400`$ K, the 400 K value above | — | — | Bettens et al. 1999 | — |
| 257 | H₃⁺ + CH → H₂ + CH₂⁺ | 1.20e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 258 | H₃⁺ + CH₂ → H₂ + CH₃⁺ | 1.70e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 259 | H₃⁺ + CH₃ → H₂ + CH₄⁺ | 2.10e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 260 | H₃⁺ + CH₄ → H₂ + CH₅⁺ | 2.40e-9 | 0 | 0 | Payzant et al. 1975 | — |
| 261 | H₃⁺ + OH → H₂ + H₂O⁺ | 1.30e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 262 | H₃⁺ + H₂O → H₂ + H₃O⁺ | 5.90e-9 | -0.5 | 0 | Anicich et al. 1975 | — |
| 263 | H₃⁺ + CO → H₂ + HCO⁺ | 1.36e-9 | -0.14 | -3.4 | Klippenstein et al. 2009 | held below 10 K and above 400 K (§4.2.3) |
| 264 | H₃⁺ + HCO → H₂ + H₂CO⁺ | 1.70e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 265 | H₃⁺ + H₂CO → H₂ + H₂COH⁺ | 6.30e-9 | -0.5 | 0 | Tanner et al. 1979 | — |
| 266 | H₃⁺ + CO₂ → H₂ + HOCO⁺ | 2.00e-9 | 0 | 0 | Rakshit 1982 | — |
| 267 | He⁺ + CH → H + He + C⁺ | 1.10e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 268 | He⁺ + CH → He + CH⁺ | 5.00e-10 | -0.5 | 0 | McElroy et al. 2013 | — |
| 269 | He⁺ + CH₂ → H + He + CH⁺ | 7.50e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 270 | He⁺ + CH₂ → H₂ + He + C⁺ | 7.50e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 271 | He⁺ + CH₃ → H₂ + He + CH⁺ | 1.80e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 272 | He⁺ + CH₄ → H⁺ + He + CH₃ | 4.80e-10 | 0 | 0 | Mauclaire et al. 1978 | — |
| 273 | He⁺ + CH₄ → H₂ + He + CH⁺ | 2.40e-10 | 0 | 0 | Mauclaire et al. 1978 | fourth product H (§4.2.4) |
| 274 | He⁺ + CH₄ → H₂ + He + CH₂⁺ | 9.50e-10 | 0 | 0 | Mauclaire et al. 1978 | — |
| 275 | He⁺ + CH₄ → H + He + CH₃⁺ | 8.50e-11 | 0 | 0 | Mauclaire et al. 1978 | — |
| 276 | He⁺ + CH₄ → He + CH₄⁺ | 5.10e-11 | 0 | 0 | Mauclaire et al. 1978 | — |
| 277 | He⁺ + OH → H + He + O⁺ | 1.10e-9 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 278 | He⁺ + H₂O → H⁺ + He + OH | 2.04e-10 | -0.5 | 0 | Mauclaire et al. 1978 | — |
| 279 | He⁺ + H₂O → H + He + OH⁺ | 2.86e-10 | -0.5 | 0 | Mauclaire et al. 1978 | — |
| 280 | He⁺ + H₂O → He + H₂O⁺ | 6.05e-11 | -0.5 | 0 | Mauclaire et al. 1978 | — |
| 281 | He⁺ + C₂ → He + C + C⁺ | 1.60e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 282 | He⁺ + C₂ → He + C₂⁺ | 5.00e-10 | 0 | 0 | McElroy et al. 2013 | — |
| 283 | He⁺ + CO → He + C⁺ + O | 1.60e-9 | 0 | 0 | Anicich et al. 1977 | — |
| 284 | He⁺ + HCO → H + He + CO⁺ | 4.90e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 285 | He⁺ + HCO → He + CH⁺ + O | 4.90e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 286 | He⁺ + HCO → HeH⁺ + CO | 3.00e-10 | -0.5 | 0 | Prasad & Huntress 1980 | — |
| 287 | He⁺ + H₂CO → H₂ + He + CO⁺ | 1.88e-9 | -0.5 | 0 | Sen et al. 1992 | — |
| 288 | He⁺ + H₂CO → H + He + HCO⁺ | 1.14e-9 | -0.5 | 0 | Sen et al. 1992 | — |
| 289 | He⁺ + O₂ → He + O + O⁺ | 1.10e-9 | 0 | 0 | Adams & Smith 1976 | — |
| 290 | He⁺ + O₂ → He + O₂⁺ | 3.30e-11 | 0 | 0 | Adams & Smith 1976 | — |
| 291 | He⁺ + CO₂ → He + C + O₂⁺ | 1.10e-11 | 0 | 0 | Adams & Smith 1976 | — |
| 292 | He⁺ + CO₂ → He + CO + O⁺ | 1.00e-10 | 0 | 0 | Adams & Smith 1976 | — |
| 293 | He⁺ + CO₂ → He + O + CO⁺ | 8.70e-10 | 0 | 0 | Adams & Smith 1976 | — |
| 294 | He⁺ + CO₂ → He + C⁺ + O₂ | 4.00e-11 | 0 | 0 | Anicich et al. 1977 | — |
| 295 | H + C⁺ → CH⁺ + γ | 1.70e-17 | 0 | 0 | Prasad & Huntress 1980 | — |
| 296 | C⁺ + O → CO⁺ + γ | 3.14e-18 | -0.15 | 68 | Dalgarno et al. 1990 | — |
| 297 | H⁻ + C⁺ → H + C | 7.51e-8 | -0.50 | 0 | Harada & Herbst 2008 | — |
| 298 | H₂ + C⁺ → CH₂⁺ + γ | 2.00e-16 | -1.30 | 23 | Wakelam et al. 2012 | — |
| 299 | CH + C⁺ → H + C₂⁺ | 3.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 300 | CH + C⁺ → C + CH⁺ | 3.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 301 | CH₂ + C⁺ → C + CH₂⁺ | 5.20e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 302 | C⁺ + OH → H + CO⁺ | 7.70e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 303 | C⁺ + H₂O → H + HCO⁺ | 9.00e-10 | -0.50 | 0 | Anicich et al. 1976 | — |
| 304 | C⁺ + HCO → C + HCO⁺ | 4.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 305 | C⁺ + HCO → CH⁺ + CO | 4.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 306 | C⁺ + H₂CO → CH₂⁺ + CO | 2.34e-9 | -0.50 | 0 | Smith & Adams 1978 | — |
| 307 | C⁺ + H₂CO → CH + HCO⁺ | 7.80e-10 | -0.50 | 0 | Smith & Adams 1978 | — |
| 308 | C⁺ + H₂CO → C + H₂CO⁺ | 7.80e-10 | -0.50 | 0 | Smith & Adams 1978 | — |
| 309 | C⁺ + O₂ → O + CO⁺ | 3.42e-10 | 0 | 0 | Martinez et al. 2008 | — |
| 310 | C⁺ + O₂ → CO + O⁺ | 4.54e-10 | 0 | 0 | Martinez et al. 2008 | — |
| 311 | C⁺ + CO₂ → CO + CO⁺ | 1.10e-9 | 0 | 0 | Fahey et al. 1981 | — |
| 312 | H + CH⁺ → H₂ + C⁺ | $`9.06\times10^{-10} T_{300}^{-0.37} e^{-29.1/T}`$ for $`T < 1000`$ K, the 1000 K value above | — | — | Plasil et al. 2011 | — |
| 313 | C + CH⁺ → H + C₂⁺ | 1.20e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 314 | CH⁺ + O → H + CO⁺ | 3.50e-10 | 0 | 0 | Viggiano et al. 1980 | — |
| 315 | H₂ + CH⁺ → H + CH₂⁺ | 1.20e-9 | 0 | 0 | McEwan et al. 1999 | — |
| 316 | CH + CH⁺ → H₂ + C₂⁺ | 7.40e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 317 | CH⁺ + OH → H₂ + CO⁺ | 7.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 318 | CH⁺ + H₂O → H₂ + HCO⁺ | 2.90e-9 | -0.50 | 0 | Adams & Smith 1977 | — |
| 319 | CH⁺ + H₂O → C + H₃O⁺ | 5.80e-10 | -0.50 | 0 | Adams & Smith 1977 | — |
| 320 | CH⁺ + H₂O → H + H₂CO⁺ | 5.80e-10 | -0.50 | 0 | Adams & Smith 1977 | — |
| 322 | CH⁺ + HCO → CH₂⁺ + CO | 4.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 323 | CH⁺ + HCO → CH + HCO⁺ | 4.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 324 | CH⁺ + H₂CO → CH₃⁺ + CO | 9.60e-10 | -0.50 | 0 | Smith & Adams 1978 | — |
| 325 | CH⁺ + H₂CO → CH₂ + HCO⁺ | 9.60e-10 | -0.50 | 0 | Smith & Adams 1978 | — |
| 326 | CH⁺ + H₂CO → C + H₂COH⁺ | 9.60e-10 | -0.50 | 0 | Smith & Adams 1978 | — |
| 327 | CH⁺ + O₂ → O + HCO⁺ | 9.70e-10 | 0 | 0 | Adams & Smith 1977 | — |
| 328 | CH⁺ + O₂ → HCO + O⁺ | 1.00e-11 | 0 | 0 | Adams & Smith 1977 | — |
| 329 | CH⁺ + O₂ → OH + CO⁺ | 1.00e-11 | 0 | 0 | Adams & Smith 1977 | — |
| 330 | CH⁺ + CO₂ → CO + HCO⁺ | 1.60e-9 | 0 | 0 | Adams & Smith 1977 | — |
| 331 | CH₂⁺ + O → H + HCO⁺ | 7.50e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 332 | H₂ + CH₂⁺ → H + CH₃⁺ | 1.60e-9 | 0 | 0 | Adams & Smith 1977 | — |
| 333 | CH₂⁺ + H₂O → H + H₂COH⁺ | 1.20e-9 | -0.50 | 0 | Huntress et al. 1980 | — |
| 334 | CH₂⁺ + HCO → CH₃⁺ + CO | 4.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 335 | CH₂⁺ + H₂CO → CH₃ + HCO⁺ | 2.81e-9 | -0.50 | 0 | Smith & Adams 1978 | — |
| 336 | CH₂⁺ + O₂ → OH + HCO⁺ | 9.10e-10 | 0 | 0 | Adams & Smith 1977 | — |
| 337 | CH₂⁺ + CO₂ → CO + H₂CO⁺ | 1.60e-9 | 0 | 0 | Smith & Adams 1978 | — |
| 338 | CH₃⁺ + O → H₂ + HCO⁺ | 4.00e-10 | 0 | 0 | Fehsenfeld 1976 | — |
| 339 | CH₃⁺ + O → H + H₂CO⁺ | 4.00e-11 | 0 | 0 | Fehsenfeld 1976 | — |
| 340 | H₂ + CH₃⁺ → CH₅⁺ + γ | 3.92e-16 | -2.29 | 21.3 | Wakelam et al. 2012 | — |
| 341 | CH₃⁺ + OH → H₂ + H₂CO⁺ | 7.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 342 | CH₃⁺ + HCO → CH₄⁺ + CO | 4.40e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 343 | CH₃⁺ + HCO → CH₃ + HCO⁺ | 4.40e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 344 | CH₃⁺ + H₂CO → CH₄ + HCO⁺ | 1.60e-9 | -0.50 | 0 | Smith & Adams 1978 | — |
| 345 | CH₃⁺ + O₂ → O + H₂COH⁺ | 5.00e-12 | 0 | 0 | Herbst & Leung 1986 | — |
| 346 | H + O⁺ → H⁺ + O | 5.66e-10 | 0.36 | -8.6 | Stancil et al. 1999 | held below 10 K (§4.2.3) |
| 347 | H⁻ + O⁺ → H + O | 7.51e-8 | -0.50 | 0 | Harada & Herbst 2008 | — |
| 348 | H₂ + O⁺ → H + OH⁺ | 1.70e-9 | 0 | 0 | Adams et al. 1980 | — |
| 349 | CH + O⁺ → CH⁺ + O | 3.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 350 | CH + O⁺ → H + CO⁺ | 3.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 351 | CH₂ + O⁺ → CH₂⁺ + O | 9.70e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 352 | CH₄ + O⁺ → CH₃⁺ + OH | 1.10e-10 | 0 | 0 | Adams et al. 1980 | — |
| 353 | CH₄ + O⁺ → CH₄⁺ + O | 8.90e-10 | 0 | 0 | Adams et al. 1980 | — |
| 354 | OH + O⁺ → O + OH⁺ | 3.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 355 | OH + O⁺ → H + O₂⁺ | 3.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 356 | H₂O + O⁺ → O + H₂O⁺ | 3.20e-9 | -0.50 | 0 | Adams et al. 1980 | — |
| 357 | C₂ + O⁺ → C₂⁺ + O | 4.80e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 358 | C₂ + O⁺ → C + CO⁺ | 4.80e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 359 | HCO + O⁺ → CO + OH⁺ | 4.30e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 360 | HCO + O⁺ → O + HCO⁺ | 4.30e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 361 | H₂CO + O⁺ → OH + HCO⁺ | 1.40e-9 | -0.50 | 0 | Adams et al. 1980 | — |
| 362 | H₂CO + O⁺ → O + H₂CO⁺ | 2.10e-9 | -0.50 | 0 | Adams et al. 1980 | — |
| 363 | O₂ + O⁺ → O + O₂⁺ | 1.90e-11 | 0 | 0 | Adams et al. 1980 | — |
| 364 | CO₂ + O⁺ → CO + O₂⁺ | 9.40e-10 | 0 | 0 | Adams et al. 1980 | — |
| 365 | H + CH₄⁺ → H₂ + CH₃⁺ | 1.00e-11 | 0 | 0 | Karpas et al. 1979 | — |
| 366 | CH₄⁺ + O → CH₃⁺ + OH | 1.00e-9 | 0 | 0 | McElroy et al. 2013 | — |
| 367 | H₂ + CH₄⁺ → H + CH₅⁺ | 4.89e-11 | -0.14 | -36.1 | Adams & Smith 1977 | held below 15 K (§4.2.3) |
| 368 | CH₄ + CH₄⁺ → CH₃ + CH₅⁺ | 1.50e-9 | 0 | 0 | Adams & Smith 1977 | — |
| 369 | CH₄⁺ + H₂O → CH₃ + H₃O⁺ | 2.60e-9 | -0.50 | 0 | Adams & Smith 1977 | — |
| 370 | CH₄⁺ + CO → CH₃ + HCO⁺ | 1.40e-9 | 0 | 0 | Adams & Smith 1977 | — |
| 371 | CH₄⁺ + H₂CO → CH₄ + H₂CO⁺ | 1.62e-9 | -0.50 | 0 | Smith & Adams 1978 | — |
| 372 | CH₄⁺ + H₂CO → CH₃ + H₂COH⁺ | 1.98e-9 | -0.50 | 0 | Smith & Adams 1978 | — |
| 373 | CH₄⁺ + O₂ → CH₄ + O₂⁺ | 3.90e-10 | 0 | 0 | Anicich 1993 | — |
| 374 | CH₄⁺ + CO₂ → CH₃ + HOCO⁺ | 1.20e-9 | 0 | 0 | Adams & Smith 1977 | — |
| 375 | C + OH⁺ → CH⁺ + O | 1.20e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 376 | O + OH⁺ → H + O₂⁺ | 7.10e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 377 | H₂ + OH⁺ → H + H₂O⁺ | 1.01e-9 | 0 | 0 | Jones et al. 1981 | — |
| 378 | CH + OH⁺ → CH⁺ + OH | 3.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 379 | CH + OH⁺ → CH₂⁺ + O | 3.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 380 | CH₂ + OH⁺ → CH₂⁺ + OH | 4.80e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 381 | CH₂ + OH⁺ → CH₃⁺ + O | 4.80e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 382 | CH₄ + OH⁺ → CH₂ + H₃O⁺ | 1.31e-9 | 0 | 0 | Payzant et al. 1975 | — |
| 383 | CH₄ + OH⁺ → CH₅⁺ + O | 1.95e-10 | 0 | 0 | Payzant et al. 1975 | — |
| 384 | OH + OH⁺ → O + H₂O⁺ | 7.00e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 385 | H₂O + OH⁺ → OH + H₂O⁺ | 1.59e-9 | -0.50 | 0 | Huntress & Pinizzotto 1973 | — |
| 386 | H₂O + OH⁺ → O + H₃O⁺ | 1.30e-9 | -0.50 | 0 | Huntress & Pinizzotto 1973 | — |
| 387 | C₂ + OH⁺ → C₂⁺ + OH | 4.80e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 388 | CO + OH⁺ → O + HCO⁺ | 1.05e-9 | 0 | 0 | Jones et al. 1981 | — |
| 389 | HCO + OH⁺ → CO + H₂O⁺ | 2.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 390 | HCO + OH⁺ → OH + HCO⁺ | 2.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 391 | HCO + OH⁺ → O + H₂CO⁺ | 2.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 392 | H₂CO + OH⁺ → O + H₂COH⁺ | 1.12e-9 | -0.50 | 0 | Karpas & Huntress 1978 | — |
| 393 | H₂CO + OH⁺ → OH + H₂CO⁺ | 7.44e-10 | -0.50 | 0 | Karpas & Huntress 1978 | — |
| 394 | O₂ + OH⁺ → OH + O₂⁺ | 5.90e-10 | 0 | 0 | Jones et al. 1981 | — |
| 395 | CO₂ + OH⁺ → O + HOCO⁺ | 1.44e-9 | 0 | 0 | Jones et al. 1981 | — |
| 397 | C + CH₅⁺ → CH₄ + CH⁺ | 1.20e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 398 | CH₅⁺ + O → CH₂ + H₃O⁺ | 2.20e-10 | 0 | 0 | Viggiano et al. 1980 | — |
| 399 | CH₅⁺ + O → H₂ + H₂COH⁺ | 4.40e-12 | 0 | 0 | Viggiano et al. 1980 | — |
| 400 | CH + CH₅⁺ → CH₄ + CH₂⁺ | 6.90e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 401 | CH₂ + CH₅⁺ → CH₄ + CH₃⁺ | 9.60e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 402 | CH₅⁺ + OH → CH₄ + H₂O⁺ | 7.00e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 403 | CH₅⁺ + H₂O → CH₄ + H₃O⁺ | 3.70e-9 | -0.50 | 0 | McElroy et al. 2013 | — |
| 404 | CH₅⁺ + CO → CH₄ + HCO⁺ | 1.00e-9 | 0 | 0 | Payzant et al. 1975 | — |
| 405 | CH₅⁺ + HCO → CH₄ + H₂CO⁺ | 8.50e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 406 | CH₅⁺ + H₂CO → CH₄ + H₂COH⁺ | 4.50e-9 | -0.50 | 0 | Tanner et al. 1979 | — |
| 408 | C + H₂O⁺ → CH⁺ + OH | 1.10e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 409 | O + H₂O⁺ → H₂ + O₂⁺ | 4.00e-11 | 0 | 0 | Viggiano et al. 1980 | — |
| 410 | H₂ + H₂O⁺ → H + H₃O⁺ | 6.40e-10 | 0 | 0 | Rakshit & Warneck 1980 | — |
| 411 | CH + H₂O⁺ → CH⁺ + H₂O | 3.40e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 412 | CH + H₂O⁺ → CH₂⁺ + OH | 3.40e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 413 | CH₂ + H₂O⁺ → CH₃⁺ + OH | 4.70e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 414 | CH₂ + H₂O⁺ → CH₂⁺ + H₂O | 4.70e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 415 | CH₄ + H₂O⁺ → CH₃ + H₃O⁺ | 1.40e-9 | 0 | 0 | Rakshit & Warneck 1980 | — |
| 416 | OH + H₂O⁺ → O + H₃O⁺ | 6.90e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 417 | H₂O + H₂O⁺ → OH + H₃O⁺ | 2.10e-9 | -0.50 | 0 | Huntress & Pinizzotto 1973 | — |
| 418 | C₂ + H₂O⁺ → C₂⁺ + H₂O | 4.70e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 419 | CO + H₂O⁺ → OH + HCO⁺ | 5.00e-10 | 0 | 0 | Jones et al. 1981 | — |
| 420 | HCO + H₂O⁺ → CO + H₃O⁺ | 2.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 421 | HCO + H₂O⁺ → H₂O + HCO⁺ | 2.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 422 | HCO + H₂O⁺ → OH + H₂CO⁺ | 2.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 423 | H₂CO + H₂O⁺ → H₂O + H₂CO⁺ | 1.41e-9 | -0.50 | 0 | Karpas & Huntress 1978 | — |
| 424 | H₂CO + H₂O⁺ → OH + H₂COH⁺ | 6.62e-10 | -0.50 | 0 | Karpas & Huntress 1978 | — |
| 425 | O₂ + H₂O⁺ → H₂O + O₂⁺ | 4.60e-10 | 0 | 0 | Rakshit & Warneck 1980 | — |
| 426 | C + H₃O⁺ → H₂ + HCO⁺ | 1.00e-11 | 0 | 0 | Prasad & Huntress 1980 | — |
| 427 | H⁻ + H₃O⁺ → H + H + H₂O | 7.51e-8 | -0.50 | 0 | Harada & Herbst 2008 | §4.2.4 |
| 428 | H⁻ + HCO⁺ → H + HCO | 3.76e-8 | -0.50 | 0 | Harada & Herbst 2008 | §4.2.4 |
| 429 | CH + H₃O⁺ → CH₂⁺ + H₂O | 6.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 430 | CH₂ + H₃O⁺ → CH₃⁺ + H₂O | 9.40e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 431 | H₂CO + H₃O⁺ → H₂O + H₂COH⁺ | 3.40e-9 | -0.50 | 0 | Tanner et al. 1979 | — |
| 432 | C + C₂⁺ → C₂ + C⁺ | 1.10e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 433 | C₂⁺ + O → C + CO⁺ | 3.10e-10 | 0 | 0 | Viggiano et al. 1980 | — |
| 434 | CH + C₂⁺ → C₂ + CH⁺ | 3.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 435 | CH₂ + C₂⁺ → C₂ + CH₂⁺ | 4.50e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 437 | C₂⁺ + HCO → C₂ + HCO⁺ | 3.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 438 | C₂⁺ + O₂ → CO + CO⁺ | 8.00e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 439 | H + CO⁺ → H⁺ + CO | 7.50e-10 | 0 | 0 | Federer et al. 1984 | — |
| 440 | C + CO⁺ → C⁺ + CO | 1.10e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 441 | O + CO⁺ → CO + O⁺ | 1.40e-10 | 0 | 0 | Fehsenfeld & Ferguson 1972 | — |
| 442 | H₂ + CO⁺ → H + HCO⁺ | 7.50e-10 | 0 | 0 | Scott et al. 1997 | — |
| 443 | CH + CO⁺ → CH⁺ + CO | 3.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 444 | CH + CO⁺ → C + HCO⁺ | 3.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 445 | CH₂ + CO⁺ → CH₂⁺ + CO | 4.30e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 446 | CH₂ + CO⁺ → CH + HCO⁺ | 4.30e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 447 | CH₄ + CO⁺ → CH₄⁺ + CO | 7.93e-10 | 0 | 0 | Adams et al. 1978 | — |
| 448 | CH₄ + CO⁺ → CH₃ + HCO⁺ | 4.55e-10 | 0 | 0 | Adams et al. 1978 | — |
| 449 | OH + CO⁺ → CO + OH⁺ | 3.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 450 | OH + CO⁺ → O + HCO⁺ | 3.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 451 | H₂O + CO⁺ → CO + H₂O⁺ | 1.72e-9 | -0.50 | 0 | Huntress et al. 1980 | — |
| 452 | H₂O + CO⁺ → OH + HCO⁺ | 8.84e-10 | -0.50 | 0 | Huntress et al. 1980 | — |
| 453 | C₂ + CO⁺ → C₂⁺ + CO | 8.40e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 454 | HCO + CO⁺ → CO + HCO⁺ | 7.40e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 455 | H₂CO + CO⁺ → HCO + HCO⁺ | 1.65e-9 | -0.50 | 0 | Adams et al. 1978 | — |
| 456 | H₂CO + CO⁺ → CO + H₂CO⁺ | 1.35e-9 | -0.50 | 0 | Adams et al. 1978 | — |
| 457 | O₂ + CO⁺ → CO + O₂⁺ | 1.20e-10 | 0 | 0 | Adams et al. 1978 | — |
| 458 | C + HCO⁺ → CH⁺ + CO | 1.10e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 459 | H⁻ + HCO⁺ → H + H + CO | 3.76e-8 | -0.50 | 0 | Harada & Herbst 2008 | §4.2.4 |
| 460 | CH + HCO⁺ → CH₂⁺ + CO | 6.30e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 461 | CH₂ + HCO⁺ → CH₃⁺ + CO | 8.60e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 463 | OH + HCO⁺ → H + HOCO⁺ | 1.00e-9 | -0.50 | 0 | McElroy et al. 2013 | — |
| 464 | H₂O + HCO⁺ → CO + H₃O⁺ | 2.50e-9 | -0.50 | 0 | Adams et al. 1978 | — |
| 465 | HCO + HCO⁺ → CO + H₂CO⁺ | 7.30e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 466 | H₂CO + HCO⁺ → CO + H₂COH⁺ | 3.30e-9 | -0.50 | 0 | Tanner et al. 1979 | — |
| 467 | CH + H₂CO⁺ → CH⁺ + H₂CO | 3.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 468 | CH + H₂CO⁺ → CH₂⁺ + HCO | 3.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 469 | CH₂ + H₂CO⁺ → CH₃⁺ + HCO | 4.30e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 470 | CH₂ + H₂CO⁺ → CH₂⁺ + H₂CO | 4.30e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 471 | CH₄ + H₂CO⁺ → CH₃ + H₂COH⁺ | 9.35e-11 | 0 | 0 | Adams et al. 1978 | — |
| 472 | H₂O + H₂CO⁺ → HCO + H₃O⁺ | 2.60e-9 | -0.50 | 0 | Adams et al. 1978 | — |
| 473 | HCO + H₂CO⁺ → H₂CO + HCO⁺ | 3.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 474 | HCO + H₂CO⁺ → CO + H₂COH⁺ | 3.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 475 | H₂CO + H₂CO⁺ → HCO + H₂COH⁺ | 3.20e-9 | -0.50 | 0 | Adams et al. 1978 | — |
| 476 | O₂ + H₂CO⁺ → O₂H + HCO⁺ | 7.70e-11 | 0 | 0 | Adams et al. 1978 | — |
| 477 | CH + H₂COH⁺ → CH₂⁺ + H₂CO | 6.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 479 | C + O₂⁺ → O + CO⁺ | 5.20e-11 | 0 | 0 | Prasad & Huntress 1980 | — |
| 480 | C + O₂⁺ → C⁺ + O₂ | 5.20e-11 | 0 | 0 | Prasad & Huntress 1980 | — |
| 481 | CH + O₂⁺ → CH⁺ + O₂ | 3.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 482 | CH + O₂⁺ → O + HCO⁺ | 3.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 483 | CH₂ + O₂⁺ → O + H₂CO⁺ | 4.30e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 484 | CH₂ + O₂⁺ → CH₂⁺ + O₂ | 4.30e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 485 | C₂ + O₂⁺ → CO + CO⁺ | 4.10e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 486 | C₂ + O₂⁺ → C₂⁺ + O₂ | 4.10e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 487 | HCO + O₂⁺ → CO + O₂H⁺ | 3.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 488 | HCO + O₂⁺ → O₂ + HCO⁺ | 3.60e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 489 | H₂CO + O₂⁺ → H + O₂ + HCO⁺ | 2.30e-10 | -0.50 | 0 | Adams et al. 1980 | — |
| 490 | H₂CO + O₂⁺ → O₂ + H₂CO⁺ | 2.07e-9 | -0.50 | 0 | Adams et al. 1980 | — |
| 491 | C + O₂H⁺ → CH⁺ + O₂ | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 492 | O + O₂H⁺ → O₂ + OH⁺ | 6.20e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 493 | H₂ + O₂H⁺ → H₃⁺ + O₂ | 6.40e-10 | 0 | 0 | Adams & Smith 1984 | — |
| 494 | CH + O₂H⁺ → CH₂⁺ + O₂ | 6.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 495 | CH₂ + O₂H⁺ → CH₃⁺ + O₂ | 8.50e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 496 | OH + O₂H⁺ → O₂ + H₂O⁺ | 6.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 497 | H₂O + O₂H⁺ → O₂ + H₃O⁺ | 8.20e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 498 | CO + O₂H⁺ → O₂ + HCO⁺ | 8.40e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 499 | HCO + O₂H⁺ → O₂ + H₂CO⁺ | 7.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 500 | H₂CO + O₂H⁺ → O₂ + H₂COH⁺ | 9.80e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 501 | CO₂ + O₂H⁺ → O₂ + HOCO⁺ | 1.10e-9 | 0 | 0 | Lindinger et al. 1975 | — |
| 502 | C + HOCO⁺ → CH⁺ + CO₂ | 1.00e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 503 | O + HOCO⁺ → O₂ + HCO⁺ | 1.00e-9 | 0 | 0 | McElroy et al. 2013 | — |
| 504 | CH₄ + HOCO⁺ → CH₅⁺ + CO₂ | 7.80e-10 | 0 | 0 | Payzant et al. 1975 | — |
| 505 | H₂O + HOCO⁺ → CO₂ + H₃O⁺ | 2.30e-9 | -0.50 | 0 | Rakshit 1982 | — |
| 506 | CO + HOCO⁺ → CO₂ + HCO⁺ | 7.80e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 507 | e⁻ + C⁺ → C + γ | 2.36e-12 | -0.29 | -17.6 | Nahar & Pradhan 1997 | held below 10 K (§4.2.3) |
| 508 | e⁻ + CH⁺ → H + C | 1.50e-7 | -0.42 | 0 | Mitchell 1990 | — |
| 509 | e⁻ + CH₂⁺ → H₂ + C | 7.68e-8 | -0.60 | 0 | Larson et al. 1998 | — |
| 510 | e⁻ + CH₂⁺ → H + CH | 1.60e-7 | -0.60 | 0 | Larson et al. 1998 | — |
| 511 | e⁻ + CH₃⁺ → H + CH₂ | 7.75e-8 | -0.50 | 0 | Mitchell 1990 | — |
| 512 | e⁻ + CH₃⁺ → H₂ + CH | 1.95e-7 | -0.50 | 0 | Mitchell 1990 | — |
| 513 | e⁻ + CH₃⁺ → H + H + CH | 2.00e-7 | -0.40 | 0 | McElroy et al. 2013 | — |
| 514 | e⁻ + CH₃⁺ → CH₃ + γ | 1.10e-10 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 515 | e⁻ + O⁺ → O + γ | 3.24e-12 | -0.66 | 0 | Nahar 1999 | — |
| 516 | e⁻ + CH₄⁺ → H + CH₃ | 1.75e-7 | -0.50 | 0 | Mitchell 1990 | — |
| 517 | e⁻ + CH₄⁺ → H + H + CH₂ | 1.75e-7 | -0.50 | 0 | Mitchell 1990 | — |
| 518 | e⁻ + OH⁺ → H + O | 3.75e-8 | -0.50 | 0 | Mitchell 1990 | — |
| 519 | e⁻ + CH₅⁺ → H + CH₄ | 1.40e-8 | -0.52 | 0 | Semaniak et al. 1998 | — |
| 520 | e⁻ + CH₅⁺ → H₂ + CH₃ | 1.40e-8 | -0.52 | 0 | Semaniak et al. 1998 | — |
| 521 | e⁻ + H₂O⁺ → H + OH | 8.60e-8 | -0.50 | 0 | Rosén et al. 2000 | — |
| 522 | e⁻ + H₂O⁺ → H₂ + O | 3.90e-8 | -0.50 | 0 | Rosén et al. 2000 | — |
| 523 | e⁻ + H₃O⁺ → H + H₂O | 7.09e-8 | -0.50 | 0 | Novotný et al. 2010 | — |
| 524 | e⁻ + H₃O⁺ → H + H + OH | 3.05e-7 | -0.50 | 0 | Novotný et al. 2010 | — |
| 525 | e⁻ + C₂⁺ → C + C | 3.00e-7 | -0.50 | 0 | Mitchell 1990 | — |
| 526 | e⁻ + CO⁺ → C + O | 2.00e-7 | -0.48 | 0 | McElroy et al. 2013 | — |
| 527 | e⁻ + HCO⁺ → H + CO | 2.40e-7 | -0.69 | 0 | Mitchell 1990 | — |
| 528 | e⁻ + H₂CO⁺ → H + HCO | 1.60e-7 | -0.70 | 0 | Wakelam et al. 2012 | — |
| 529 | e⁻ + H₂CO⁺ → H + H + CO | 2.50e-7 | -0.70 | 0 | Wakelam et al. 2012 | — |
| 530 | e⁻ + H₂CO⁺ → H₂CO + γ | 1.10e-10 | -0.70 | 0 | Prasad & Huntress 1980 | — |
| 531 | e⁻ + H₂COH⁺ → H + H₂ + CO | 2.10e-7 | -0.78 | 0 | Hamberg et al. 2007 | — |
| 532 | e⁻ + H₂COH⁺ → H + H + HCO | 2.17e-7 | -0.78 | 0 | Hamberg et al. 2007 | — |
| 533 | e⁻ + H₂COH⁺ → H + H₂CO | 2.17e-7 | -0.78 | 0 | Hamberg et al. 2007 | — |
| 534 | e⁻ + O₂⁺ → O + O | 1.95e-7 | -0.70 | 0 | Alge et al. 1983 | — |
| 535 | e⁻ + O₂H⁺ → H + O₂ | 3.00e-7 | -0.50 | 0 | Prasad & Huntress 1980 | — |
| 536 | e⁻ + HOCO⁺ → H + CO₂ | 6.00e-8 | -0.64 | 0 | Geppert et al. 2004 | — |
| 537 | e⁻ + HOCO⁺ → OH + CO | 3.20e-7 | -0.64 | 0 | Geppert et al. 2004 | — |
| 538 | H₂ + C → CH₂ + γ | 1.00e-17 | 0 | 0 | Prasad & Huntress 1980 | — |
| 539 | CH₃ + OH → CH₄ + O | 3.27e-14 | 2.20 | 2240 | Mallard et al. 1994 | — |
| 540 | H⁺ + H₂CO → H + H₂ + CO⁺ | 1.06e-9 | -0.5 | 0 | Sen et al. 1992 | thermal forward threshold of 3801.69 K and detailed-balance reverse (§4.2.3) |
| 541 | He⁺ + C → He + C⁺ | 6.30e-15 | 0.75 | 0 | Smith & Španel 1993 | — |
| 542 | He⁺ + H₂CO → He + H₂CO⁺ | 9.69e-10 | -0.5 | 0 | Sen et al. 1992 | — |
| 543 | He⁺ + H₂CO → He + CH₂⁺ + O | 1.71e-9 | -0.5 | 0 | Sen et al. 1992 | — |
| 602 | H + H₂O₂ → OH + H₂O | 1.70e-11 | 0 | 1800 | Mallard et al. 1994 | — |
| 603 | C + CH₂ → CH + CH | 2.69e-12 | 0 | 23550 | Mallard et al. 1994 | — |
| 604 | CH + O₂ → OH + CO | $`7.60\times10^{-12} T_{300}^{-0.48}`$ for $`10 < T < 300`$ K, $`7.60\times10^{-12}`$ for $`T \ge 300`$ K, the 10 K value below 10 K | — | — | Bocherel et al. 1996 | — |
| 606 | CH₂ + O₂ → H + H + CO₂ | 3.65e-11 | -3.3 | 1443 | Mallard et al. 1994 | — |
| 607 | CH₂ + O₂ → H₂ + CO₂ | 2.92e-11 | -3.3 | 1443 | Mallard et al. 1994 | — |
| 608 | CH₂ + O₂ → CO + H₂O | 2.48e-10 | -3.3 | 1443 | Mallard et al. 1994 | — |
| 610 | CH₃ + O → H + H₂ + CO | 3.60e-11 | 0 | 202 | Fockenberg & Preses 2002 | — |
| 611 | CH₃ + OH → H₂ + H₂CO | 1.70e-12 | 0 | 0 | Mallard et al. 1994 | — |
| 612 | CH₃ + O₂ → H₂O + HCO | 1.66e-12 | 0 | 0 | Mallard et al. 1994 | — |
| 614 | C₂ + O₂ → CO + CO | 1.50e-11 | 0 | 4300 | Mallard et al. 1994 | — |
| 615 | HCO + HCO → H₂ + CO + CO | 3.63e-11 | 0 | 0 | Mallard et al. 1994 | — |
| 617 | O + OH → H + O₂ | 3.69e-11 | -0.27 | 12.9 | Wakelam et al. 2012 | — |
| 621 | H₃⁺ + O → H + H₂O⁺ | $`3.42\times10^{-10} T_{300}^{-0.16} e^{-1.4/T}`$ for $`T \le 400`$ K, the 400 K value above | — | — | Bettens et al. 1999 | — |
| 632 | e⁻ + CH₂⁺ → H + H + C | 4.03e-7 | -0.6 | 0 | Larson et al. 1998 | — |
| 633 | e⁻ + CH₅⁺ → H + H + CH₃ | 1.96e-7 | -0.52 | 0 | Semaniak et al. 1998 | — |
| 634 | e⁻ + CH₅⁺ → H + H₂ + CH₂ | 4.76e-8 | -0.52 | 0 | Semaniak et al. 1998 | — |
| 635 | e⁻ + CH₅⁺ → H₂ + H₂ + CH | 8.40e-9 | -0.52 | 0 | Semaniak et al. 1998 | — |
| 636 | e⁻ + H₂O⁺ → H + H + O | 3.05e-7 | -0.5 | 0 | Rosén et al. 2000 | — |
| 637 | e⁻ + H₃O⁺ → H + H₂ + O | 5.60e-9 | -0.5 | 0 | Jensen et al. 2000 | — |
| 638 | e⁻ + H₃O⁺ → H₂ + OH | 5.37e-8 | -0.5 | 0 | Novotný et al. 2010 | — |
| 640 | e⁻ + HOCO⁺ → H + O + CO | 8.10e-7 | -0.64 | 0 | Geppert et al. 2004 | — |
| 642 | H + OH → H₂O + γ | 5.26e-18 | -5.22 | 90 | Field et al. 1980 | 20–300 K; an estimate, not a measurement; KIDA is up to 110 times lower (§4.2.4); not clamped outside |
| 643 | H₂ + CH → CH₃ + γ | 1.13e-17 | -1.372 | 16.16 | Brownsword et al. 1997 | fit made here (§4.2.4); held below 10 K (§4.2.3) |
| 644 | C + C⁺ → C₂⁺ + γ | 4.01e-18 | 0.17 | 101.5 | Andreazza & Singh 1997 | — |
| 645 | C + O⁺ → CO⁺ + γ | $`5.0\times10^{-10} T_{300}^{-3.70} e^{-800/T}`$ for $`T > 2000`$ K, the 2000 K value below | — | — | Petuchowski et al. 1989 | — |
| 701 | e⁻ + K⁺ → K + γ | $`3.0\times10^{-11} T^{-1/2}`$ | — | — | Desch & Turner 2015 | §4.2.4 |
| 702 | H₂ + K → H₂ + e⁻ + K⁺ | $`9.9\times10^{-9} T^{1/2} e^{-I_\mathrm{K}/k_\mathrm{B}T}`$ | — | — | Ashton & Hayhurst 1973 | — |
| 703 | e⁻ + Na⁺ → Na + γ | 2.76e-12 | -0.68 | 0 | McElroy et al. 2013 | — |
| 704 | H⁺ + Na → H + Na⁺ | 1.20e-9 | 0 | 0 | Wakelam et al. 2012 | §4.2.4 |
| 705 | H⁻ + Na⁺ → H + Na | 7.51e-8 | -0.50 | 0 | Harada & Herbst 2008 | — |
| 706 | H₃⁺ + Na → H + H₂ + Na⁺ | 2.1e-9 | 0 | 0 | Loch et al. 1989 | — |
| 707 | C⁺ + Na → C + Na⁺ | 1.1e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 708 | CH⁺ + Na → CH + Na⁺ | 3.5e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 709 | CH₃⁺ + Na → CH₃ + Na⁺ | 3.4e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 710 | O₂⁺ + Na → O₂ + Na⁺ | 7.1e-10 | 0 | 0 | Farragher et al. 1969 | — |
| 711 | H₂O⁺ + Na → H₂O + Na⁺ | 6.2e-9 | 0 | 0 | Loch et al. 1989 | — |
| 712 | H₃O⁺ + Na → H + H₂O + Na⁺ | 3.1e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 713 | HCO⁺ + Na → HCO + Na⁺ | 2.6e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 714 | H₂CO⁺ + Na → H₂CO + Na⁺ | 2.6e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 715 | H₂COH⁺ + Na → H + H₂CO + Na⁺ | 2.6e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 716 | Na + Mg⁺ → Na⁺ + Mg | 1.0e-11 | 0 | 0 | Prasad & Huntress 1980 | — |
| 717 | H₂ + Na → H₂ + e⁻ + Na⁺ | $`9.9\times10^{-9} T^{1/2} e^{-I_\mathrm{Na}/k_\mathrm{B}T}`$ | — | — | Ashton & Hayhurst 1973 | — |
| 718 | e⁻ + Mg⁺ → Mg + γ | 2.78e-12 | -0.68 | 0 | McElroy et al. 2013 | — |
| 719 | H⁺ + Mg → H + Mg⁺ | 1.1e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 720 | H⁻ + Mg⁺ → H + Mg | 7.51e-8 | -0.50 | 0 | Harada & Herbst 2008 | — |
| 721 | H₃⁺ + Mg → H + H₂ + Mg⁺ | 1.0e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 722 | C⁺ + Mg → C + Mg⁺ | 1.1e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 723 | CH⁺ + Mg → CH + Mg⁺ | 3.6e-10 | 0 | 0 | Prasad & Huntress 1980 | — |
| 724 | CH₃⁺ + Mg → CH₃ + Mg⁺ | 3.5e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 725 | CH₅⁺ + Mg → H + CH₄ + Mg⁺ | 1.4e-9 | 0 | 0 | McElroy et al. 2013 | — |
| 726 | O₂⁺ + Mg → O₂ + Mg⁺ | 1.2e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 727 | H₂O⁺ + Mg → H₂O + Mg⁺ | 2.2e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 729 | HCO⁺ + Mg → HCO + Mg⁺ | 2.9e-9 | 0 | 0 | Prasad & Huntress 1980 | — |
| 730 | H₂CO⁺ + Mg → H₂CO + Mg⁺ | 2.9e-9 | 0 | 0 | Prasad & Huntress 1980 | — |

Table 4.4: cosmic-ray rows of `Nakauchi2021` (§4.1.3). "direct" rows have
$`k = \alpha\,\zeta_\mathrm{CR}/\zeta_0`$ with α [s⁻¹] in the fourth column; "photon" rows have $`k = 1.3\times10^{-17}\,(\zeta_\mathrm{CR}/\zeta_0)\, g/(1 - \omega)`$ s⁻¹ with the efficiency $`g`$ in the fourth column, and row 668 an extra factor $`T_{300}^{1.17}`$.

| Row | Reaction | Form | α [s⁻¹] or $`g`$ | Source |
|---:|---|---|---:|---|
| 544 | H + CR → e⁻ + H⁺ | direct | 5.98e-18 | McElroy et al. 2013 |
| 545 | He + CR → e⁻ + He⁺ | direct | 6.50e-18 | McElroy et al. 2013 |
| 546 | C + CR → e⁻ + C⁺ | direct | 2.30e-17 | McElroy et al. 2013 |
| 547 | O + CR → e⁻ + O⁺ | direct | 3.40e-17 | McElroy et al. 2013 |
| 548 | H₂ + CR → H + e⁻ + H⁺ | direct | 2.86e-19 | McElroy et al. 2013 |
| 549 | H₂ + CR → e⁻ + H₂⁺ | direct | 1.20e-17 | McElroy et al. 2013 |
| 550 | H₂ + CR → H + H | direct | 1.30e-18 | McElroy et al. 2013 |
| 551 | H₂ + CR → H⁺ + H⁻ | direct | 3.90e-21 | McElroy et al. 2013 |
| 552 | CO + CR → e⁻ + CO⁺ | direct | 3.90e-17 | McElroy et al. 2013 |
| 656 | C + CR photon → e⁻ + C⁺ | photon | 255.0 | Gredel et al. 1987 |
| 657 | CH + CR photon → H + C | photon | 365.0 | Gredel et al. 1989 |
| 658 | CH⁺ + CR photon → H + C⁺ | photon | 88.0 | Gredel et al. 1989 |
| 659 | CH₂ + CR photon → e⁻ + CH₂⁺ | photon | 250.0 | McElroy et al. 2013 |
| 660 | CH₂ + CR photon → H + CH | photon | 250.0 | McElroy et al. 2013 |
| 661 | CH₃ + CR photon → e⁻ + CH₃⁺ | photon | 250.0 | McElroy et al. 2013 |
| 662 | CH₃ + CR photon → H + CH₂ | photon | 250.0 | McElroy et al. 2013 |
| 663 | CH₃ + CR photon → H₂ + CH | photon | 250.0 | McElroy et al. 2013 |
| 664 | CH₄ + CR photon → H₂ + CH₂ | photon | 1169.5 | Gredel et al. 1989 |
| 665 | OH + CR photon → H + O | photon | 254.5 | Gredel et al. 1989 |
| 666 | H₂O + CR photon → H + OH | photon | 485.5 | Gredel et al. 1989 |
| 667 | C₂ + CR photon → C + C | photon | 119.5 | Gredel et al. 1989 |
| 668 | CO + CR photon → C + O | photon, × $`T_{300}^{1.17}`$ | 105.0 | Gredel et al. 1987 |
| 669 | HCO + CR photon → H + CO | photon | 210.5 | Gredel et al. 1989 |
| 670 | HCO + CR photon → e⁻ + HCO⁺ | photon | 584.5 | Gredel et al. 1989 |
| 671 | H₂CO + CR photon → H₂ + CO | photon | 1329.5 | Gredel et al. 1989 |
| 672 | O₂ + CR photon → O + O | photon | 375.5 | Gredel et al. 1989 |
| 673 | O₂ + CR photon → e⁻ + O₂⁺ | photon | 58.5 | Gredel et al. 1989 |
| 674 | H₂O₂ + CR photon → OH + OH | photon | 750.0 | McElroy et al. 2013 |
| 675 | CO₂ + CR photon → O + CO | photon | 854.0 | Gredel et al. 1989 |
| 676 | H⁻ + CR photon → H + e⁻ | photon | 250.0 | McElroy et al. 2013 |
| 677 | H + CR photon → e⁻ + H⁺ | photon | 0.2 | McElroy et al. 2013 |
| 678 | He + CR photon → e⁻ + He⁺ | photon | 0.2 | McElroy et al. 2013 |
| 679 | O + CR photon → e⁻ + O⁺ | photon | 1.4 | McElroy et al. 2013 |
| 680 | O₂H + CR photon → H + O₂ | photon | 375.0 | McElroy et al. 2013 |
| 681 | Na + CR photon → e⁻ + Na⁺ | photon | 8.5 | Rawlings 1992 (priv. comm.) |
| 682 | Mg + CR photon → e⁻ + Mg⁺ | photon | 66.5 | Rawlings 1992 (priv. comm.) |

### 4.2.9 Minimal network

`Nakauchi2021_Minimal` carries the reduced networks of N21 (§3.3, Table 1):
the network without ionization sources (Table 1 rows without a mark and with
†, among 28 species) and the network with them (rows without a mark and with
\*, among 38 species), in one model. Its 44 species
(`models/metal_grain/minimal.h`) are the 38 species, CH and CH₂, and four dust
reservoirs of the full model (C, O and Mg locked in the dust and the
grain-volume tracer). It has no Na and K.

Each row of the minimal network is a row of the full network with the same reactants,
products, mass factor, ΔE and rate coefficient, so the sources of Tables
4.2–4.4 and of Chapter 5 apply row by row; a "network row" below is a row of
the full network. The minimal network has 68 standard rows (with
detailed-balance reverse), 8 cosmic-ray rows and 27 grain-charging rows, 103
in all, 10 freeze-out rows of the grain-surface table and 23 Saha rows
(Chapter 8, §8.2.5). Table 4.5 gives the reaction of N21, Table 1, of each row.
The minimal network differs from N21, Table 1, in two ways:

- it leaves out R64 (CH + O → H + CO, row 195) and R65
  (CH + O → HCO⁺ + e⁻, row 196), both marked † there;
- it adds rows 17, 44, 54 and 233 ("—" in Table 4.5).

In the other rows:

- R6 and R11 (H + H and H + D on grains) are rows 23 and 144 with the closed
  forms of N21 (eqs. B23 and B28) and the rates of Chapter 5, §5.1.2.
- The grain-charging block has no detailed balance, so the reversible
  reactions R67–R69 (electron attachment to grains) have the
  thermionic-emission rows 983–985 as their reverse (Chapter 5).
- R91–R95 (freeze-out of O, C, OH, CO and H₂O) are the adsorption rows 7, 17,
  9, 10 and 12 and the thermal-desorption rows 28, 38, 30, 31 and 33 of the
  grain-surface table (Chapter 5, Table 5.1).

Table 4.5: rows of `Nakauchi2021_Minimal` and the reactions of N21, Table 1.
"Minimal" is the row number in the table of the minimal network (1–103 gas
phase, then 1–10 freeze-out); "Network row" is the row of `Nakauchi2021` (Tables
4.2–4.4; Chapter 5, Table 5.2), or of its grain-surface table for the
freeze-out rows (Chapter 5, Table 5.1). "(reverse)" marks a row that carries
the reverse direction of the Table 1 reaction; "—" marks a row that is not
in Table 1.

| Minimal | Block | Network row | N21 | Reaction |
|---:|---|---:|---|---|
| 1 | standard | 2 | R1 | e⁻ + H⁺ → H + γ |
| 2 | standard | 4 | R47 | e⁻ + He⁺ → He + γ |
| 3 | standard | 7 | R2 | H + e⁻ → H⁻ + γ |
| 4 | standard | 8 | R3 | H + H⁻ → H₂ + e⁻ |
| 5 | standard | 9 | R37 | H + H⁺ → H₂⁺ + γ |
| 6 | standard | 10 | R38 | H + H₂⁺ → H₂ + H⁺ |
| 7 | standard | 17 | — | e⁻ + H₂⁺ → H + H |
| 8 | standard | 19 | R4 | H + H + H → H + H₂ |
| 9 | standard | 21 | R5 | H₂ + H₂ → H + H + H₂ |
| 10 | standard | 23 | R6 | H + H → H₂ |
| 11 | standard | 24 | R48 | H₂ + He⁺ → H + H⁺ + He |
| 12 | standard | 26 | R39 | H₂ + H₂⁺ → H + H₃⁺ |
| 13 | standard | 28 | R49 | H + He⁺ → H⁺ + He |
| 14 | standard | 30 | R50 | H₂ + He⁺ → H₂⁺ + He |
| 15 | standard | 34 | R40 | e⁻ + H₃⁺ → H + H₂ |
| 16 | standard | 35 | R41 | e⁻ + H₃⁺ → H + H + H |
| 17 | standard | 44 | — | H + H₂⁺ → H₃⁺ + γ |
| 18 | standard | 50 | R7 | H + HD → H + H + D |
| 19 | standard | 52 | R8 | H⁺ + D → H + D⁺ |
| 20 | standard | 55 | R9 | H₂ + D → H + HD |
| 21 | standard | 57 | R10 | H₂ + D⁺ → H⁺ + HD |
| 22 | standard | 101 | R60 | H + CH → H₂ + C |
| 23 | standard | 103 | R61 | H + CH₂ → H₂ + CH |
| 24 | standard | 106 | R12 | H + OH → H₂ + O |
| 25 | standard | 137 | R13 | H₂ + OH → H + H₂O |
| 26 | standard | 144 | R11 | H + D → HD |
| 27 | standard | 184 | R59 | H + HCO → H₂ + CO |
| 28 | standard | 185 | R62 | H + C → CH + γ |
| 29 | standard | 189 | R14 | C + OH → H + CO |
| 30 | standard | 191 | R54 | C + O₂ → O + CO |
| 31 | standard | 193 | R15 | H + O → OH + γ |
| 32 | standard | 54 | — | H + D → HD + γ |
| 33 | standard | 214 | R17 | H⁺ + OH → H + OH⁺ |
| 34 | standard | 215 | R18 | H⁺ + H₂O → H + H₂O⁺ |
| 35 | standard | 233 | — | H₂⁺ + O → H + OH⁺ |
| 36 | standard | 256 | R42 | H₃⁺ + O → H₂ + OH⁺ |
| 37 | standard | 261 | R43 | H₃⁺ + OH → H₂ + H₂O⁺ |
| 38 | standard | 262 | R44 | H₃⁺ + H₂O → H₂ + H₃O⁺ |
| 39 | standard | 263 | R45 | H₃⁺ + CO → H₂ + HCO⁺ |
| 40 | standard | 279 | R51 | He⁺ + H₂O → H + He + OH⁺ |
| 41 | standard | 283 | R52 | He⁺ + CO → He + C⁺ + O |
| 42 | standard | 346 | R19 | H + O⁺ → H⁺ + O |
| 43 | standard | 348 | R20 | H₂ + O⁺ → H + OH⁺ |
| 44 | standard | 377 | R21 | H₂ + OH⁺ → H + H₂O⁺ |
| 45 | standard | 410 | R22 | H₂ + H₂O⁺ → H + H₃O⁺ |
| 46 | standard | 426 | R66 | C + H₃O⁺ → H₂ + HCO⁺ |
| 47 | standard | 464 | R23 | H₂O + HCO⁺ → CO + H₃O⁺ |
| 48 | standard | 507 | R53 | e⁻ + C⁺ → C + γ |
| 49 | standard | 518 | R24 | e⁻ + OH⁺ → H + O |
| 50 | standard | 521 | R25 | e⁻ + H₂O⁺ → H + OH |
| 51 | standard | 522 | R26 | e⁻ + H₂O⁺ → H₂ + O |
| 52 | standard | 523 | R28 | e⁻ + H₃O⁺ → H + H₂O |
| 53 | standard | 524 | R30 | e⁻ + H₃O⁺ → H + H + OH |
| 54 | standard | 527 | R31 | e⁻ + HCO⁺ → H + CO |
| 55 | standard | 538 | R63 | H₂ + C → CH₂ + γ |
| 56 | standard | 617 | R55 | O + OH → H + O₂ |
| 57 | standard | 621 | R46 | H₃⁺ + O → H + H₂O⁺ |
| 58 | standard | 636 | R27 | e⁻ + H₂O⁺ → H + H + O |
| 59 | standard | 638 | R29 | e⁻ + H₃O⁺ → H₂ + OH |
| 60 | standard | 642 | R16 | H + OH → H₂O + γ |
| 61 | standard | 718 | R32 | e⁻ + Mg⁺ → Mg + γ |
| 62 | standard | 719 | R33 | H⁺ + Mg → H + Mg⁺ |
| 63 | standard | 721 | R56 | H₃⁺ + Mg → H + H₂ + Mg⁺ |
| 64 | standard | 722 | R57 | C⁺ + Mg → C + Mg⁺ |
| 65 | standard | 729 | R58 | HCO⁺ + Mg → HCO + Mg⁺ |
| 66 | standard | 801 | R34 | e⁻ + Li⁺ → Li + γ |
| 67 | standard | 806 | R35 | H⁺ + Li → H + Li⁺ + γ |
| 68 | standard | 830 | R36 | H₂ + Li → H₂ + e⁻ + Li⁺ |
| 69 | cosmic ray | 544 | CR1 | H + CR → e⁻ + H⁺ |
| 70 | cosmic ray | 545 | CR2 | He + CR → e⁻ + He⁺ |
| 71 | cosmic ray | 548 | CR3 | H₂ + CR → H + e⁻ + H⁺ |
| 72 | cosmic ray | 549 | CR4 | H₂ + CR → e⁻ + H₂⁺ |
| 73 | cosmic ray | 656 | CR7 | C + CR photon → e⁻ + C⁺ |
| 74 | cosmic ray | 672 | CR8 | O₂ + CR photon → O + O |
| 75 | cosmic ray | 677 | CR5 | H + CR photon → e⁻ + H⁺ |
| 76 | cosmic ray | 678 | CR6 | He + CR photon → e⁻ + He⁺ |
| 77 | grain charge | 841 | R70 | H⁺ + Gr → H + Gr⁺ |
| 78 | grain charge | 843 | R71 | H₃⁺ + Gr → H + H₂ + Gr⁺ |
| 79 | grain charge | 848 | R72 | C⁺ + Gr → C + Gr⁺ |
| 80 | grain charge | 862 | R73 | H₃O⁺ + Gr → H₂ + OH + Gr⁺ |
| 81 | grain charge | 866 | R74 | Li⁺ + Gr → Li + Gr⁺ |
| 82 | grain charge | 870 | R75 | Mg⁺ + Gr → Mg + Gr⁺ |
| 83 | grain charge | 873 | R67 | e⁻ + Gr → Gr⁻ |
| 84 | grain charge | 907 | R68 | e⁻ + Gr⁺ → Gr |
| 85 | grain charge | 915 | R76 | H⁺ + Gr⁻ → H + Gr |
| 86 | grain charge | 917 | R77 | H₃⁺ + Gr⁻ → H + H₂ + Gr |
| 87 | grain charge | 918 | R78 | He⁺ + Gr⁻ → He + Gr |
| 88 | grain charge | 922 | R79 | C⁺ + Gr⁻ → C + Gr |
| 89 | grain charge | 936 | R80 | H₃O⁺ + Gr⁻ → H₂ + OH + Gr |
| 90 | grain charge | 940 | R81 | Li⁺ + Gr⁻ → Li + Gr |
| 91 | grain charge | 944 | R82 | Mg⁺ + Gr⁻ → Mg + Gr |
| 92 | grain charge | 947 | R69 | e⁻ + Gr⁻ → Gr²⁻ |
| 93 | grain charge | 951 | R83 | H⁺ + Gr²⁻ → H + Gr⁻ |
| 94 | grain charge | 953 | R84 | H₃⁺ + Gr²⁻ → H + H₂ + Gr⁻ |
| 95 | grain charge | 958 | R85 | C⁺ + Gr²⁻ → C + Gr⁻ |
| 96 | grain charge | 972 | R86 | H₃O⁺ + Gr²⁻ → H₂ + OH + Gr⁻ |
| 97 | grain charge | 976 | R87 | Li⁺ + Gr²⁻ → Li + Gr⁻ |
| 98 | grain charge | 980 | R88 | Mg⁺ + Gr²⁻ → Mg + Gr⁻ |
| 99 | grain charge | 983 | R69 (reverse) | Gr²⁻ → e⁻ + Gr⁻ |
| 100 | grain charge | 984 | R67 (reverse) | Gr⁻ → e⁻ + Gr |
| 101 | grain charge | 985 | R68 (reverse) | Gr → e⁻ + Gr⁺ |
| 102 | grain charge | 987 | R89 | Gr⁺ + Gr⁻ → Gr + Gr |
| 103 | grain charge | 988 | R90 | Gr⁺ + Gr²⁻ → Gr + Gr⁻ |
| 1 | freeze-out | 7 | R91 | O → O(p) |
| 2 | freeze-out | 9 | R93 | OH → OH(p) |
| 3 | freeze-out | 10 | R94 | CO → CO(p) |
| 4 | freeze-out | 12 | R95 | H₂O → H₂O(p) |
| 5 | freeze-out | 17 | R92 | C → C(p) |
| 6 | freeze-out | 28 | R91 (reverse) | O(p) → O |
| 7 | freeze-out | 30 | R93 (reverse) | OH(p) → OH |
| 8 | freeze-out | 31 | R94 (reverse) | CO(p) → CO |
| 9 | freeze-out | 33 | R95 (reverse) | H₂O(p) → H₂O |
| 10 | freeze-out | 38 | R92 (reverse) | C(p) → C |

---

## References

Adams & Smith (1976, 1977, 1984); Adams et al. (1978, 1980); Alge et al.
(1983); Andreazza & Singh (1997); Anicich (1993); Anicich et al. (1975, 1976,
1977); Ashton & Hayhurst (1973); Barlow (1984); Baulch et al. (1992, 2005);
Bettens et al. (1999); Bocherel et al. (1996); Bovino et al. (2011, B11);
Brownsword et al. (1997); Chase (1998); Coppola et al. (2011a); Croft et al.
(1999); Dalgarno et al. (1990); Dean & Kistiakowsky (1971); Desch & Turner
(2015); Fahey et al. (1981); Farragher et al. (1969); Federer et al. (1984);
Fehsenfeld (1976); Fehsenfeld & Ferguson (1972); Ferland et al. (1992); Field
et al. (1980); Fockenberg & Preses (2002); Forrey (2013); Frost et al. (1993);
Geppert et al. (2004); Glover (2015a); Glover & Abel (2008, GA08); Glover &
Savin (2009, GS09); Gredel et al. (1987, 1989); Hamberg et al. (2007); Harada
& Herbst (2008); Herbst & Leung (1986); Huntress
(1975); Huntress & Pinizzotto (1973); Huntress et al. (1980); Janev et al.
(1987); Jensen et al. (2000); Jones et al. (1981); Karpas & Huntress (1978);
Karpas et al. (1979); Kim & Huntress (1975); Klippenstein et al. (2009);
Kreckel et al. (2010); Larson et al. (1998); Latif et al. (2015); Lenzuni et
al. (1991); Lepp et al. (2002); Lindinger et al. (1975); Loch et al. (1989);
MacGregor & Berry (1973); Mallard et al. (1994); Martinez et al. (2008, 2010);
Mauclaire et al. (1978); McAllister & Pitman (1976); McElroy et al. (2013);
McEwan et al. (1999); Mitchell (1984, 1990); Mizusawa et al. (2005); Nahar
(1999); Nahar & Pradhan (1997); Nakauchi et al. (2019, N19, 2021, N21);
Novotný et al. (2010); Payzant et al. (1975); Petuchowski et al. (1989);
Plasil et al. (2011); Prasad & Huntress (1980); Rakshit (1982); Rakshit &
Warneck (1980); Rawlings (1992); Rawlings et al. (2024); Rosén et al. (2000);
Scott et al. (1997); Semaniak et al. (1998); Sen et al. (1992); Singh et al. (1999); Smith (1993); Smith & Adams
(1978); Smith et al. (1992, 2004); Stancil et al. (1996, 1998, 1999); Tanner
et al. (1979); Verner & Ferland (1996); Viggiano et al. (1980); Wakelam et al.
(2012, 2024); Woodall et al. (2007). Full entries are in
[references.md](references.md).
