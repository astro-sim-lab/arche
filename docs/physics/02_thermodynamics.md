[← 1. Collapse dynamics](01_collapse_dynamics.md) · [Contents](README.md) · [3. Primordial network →](03_primordial_network.md)

# 2. Thermodynamics

ARCHE uses an ideal-gas equation of state built from the free particles of
hydrogen and helium. Its adiabatic exponent $`\gamma_\mathrm{ad}`$ runs from
5/3 for atomic gas down to 1.311 for fully molecular gas at high
temperature. The equation of state relates the specific internal energy ε,
the temperature $`T`$, the pressure $`P`$ and the mean molecular weight μ. Its
internal energy is the integral over $`T`$ of the heat capacity, which
includes the rotational and vibrational energy of H₂. The internal
partition functions of the 23 gas-phase species of the primordial models and
the 63 of `Nakauchi2021` enter the equilibrium constants of detailed balance
(Chapter 3, §3.1.2) and of the Saha regime (Chapter 8, §8.1.1). They follow
Nakauchi, Omukai & Susa (2019, hereafter N19, §2; 2021, hereafter N21,
Appendix A). The form of the equation of
state follows Omukai (2000, hereafter O00, §2.1).

The source code is in `thermo/{eos.h,h2_thermodynamics.h}`, `thermo/eos.cc`,
`kinetics/partition_function.h`,
`models/primordial/partition_function_prim.h`,
`models/metal_grain/partition_function_metal.h`, and the tables of the group
`partition_functions` in `data/{primordial,metal_grain}.h5`.

Notation local to this chapter: $`\mathcal{N}`$ and $`\mathcal{N}'`$ are
particle sums per H nucleus (§2.1.1); $`c_\mathrm{H_2}`$ is the heat
capacity at constant volume of one H₂ molecule in units of $`k_\mathrm{B}`$;
$`e_\mathrm{H_2}`$ [K] is the internal energy of one H₂ molecule divided by
$`k_\mathrm{B}`$;
$`z(X)`$ is the internal partition function of species $`X`$;
$`\theta_\mathrm{rot}`$ and $`\theta_\mathrm{vib}`$ [K] are the rotational and
vibrational temperatures of H₂; $`A`$, $`B`$, $`C`$ [Hz] are rotational
constants; $`\theta \equiv 5040\ \mathrm{K}/T`$. Databases: CDS (Centre de
Données astronomiques de Strasbourg), CDMS (Cologne Database for Molecular
Spectroscopy), CCCBDB (NIST Computational Chemistry Comparison and Benchmark
Database), HITRAN and ExoMol.

---

## 2.1 Governing equations

### 2.1.1 Particle sums and mean molecular weight

The equation of state counts the free particles of hydrogen and helium:

```math
\mathcal{N} = y_\mathrm{H} + y_\mathrm{H_2} + y_\mathrm{e} + y_\mathrm{H^+}
  + y_\mathrm{He} + y_\mathrm{He^+} + y_\mathrm{He^{2+}},
\qquad
\mathcal{N}' = \mathcal{N} - y_\mathrm{H_2},
\qquad
\mu = \frac{m_\mathrm{H}/m_\mathrm{p}}{\mathcal{N}} = \frac{1 + 4y_\mathrm{He}}{\mathcal{N}} \ (\text{default}) .
```

$`y_\mathrm{He}`$ in the numerator of μ is the reference He/H ratio 8.33 × 10⁻² (Chapter 3);
the other $`y`$ are the abundances of the species. The two minimal models have
no He²⁺ and omit that term; they keep He⁺. D, Li, H⁻, D⁻, the molecular
ions, the metals and the dust do not enter $`\mathcal{N}`$ or the default mass
$`(1 + 4y_\mathrm{He})\,m_\mathrm{p}`$ per H nucleus (README, §4). In
primordial gas the largest omitted species is D, with $`y_\mathrm{D} = 2.58\times10^{-5}`$. In the metal
models the C and O nuclei are omitted as well ($`Z`$ times 2.7×10⁻⁴ and
4.9×10⁻⁴; Chapter 4), while $`y_\mathrm{e}`$ in $`\mathcal{N}`$ includes the
electrons released by the metal ions.

The mass per H nucleus $`m_\mathrm{H}`$ in the numerator of μ and in the
denominator of ε below is $`(1 + 4y_\mathrm{He})\,m_\mathrm{p}`$ with the
reference $`y_\mathrm{He} = 8.33\times10^{-2}`$ by default
(`ChemParams::mass_per_h = Constant`), whatever the cell's He/H.  With
`Composition` it is the cell's own

```math
m_\mathrm{H} = m_\mathrm{p} \sum_i A_i\, y_i ,
```

$`A_i`$ the nucleons of species $`i`$ (H 1, He 4, D 2, Li 7, C 12, O 16,
Na 23, Mg 24, K 39 per nucleus; the electron and the grain charge states 0), so
D, Li, the metals and the dust (C_s, O_s, Mg_s, Na_s, K_s) enter the mass.  It
is evaluated once per `chem_full_step` from the input $`y`$, which the reactions
conserve element by element.  At the reference composition it exceeds the
constant by $`2y_\mathrm{D}/1.3332 = 3.87\times10^{-5}`$ (primordial); with
He/H = 0.0789 it is 1.32 % below it.  $`\mathcal{N}`$ and $`\mathcal{N}'`$
are the same with either choice. With `Composition`, D, HD, Li, the molecular
ions and the gas-phase metals therefore enter the mass but not the particle
count, and μ is high by their particle share: $`y_\mathrm{D}/\mathcal{N}`$ =
2.4 × 10⁻⁵ in atomic and 4.4 × 10⁻⁵ in fully molecular primordial gas, and of
order 10⁻³ for the gas-phase metals at $`Z = Z_\odot`$. The default
leaves out both their mass and their particles.  The gas opacity table stays that of one fixed composition
(Chapter 6).  See docs/parameters.md (Mass per H nucleus).

### 2.1.2 Internal energy, pressure and adiabatic exponent

The code evaluates

```math
\varepsilon = \frac{k_\mathrm{B}\,\left(\tfrac{3}{2}\mathcal{N}'\, T + e_\mathrm{H_2}(T)\, y_\mathrm{H_2}\right)}{(1 + 4y_\mathrm{He})\,m_\mathrm{p}}
\quad [\mathrm{erg\ g^{-1}}],
\qquad
P = \frac{\rho k_\mathrm{B} T}{\mu m_\mathrm{p}} \quad [\mathrm{dyn\ cm^{-2}}],
```

```math
\gamma_\mathrm{ad} = 1 + \frac{\mathcal{N}}{\tfrac{3}{2}\mathcal{N}' + c_\mathrm{H_2}(T)\, y_\mathrm{H_2}} .
```

$`e_\mathrm{H_2}`$ and $`c_\mathrm{H_2} = de_\mathrm{H_2}/dT`$ are given in
§2.1.3. The expression for $`\gamma_\mathrm{ad}`$ is the ratio $`c_P/c_V`$ of an
ideal gas whose heat capacity at constant volume is
$`k_\mathrm{B}(\tfrac{3}{2}\mathcal{N}' + c_\mathrm{H_2} y_\mathrm{H_2})`$ per H
nucleus. ε is the integral of that heat capacity from $`T = 0`$, so
$`d\varepsilon/dT`$ at fixed composition is the heat capacity of
$`\gamma_\mathrm{ad}`$. With no cooling, no chemistry heat and a fixed
composition, the energy equation (Chapter 1, §1.1.3) then gives the adiabat
$`d\ln T/d\ln\rho = \gamma_\mathrm{ad} - 1`$. ε excludes
the chemical binding energy (O00; Chapter 6, §6.1.8).

O00 (eqs. 4–5), Omukai et al. (2005, hereafter O05, eqs. 2–3) and N19
(eqs. 7–8) write $`\varepsilon = k_\mathrm{B}T/[(\gamma_\mathrm{ad} - 1)\mu m_\mathrm{p}]`$,
the heat capacity times $`T`$, and do not state how they evaluate ε and
$`\gamma_\mathrm{ad}`$. That form equals the integral only where
$`c_\mathrm{H_2}`$ does not depend on $`T`$: in atomic gas and below about
50 K. Where H₂ is rotationally ($`T \approx 50`$–300 K) or vibrationally
($`T \gtrsim 1000`$ K) excited it is larger (Table 2.1), and its
$`d\varepsilon/dT`$ exceeds the heat capacity, by a factor 1.35 at 100 K and
1.20 at 2000 K in fully molecular gas: the adiabatic compression of fully
molecular gas from 20–2000 K by a factor 10³ in density then ends at 0.69–0.87
times the temperature of the adiabat. The code therefore uses the integral.
$`P = (\gamma_\mathrm{ad} - 1)\rho\varepsilon`$ holds only where that form
does.

Limits: atomic gas has $`\gamma_\mathrm{ad} = 5/3`$. Fully molecular gas
($`y_\mathrm{H_2} = 0.5`$, $`y_\mathrm{He} = 0.0833`$) has $`\gamma_\mathrm{ad} = 1.4241`$ at 500 K, where $`c_\mathrm{H_2} = 2.50`$, and tends to 1.311 as
$`c_\mathrm{H_2} \to 3.5`$ at high $`T`$.

### 2.1.3 Heat capacity and internal energy of H₂

```math
c_\mathrm{H_2}(T) = \frac{3}{2} + c_\mathrm{rot}(T) + c_\mathrm{vib}(T) .
```

The rotational part is the derivative of the mean rotational energy of
H₂ with a fixed ortho:para ratio of 3:1,

```math
\frac{E_\mathrm{rot}}{k_\mathrm{B}} = \frac{1}{4}\,\frac{\sum_{K\,\mathrm{even}} (2K+1)\,E_K\, e^{-E_K/T}}{\sum_{K\,\mathrm{even}} (2K+1)\, e^{-E_K/T}}
  + \frac{3}{4}\,\frac{\sum_{K\,\mathrm{odd}} (2K+1)\,E_K\, e^{-E_K/T}}{\sum_{K\,\mathrm{odd}} (2K+1)\, e^{-E_K/T}}
\quad [\mathrm{K}],
\qquad E_K = \theta_\mathrm{rot} K(K+1)\ [\mathrm{K}],
```

with $`\theta_\mathrm{rot} = 85.4`$ K and $`c_\mathrm{rot} = d(E_\mathrm{rot}/k_\mathrm{B})/dT`$,
taken as a central difference with relative step $`10^{-3}`$. The sums run to
$`K = 20`$ up to 1000 K, and above 1000 K to the smallest $`K \ge 20`$ with
$`\theta_\mathrm{rot} K(K+1)/T \ge 60`$. Above $`10^6`$ K the code uses the
rigid-rotor expansion $`c_\mathrm{rot} = 1 + (\theta_\mathrm{rot}/T)^2/45`$.
The vibrational part is the Einstein heat capacity

```math
c_\mathrm{vib} = \frac{x^2 e^x}{(e^x - 1)^2}, \qquad x = \frac{\theta_\mathrm{vib}}{T},
\qquad \theta_\mathrm{vib} = 6100\ \mathrm{K},
```

set to zero for $`x > 100`$. These are the expressions for a rigid rotor and
a harmonic oscillator.

The internal energy of one H₂ molecule is

```math
e_\mathrm{H_2}(T) = \tfrac{3}{2}T + \frac{E_\mathrm{rot}(T) - E_\mathrm{rot}(0)}{k_\mathrm{B}}
  + \frac{\theta_\mathrm{vib}}{e^{x} - 1}
\quad [\mathrm{K}],
\qquad \frac{E_\mathrm{rot}(0)}{k_\mathrm{B}} = \tfrac{3}{4}\cdot 2\theta_\mathrm{rot} = 128.1\ \mathrm{K},
```

so that $`de_\mathrm{H_2}/dT = c_\mathrm{H_2}`$ (to the $`10^{-7}`$ of the
central difference of $`c_\mathrm{rot}`$). Each spin species is measured from
its lowest level, para from $`K = 0`$ and ortho from $`K = 1`$: the model keeps
ortho:para = 3:1 and does not convert ortho into para, so the $`K = 1`$
energy of ortho is not available as heat, and $`e_\mathrm{H_2} \to 0`$ as
$`T \to 0`$. The code sums the ortho energies as $`E_K - 2\theta_\mathrm{rot}`$
over the same states as $`c_\mathrm{rot}`$, at $`T`$ itself. The vibrational
energy is measured from the ground state and set to zero for $`x > 100`$. Above
$`10^6`$ K the code uses the rigid-rotor expansion
$`E_\mathrm{rot}/k_\mathrm{B} = T - \theta_\mathrm{rot}/3 - \theta_\mathrm{rot}^2/(45T)`$.
$`e_\mathrm{H_2}`$ changes by at most $`1.4\times10^{-15}`$ relative at 1000 K
and $`10^6`$ K, where the state count and the form change.

Table 2.1: heat capacity $`c_\mathrm{H_2}`$ and internal energy
$`e_\mathrm{H_2}/T`$ of one H₂ molecule, adiabatic exponent
$`\gamma_\mathrm{ad}`$ and the ratio of ε to
$`k_\mathrm{B}T/[(\gamma_\mathrm{ad} - 1)\mu m_\mathrm{p}]`$ of fully molecular gas
($`y_\mathrm{H_2} = 0.5`$, $`y_\mathrm{He} = 0.0833`$) at temperature $`T`$.

| $`T`$ [K] | 30 | 100 | 200 | 500 | 1000 | 2000 | 5000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $`c_\mathrm{H_2}`$ | 1.500 | 1.709 | 2.269 | 2.501 | 2.584 | 2.985 | 3.385 |
| $`e_\mathrm{H_2}/T`$ | 1.500 | 1.540 | 1.782 | 2.186 | 2.357 | 2.573 | 2.980 |
| $`\gamma_\mathrm{ad}`$ | 1.667 | 1.595 | 1.463 | 1.424 | 1.412 | 1.361 | 1.321 |
| $`\varepsilon(\gamma_\mathrm{ad} - 1)\mu m_\mathrm{p}/(k_\mathrm{B}T)`$ | 1.000 | 0.914 | 0.807 | 0.886 | 0.920 | 0.873 | 0.889 |

### 2.1.4 Forms of the partition functions

The equilibrium constant of a reaction contains the ratio of the internal
partition functions $`z`$ of its reactants and products (N19, eq. 12; N21,
eq. 8; Chapter 3, §3.1.2). The code evaluates $`z(X)`$ in one of six forms.

1. **Constant.** The ground-state degeneracy (N19, §2, from Chase 1998).
2. **Atomic and diatomic tables** of Barklem & Collet (2016, hereafter
   BC16), from the CDS versions of their Tables 6 and 8. The code holds the
   32 values at 1–10⁴ K of BC16's 42-point grid and interpolates
   $`\log_{10} z`$ in $`\log_{10} T`$ with a cubic spline (§2.2.2).
3. **Numeric tables** from HITRAN (Gamache et al. 2017) or ExoMol
   (Tennyson & Yurchenko 2012), stored in `data/*.h5` and interpolated
   linearly in $`T`$. The code divides each table by the divisor of Tables 2.3
   and 2.4, which removes the nuclear-spin degeneracy. BC16 (§2) follow the
   same convention.
4. **Rigid rotors.** For a polyatomic molecule with rotational constants
   $`A`$, $`B`$, $`C`$ (N21, Appendix A, "e.g. Irwin 1988"),

   $`\displaystyle z = g\,\sqrt{\frac{\pi}{ABC}\left(\frac{k_\mathrm{B}T}{h}\right)^3} \quad\text{(asymmetric or symmetric top)}, \qquad z = \frac{k_\mathrm{B}T}{hB} \quad\text{(linear rotor)},`$

   where the factor $`g`$ is listed in Table 2.4.
5. **Polynomials in θ** above a switching temperature $`T_\mathrm{s}`$,
   of Irwin (1988, hereafter I88, Table I):
   $`\log_{10} z = \sum_{i \le 6} a_i (\log_{10}\theta)^i`$. I88 fitted
   them over 1000–6000 K (I88, §2). $`T_\mathrm{s}`$ is the temperature at
   which the polynomial equals the first form (Table 2.4), so $`z`$ is
   continuous there.
6. **Fits for H₂ and H₂O** (§2.1.5).

### 2.1.5 H, H₂ and H₂O

**H.** The code adds the excited levels $`n = 2`$–5 of the hydrogen atom above
1000 K,

```math
z(\mathrm{H}) = 2 + \sum_{n=2}^{5} 2n^2 \exp\!\left[-\frac{13.598\ \mathrm{eV}\,(1 - n^{-2})}{k_\mathrm{B}T}\right]
\quad (T > 1000\ \mathrm{K}),
\qquad z(\mathrm{H}) = 2 \quad (T \le 1000\ \mathrm{K}).
```

This form is that of Pagano et al. (2009). The excited levels add $`9.8\times10^{-5}`$ to
$`z`$ at $`10^4`$ K and 0.083 at $`2\times10^4`$ K. The sum over all bound
levels diverges, so it is truncated at $`n = 5`$. At 1000 K the excited levels
would add $`\exp(-1.18\times10^5\ \mathrm{K}/T) \approx 10^{-51}`$, so
$`z(\mathrm{H})`$ is continuous there.

**H₂.** The fits are those of Popovas & Jørgensen (2016, hereafter PJ16,
§6.3, Table 2, "Equilibrium" rows) for equilibrium
H₂, $`z = \sum_i a_i T^i`$, in three intervals (Table 2.2). PJ16 (§3.8, case 8)
weight the even and odd $`J`$ by 1/4 and 3/4. Their fit tends to 0.25 at low
$`T`$, the value that BC16 give for H₂ (Table 6 sample, 0.25 at $`10^{-5}`$ K).
This $`z(\mathrm{H_2})`$ is that of equilibrium H₂: all levels are measured
from $`J = 0`$, so the ortho:para ratio follows $`T`$. The internal energy of
the equation of state instead holds ortho:para at 3:1 (§2.1.3).

Table 2.2: fits for $`z(\mathrm{H_2})`$ in each interval of $`T`$ [K], with
the interval over which PJ16 fitted each one.

| $`T`$ [K] | PJ16 interval [K] | Fit |
|---|---|---|
| $`T \le 238.0`$ | 10–250 | low temperature |
| $`238.0 < T \le 1317.8`$ | 200–1100 | medium temperature |
| $`T > 1317.8`$ | 1000–20000 | high temperature |

The fits switch where neighbouring fits are equal, so $`z(\mathrm{H_2})`$ is
continuous (the jumps are below $`5\times10^{-6}`$). The medium-temperature
fit is used 218 K beyond its interval because the high-temperature fit is
3.3 % below the H₂ table of BC16 at 1000 K, while the medium-temperature fit
is within 0.44 % of it up to 1317.8 K. Below 10 K and above $`2\times10^4`$ K
the fits are held at their end values, 0.2441 and 637.7 (§2.2.2). At
$`10^4`$ K the fit gives 180.7, 7.3 % below BC16 (194.9).

**H₂O.** The polynomial of Vidler & Tennyson (2000),
$`\log_{10} z = \sum_{i \le 6} b_i (\log_{10} T)^i`$, floored at 0.25
(§2.2.3).

### 2.1.6 Species

Table 2.3: partition functions of the primordial species. "Constant" gives
the ground-state degeneracy; "/ n" divides the table by n. The same entries
apply to these species in the metal models.

| Species | Form | Source |
|---|---|---|
| H | $`n \le 5`$ sum above 1000 K (§2.1.5) | Pagano et al. 2009 |
| H₂ | PJ16 fits (§2.1.5) | PJ16 |
| e⁻, He⁺, D, Li²⁺ | constant 2 | Chase 1998 |
| H⁺, H⁻, He, He²⁺, D⁺, D⁻, Li⁺, Li⁻, Li³⁺ | constant 1 | Chase 1998 |
| H₂⁺, HeH⁺, Li | BC16 table | BC16 |
| LiH | BC16 table | BC16 |
| H₃⁺ | ExoMol table / 8, from the (1,1) level (§2.2.3) | ExoMol (MiZATeP) |
| HD | HITRAN table / 6 | HITRAN |
| HD⁺ | ExoMol table / 6 | ExoMol |
| LiH⁺ | ExoMol table / 2 | ExoMol |

LiH takes BC16, the source of the other diatomic molecules. The ExoMol LiH
table in `data/primordial.h5` is not used; divided by 2 it is 0.999 of BC16 up
to 300 K, 0.994 at 1000 K, 0.945 at 3000 K and 0.834 at 5000 K.

BC16 neglect the spin–orbit splitting (BC16, §2). For the ²Π ground states of
OH and CH, the BC16 values exceed a level sum with the splitting
(Hill–Van Vleck energies) by factors of 1.51 and 1.21 at 100 K, 1.25 and 1.07
at 300 K, and 1.09 and 1.03 at 1000 K.
For O₂⁺ the BC16 values agree with the level sum within 2 %.

Table 2.4: partition functions of the metal species of `Nakauchi2021`. For a
table the column "÷" gives the divisor; for a rigid rotor the column $`g`$
gives the factor. $`T_\mathrm{s}`$ [K] is the temperature above which the I88
polynomial replaces the first form, where the two are equal (the jumps are
below $`3\times10^{-5}`$). The sources of the first forms are those of N21
(Appendix A). Grain and ice species and the dust reservoirs
have $`z = 1`$.

| Species | Form | ÷ or $`g`$ | $`T_\mathrm{s}`$ [K] | Source |
|---|---|---|---:|---|
| C, C⁺, O, O⁺, K, Na, Mg, Mg⁺ | BC16 table | — | — | BC16 |
| K⁺, Na⁺ | constant 1 | — | — | BC16 |
| C₂, CH, CO, O₂, OH, C₂⁺, CH⁺, O₂⁺, OH⁺, CO⁺ | BC16 table | — | — | BC16 |
| CH₂ | asymmetric top (CDMS constants) | $`g`$ = 3/2 | 548.6 | rigid rotor (CDMS) |
| CH₃ | ExoMol table | ÷ 8 | 632.5 | ExoMol (AYYJ, Adam et al. 2019) |
| CH₄ | HITRAN table | ÷ 16 | 3187.4 | HITRAN |
| CO₂ | HITRAN table | ÷ 1 | 2188.1 | HITRAN |
| HO₂ (O₂H) | HITRAN table | ÷ 2 | — | HITRAN |
| H₂CO | HITRAN table | ÷ 4 | — | HITRAN |
| H₂O₂ | HITRAN table | ÷ 4 | — | HITRAN |
| H₂O | Vidler & Tennyson 2000, floored at 0.25 | — | — | Vidler & Tennyson 2000 |
| HCO | asymmetric top | $`g`$ = 2 | 480.6 | rigid rotor (CDMS) |
| HCO⁺ | linear rotor, $`B`$ = 44594.43 MHz | $`g`$ = 1 | 325.5 | rigid rotor (CDMS) |
| H₃O⁺ | symmetric top | $`g`$ = 1/3 | 539.1 | rigid rotor (CDMS) |
| H₂O⁺, HOCO⁺, H₂COH⁺ | asymmetric top | $`g`$ = 1 | — | rigid rotor (CDMS) |
| CH₂⁺, CH₄⁺, CH₃⁺, H₂CO⁺, O₂H⁺ | asymmetric or symmetric top | $`g`$ = 1, 1/2, 1/6, 1, 3 | — | rigid rotor (CCCBDB) |
| CH₅⁺ | asymmetric top | $`g`$ = 1 | — | rigid rotor (Thompson, Crittenden & Jordan 2005) |
| Li, LiH, LiH⁺, Li⁺, Li⁻, Li²⁺, Li³⁺ | as Table 2.3 | — | — | BC16; ExoMol for LiH⁺ |

---

## 2.2 Implementation

### 2.2.1 Temperature from the internal energy

Given ε and the composition, the code finds $`T`$ with
$`\varepsilon(T) = \varepsilon`$ (§2.1.2) by a secant iteration on
$`\ln\varepsilon(e^L) - \ln\varepsilon`$ in $`L = \ln T`$, started at $`T = e^3 \approx 20`$ K. It stops when a step changes $`L`$ by at most $`10^{-14}`$.
The iteration must stay $`10^{-3}`$ inside $`0 < L < \ln 10^{12}`$. Where it does
not, or does not converge, a bisection in $`\ln T`$ on $`[1, 10^{12}]`$ K decides,
first inside a narrow bracket around the secant estimate and otherwise over
the whole interval. ε below $`\varepsilon(1\ \mathrm{K})`$, above
$`\varepsilon(10^{12}\ \mathrm{K})`$, non-positive or infinite returns 1 K or
$`10^{12}`$ K. The chemistry step uses this inversion after its operator-split
photoprocesses, and the collapse applications after every step (Chapter 1,
§1.2.2). $`T \to \varepsilon \to T`$ round trips stay within
$`8.8\times10^{-15}`$ relative over $`[1, 10^{12}]`$ K for H₂ fractions 0–0.5.
The root finds and interpolations of the code are listed together in
[numerics, Chapter 6](../numerics/06_auxiliary_solvers.md).

### 2.2.2 Interpolation and ranges

Outside the range of its source, every form is held at its end value. The
equilibrium constants then stay finite and continuous, as they do with the
numeric tables; $`z`$ above the range is underestimated. This matters
where H₂ and H₂⁺ survive at high density above the ranges of their $`z`$.

- BC16 tables: a cubic spline of $`\log_{10} z`$ in $`\log_{10} T`$ through
  the 32 points from 1 K to 10⁴ K, with not-a-knot end conditions, as BC16
  recommend. Outside 1–10⁴ K, $`z`$ is held at its end value. The spline
  reproduces model partition functions (rigid rotor and harmonic oscillator
  for CO, OH and C₂; level sums for C and Na) sampled on the same grid within
  $`5.4\times10^{-4}`$, against $`2.5\times10^{-2}`$ for linear interpolation
  in $`T`$. Between equal neighbouring table values it departs from them by
  up to $`3.2\times10^{-5}`$ (CH⁺ at 2–3 K).
- Numeric tables: linear in $`T`$ and constant outside the tabulated range
  (2–6000 K for HD and H₂O₂, 1–9000 K for H₃⁺, 2–9000 K for HD⁺ and LiH⁺,
  1–2000 K for CH₃, 2–3500 K for CH₄, HO₂ and H₂CO, 2–5000 K for CO₂). No I88 polynomial replaces the
  tables of HD, H₃⁺, HD⁺, LiH⁺, HO₂, H₂CO and H₂O₂, so $`z`$ of these species
  stays at its value at the top of the table above it.
- PJ16 fits: held below 10 K and above $`2\times10^4`$ K; the fits switch at
  238.0 and 1317.8 K (§2.1.5).
- I88 polynomials: held at their 6000 K values above 6000 K. For CH₂, CH₃,
  HCO, HCO⁺ and H₃O⁺, $`T_\mathrm{s}`$ = 325.5–632.5 K lies below the fitted
  range (Table 2.4).

### 2.2.3 Energy zero and low-temperature values

- The reaction energies are measured from the lowest allowed level of each
  species, so its partition function must be measured from the same level.
- H₃⁺: the ExoMol (MiZATeP) states put the energy zero at $`J = 0`$, which no
  nuclear-spin state allows ($`g = 0`$). The table is re-referenced to the
  lowest allowed level $`(J, G) = (1, 1)`$ at 64.121 cm⁻¹ (92.26 K,
  $`g = 6`$): up to 1000 K it is the sum over the MiZATeP states on a 1 K
  grid, and above 1000 K the ExoMol partition function times
  $`\exp(92.26\ \mathrm{K}/T)`$ (jump $`6\times10^{-6}`$ at 1000 K). Divided by
  8, $`z \to 0.75`$ as $`T \to 0`$. `tools/python/build_pf_tables.py` rebuilds
  the tables of H₃⁺ and CH₃.
- CH₃: the ExoMol (AYYJ) states include the ground level $`N = 0`$
  ($`g = 8`$), so $`z \to 1`$ as $`T \to 0`$.
- Divided by the nuclear-spin multiplicity, $`z`$ tends to the nuclear-spin
  weight of the lowest allowed level, which can be below 1: 0.25 for H₂,
  0.3125 (5/16) for CH₄, 0.39 for H₂CO and 0.94 for H₂O₂ at 2 K.
- H₂O: $`z \ge 0.25`$, the value of the lowest (para) level. The polynomial
  falls below 0.25 under 8.2 K.

---

## References

Barklem & Collet (2016, BC16); Chase (1998);
Gamache et al. (2017); Irwin (1988, I88); Nakauchi et al. (2019, N19, 2021,
N21); Omukai (2000, O00); Omukai et al. (2005, O05); Pagano et al. (2009);
Popovas & Jørgensen (2016, PJ16); Tennyson & Yurchenko (2012); Thompson et al.
(2005); Vidler & Tennyson (2000). Full entries are in
[references.md](references.md).
