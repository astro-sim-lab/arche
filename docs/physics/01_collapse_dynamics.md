[Contents](README.md) · [2. Thermodynamics →](02_thermodynamics.md)

# 1. Collapse dynamics

The collapse applications follow the central core of a collapsing cloud with
a one-zone model (README, §3). This chapter gives the dynamics of that core:
the free-fall time, the effective collapse time $`t_\mathrm{eff}`$, the energy equation as the applications advance it, the CMB
temperature, the initial conditions and the conditions that end a run. The
model follows Nakauchi, Omukai & Susa (2019, hereafter N19; 2021, hereafter
N21, §2). The constant retardation factor is that of Hirano et al. (2014,
Appendix C). The pressure-gradient correction follows Omukai et al. (2005,
hereafter O05, §2) in the form of Higuchi, Machida & Susa (2018, hereafter
H18, §2.2).

The dynamics belongs to the collapse applications, not to the embeddable
library. In the library the host code supplies the density, the temperature
and the shielding inputs (README, §3). The source code is in
`apps/common/{collapse_dynamics,collapse_driver,collapse_defaults}.h` and the
time loops of `apps/collapse_primordial/main.cc` and
`apps/collapse_metal_grain/main.cc`.

Notation local to this chapter: $`f`$ is the ratio of the pressure-gradient
force to gravity at the cloud centre (O05); $`\gamma_\mathrm{eff} \equiv d\ln P/d\ln\rho`$ is the effective exponent along the collapse;
$`\gamma_\mathrm{ad}`$ is the adiabatic exponent of the equation of state
(README, §4); $`\Delta t`$ [s] is the width of one step of the
collapse; superscripts $`n`$ and $`n+1`$ mark the start and the end of a step;
$`M_\mathrm{J}`$ [g] is the Jeans mass and $`B_\mathrm{crit}`$ [G] the critical
magnetic field strength.

---

## 1.1 Governing equations

### 1.1.1 Free-fall time and Jeans length

The free-fall time and the Jeans length of the core are

```math
t_\mathrm{ff} = \sqrt{\frac{3\pi}{32 G \rho}} \quad [\mathrm{s}],
\qquad
\lambda_\mathrm{J} = \sqrt{\frac{\pi k_\mathrm{B} T}{G \mu m_\mathrm{p} \rho}}
\quad [\mathrm{cm}]
\qquad \text{(N21, eqs. 1–2)}.
```

ρ [g cm⁻³] is the gas density $`(1 + 4y_\mathrm{He})\,m_\mathrm{p} n_\mathrm{H}`$ and μ the mean molecular weight of the H and He particles
(README, §4). $`\lambda_\mathrm{J}`$ sets the size of
the core: the column densities of the lines and of the continuum
(Chapter 6, §6.1.2) and the attenuation of the cosmic rays (Chapter 7) are
taken over it.

### 1.1.2 Density evolution

The density of the core grows as

```math
\frac{d\rho}{dt} = \frac{\rho}{t_\mathrm{eff}}
\qquad [\mathrm{g\ cm^{-3}\ s^{-1}}].
```

The applications provide two forms of $`t_\mathrm{eff}`$ [s] (README, §3):
$`f_\mathrm{ret}\, t_\mathrm{ff}`$, with a constant or a stepwise
retardation factor $`f_\mathrm{ret}`$, and the pressure-gradient correction
$`t_\mathrm{ff}/\sqrt{1 - f}`$. Table 1.1 lists the three variants that the
runtime parameters select (`docs/parameters.md`).

Table 1.1: variants of the effective collapse time $`t_\mathrm{eff}`$ [s].
`*` is `PRIM` or `METAL`; $`f_\mathrm{ret}`$ is the retardation factor and
$`f`$ the ratio of the pressure-gradient force to gravity (variant C).
`*_FF_GAMMA` takes precedence over `*_FRET_TABLE`, and `*_FRET_TABLE` over
`*_FF_RET`.

| Variant | Parameter | $`t_\mathrm{eff}`$ | Source |
|---|---|---|---|
| A. constant retardation | `*_FF_RET` (default 1) | $`f_\mathrm{ret}\, t_\mathrm{ff}`$ | Hirano et al. 2014, App. C, Fig. 23; N21, eq. 3 for $`f_\mathrm{ret} = 1`$ |
| B. stepwise retardation | `*_FRET_TABLE` | $`f_\mathrm{ret}(n_\mathrm{H})\, t_\mathrm{ff}`$ | stepwise form of variant A |
| C. pressure-gradient correction | `*_FF_GAMMA`, `*_FF_GAMMA_SOURCE` | $`t_\mathrm{ff}/\sqrt{1 - f}`$ | O05, eqs. 6–9; H18, eqs. 5–7 |

Variant A is free fall (N21, eq. 3) for the default $`f_\mathrm{ret} = 1`$.
For other values it is the collapse time $`t_\mathrm{coll} = f_\mathrm{ret}\, t_\mathrm{ff}`$
of the one-zone models of Hirano et al. (2014, Appendix C and Fig. 23, where
it is written $`f`$). A value $`f_\mathrm{ret} > 1`$ mimics a collapse slowed,
for example, by rotation; $`f_\mathrm{ret} < 1`$ speeds it up.
$`f_\mathrm{ret}`$ is a different quantity from the pressure-gradient ratio
$`f`$ of variant C.

Variant B reads a two-column table of thresholds $`n_{\mathrm{H},i}`$ [cm⁻³] and
factors $`f_{\mathrm{ret},i}`$, sorted by increasing $`n_{\mathrm{H},i}`$.
The factor $`f_{\mathrm{ret},i}`$ applies from the step at which $`n_\mathrm{H}`$
first reaches $`n_{\mathrm{H},i}`$ until it reaches $`n_{\mathrm{H},i+1}`$. The
first factor also applies below $`n_{\mathrm{H},1}`$, and the last one above the
last threshold. A jump of $`f_\mathrm{ret}`$ between rows changes the density
increment of the step at the jump (§1.2.3). The applications record only the first factor in the output
attribute `f_ret`.

Variant C uses the collapse time of the Larson–Penston-type self-similar
solutions (O05, §2, eqs. 6–8; H18, eqs. 5–6),

```math
t_\mathrm{eff} = \frac{t_\mathrm{ff}}{\sqrt{1 - f}} \quad [\mathrm{s}] .
```

O05 (eq. 9) approximate $`f`$ by a fit in the effective exponent
$`\gamma_\mathrm{eff}`$; H18 (eq. 7) quote the same fit:

```math
f(\gamma_\mathrm{eff}) =
\begin{cases}
0, & \gamma_\mathrm{eff} < 0.83, \\
0.6 + 2.5(\gamma_\mathrm{eff} - 1) - 6.0(\gamma_\mathrm{eff} - 1)^2, & 0.83 \le \gamma_\mathrm{eff} < 1, \\
1.0 + 0.2(\gamma_\mathrm{eff} - 4/3) - 2.9(\gamma_\mathrm{eff} - 4/3)^2, & \gamma_\mathrm{eff} \ge 1
\end{cases} .
```

The fit errs by less than 0.05 in $`f`$ (O05, §2). The value 0.83 belongs to
the second branch and 1 to the third. The fit is discontinuous at both
branch boundaries. At $`\gamma = 0.83`$,
$`f`$ jumps from 0 to 0.0016. At $`\gamma = 1`$, it jumps from 0.600 (second
branch) to 0.611 (third branch).

The parameter `*_FF_GAMMA_SOURCE` selects the exponent passed to the fit
(Table 1.2). It acts only in variant C, i.e. when `*_FF_GAMMA` is set
(Table 1.1):

- The `effective` option passes an estimate of $`\gamma_\mathrm{eff}`$ from the
  previous steps, caps $`f`$ at 0.95 and starts with free fall ($`f = 0`$)
  (O05, §2).
- The `adiabatic` option, the default, passes the adiabatic exponent
  $`\gamma_\mathrm{ad}`$ of the equation of state at the start of the step,
  with no cap on $`f`$. The ideal-gas $`\gamma_\mathrm{ad}`$ lies between 1.31 (fully molecular gas with excited vibration;
  Chapter 2, §2.1.2) and 5/3, so this option never reaches the first two
  branches.

Table 1.2: the exponent γ passed to the fit $`f(\gamma)`$ of variant C
for the two values of `*_FF_GAMMA_SOURCE` (`*` = `PRIM` or `METAL`;
`docs/parameters.md`). $`f`$ is the ratio of the pressure-gradient force
to gravity, $`\gamma_\mathrm{ad}`$ the adiabatic exponent of the equation
of state and $`\gamma_\mathrm{eff} = d\ln P/d\ln\rho`$.

| | `adiabatic` (default) | `effective` |
|---|---|---|
| exponent | $`\gamma_\mathrm{ad}`$ (Chapter 2, §2.1.2) | $`\gamma_\mathrm{eff}`$ estimated from the previous steps |
| limits on $`f`$ | none; $`1 - f \ge 10^{-10}`$ (§1.2.2) | $`0 \le f \le 0.95`$; $`f = 0.95`$ for $`\gamma_\mathrm{eff} \ge 4/3`$ |
| start | $`f(\gamma_\mathrm{ad})`$ from the first step | $`f = 0`$ until $`\gamma_\mathrm{eff}`$ first falls below 1 |
| $`t_\mathrm{eff}/t_\mathrm{ff}`$ | 1.98 to $`10^5`$ (for $`1.31 \le \gamma_\mathrm{ad} \le 5/3`$) | 1 to 4.47 |
| time step | §1.2.3 | §1.2.3 and $`\Delta t \le 0.011513\, t_\mathrm{eff}`$ (§1.2.2, item 1) |

The `effective` option works as follows:

- **Estimate.** The pressure is $`P = \rho k_\mathrm{B} T/(\mu m_\mathrm{p})`$,
  evaluated in the collapse loop. A state is kept when $`\log_{10}\rho`$ has advanced at least 0.005
  past the last kept one. $`\gamma_\mathrm{eff}`$ is the median of the pairwise
  slopes $`\Delta\ln P/\Delta\ln\rho`$ (Theil–Sen) of the kept states in a
  window of at least the last 0.1 in $`\log_{10}\rho`$. A step uses only
  states that the previous steps produced. A new estimate needs at least 5
  kept states; with fewer the previous estimate is kept.
- **End of the free fall.** $`f = 0`$ until the first estimate exists. The
  free fall ends at the first step with $`\gamma_\mathrm{eff} < 1`$ and does
  not resume.
- **$`\gamma_\mathrm{eff} \ge 4/3`$.** Self-similar solutions exist only for
  $`\gamma < 4/3`$ (O05, §2), so $`f = 0.95`$ there instead of the fit, which exceeds 1 for $`4/3 \le \gamma \le 1.4023`$ and
  is negative above $`\gamma = 1.956`$.
- **Time step.** $`\Delta t \le 0.011513\, t_\mathrm{eff}`$
  ($`= 0.1 \ln 10/20`$), with $`t_\mathrm{eff}`$ of the step itself, so that
  $`\log_{10}\rho`$ advances at most 0.005 per step. A kept state then spans
  at most two steps, and the window holds at least 11 kept states. At the
  default $`\delta = 10^{-3}`$ (Table 1.5) the limit does not act.

Table 1.3 lists the fit at selected exponents.

Table 1.3: the fit $`f`$ and $`t_\mathrm{eff}/t_\mathrm{ff} = (1 - f)^{-1/2}`$
at selected exponents γ, without the cap 0.95 and with the floor
$`1 - f \ge 10^{-10}`$ (§1.2.2). Rows with $`\gamma < 1.31`$ are reached only by
the `effective` option; it never uses the rows with $`\gamma \ge 4/3`$, where
it holds $`f = 0.95`$.

| γ ($`\gamma_\mathrm{eff}`$ or $`\gamma_\mathrm{ad}`$) | $`f`$ | $`t_\mathrm{eff}/t_\mathrm{ff}`$ |
|---:|---:|---:|
| 0.83 | 0.0016 | 1.0008 |
| 1 (second branch, limit) | 0.600 | 1.58 |
| 1 (third branch) | 0.611 | 1.60 |
| 7/5 | 1.0004 | 10⁵ (floor) |
| 5/3 | 0.7444 | 1.98 |

$`f \ge 1`$ for $`4/3 \le \gamma \le 4/3 + 0.2/2.9 \approx 1.4023`$, with a
maximum $`f = 1.00345`$ at $`\gamma = 1.3678`$. In this range $`t_\mathrm{eff}`$ of
the fit is undefined without the floor of §1.2.2 (O05, §2: "At γ = 4/3, f
reaches unity and $`t_\mathrm{col}`$ diverges"). The `effective` option never
enters it, since its $`f`$ is at most 0.95.

### 1.1.3 Energy equation and equation of state

The specific internal energy ε [erg g⁻¹] follows

```math
\frac{d\varepsilon}{dt} = -P\,\frac{d}{dt}\left(\frac{1}{\rho}\right) - \Lambda_\mathrm{net}
= \frac{P}{\rho\, t_\mathrm{eff}} - \Lambda_\mathrm{net}
\qquad \text{(N21, eq. 4; O05, eq. 1)},
```

with the net cooling rate per unit mass $`\Lambda_\mathrm{net}`$
[erg g⁻¹ s⁻¹] of Chapter 6. The first term is the compressional heating. The
applications write it to the output column `Gamma_cmp`. The pressure and the specific internal
energy are those of an ideal gas,

```math
P = \frac{\rho k_\mathrm{B} T}{\mu m_\mathrm{p}} \quad [\mathrm{dyn\ cm^{-2}}],
\qquad
\varepsilon = \int_0^T c_V\, dT' \quad [\mathrm{erg\ g^{-1}}],
```

with the proton mass $`m_\mathrm{p}`$ and the heat capacity at constant volume
$`c_V`$ [erg g⁻¹ K⁻¹] whose ratio $`c_P/c_V`$ is the adiabatic exponent
$`\gamma_\mathrm{ad}`$. Chapter 2 (§§2.1.1–2.1.3) gives μ, $`c_V`$, ε and
$`\gamma_\mathrm{ad}`$ as functions of the composition and $`T`$. With
$`\Lambda_\mathrm{net} = 0`$ and a fixed composition the energy equation is
then the adiabat $`d\ln T/d\ln\rho = \gamma_\mathrm{ad} - 1`$. O05 (eqs. 2–3)
and N19 (eqs. 7–8) write
$`\varepsilon = k_\mathrm{B}T/[(\gamma_\mathrm{ad} - 1)\mu m_\mathrm{p}]`$, the heat
capacity times $`T`$; it equals the integral only where $`c_V`$ does not depend
on $`T`$ (Chapter 2, §2.1.2). ε excludes the chemical binding energy (O05, §2);
its changes enter $`\Lambda_\mathrm{net}`$ as $`\Lambda_\mathrm{chem}`$
(Chapter 6, §6.1.8).

### 1.1.4 CMB temperature

The radiation temperature is

```math
T_\mathrm{rad} = T_\mathrm{CMB,0}\,(1 + z) \quad [\mathrm{K}],
\qquad T_\mathrm{CMB,0} = 2.725\ \mathrm{K},
```

the black-body temperature of the CMB at redshift $`z`$. $`T_\mathrm{CMB,0}`$ is
the FIRAS value $`2.725 \pm 0.002`$ K (Mather et al. 1999). The redshift is
the runtime parameter `*_REDSHIFT` (default 0) and is constant over a run. $`T_\mathrm{rad}`$ enters the line
cooling, the continuum cooling and the dust temperature (Chapter 6,
§§6.1.6, 6.1.7, 6.2.1, 6.2.4).

### 1.1.5 Diagnostics: Jeans mass and critical field

The applications write two derived quantities to the output. They do not
feed back on the evolution.

```math
M_\mathrm{J} = \frac{4\pi}{3}\,\rho\left(\frac{\lambda_\mathrm{J}}{2}\right)^3
= \frac{\pi}{6}\,\rho\,\lambda_\mathrm{J}^3 \quad [\mathrm{g}],
\qquad
B_\mathrm{crit} = \left(\frac{4\pi G M_\mathrm{J}\,\rho}{\lambda_\mathrm{J}}\right)^{1/2}
= \left(\frac{2\pi^2 G}{3}\right)^{1/2} \rho\,\lambda_\mathrm{J}
\quad [\mathrm{G}]
\qquad (B_\mathrm{crit}\text{: N21, eq. 43}).
```

$`\lambda_\mathrm{J}`$ is the diameter of the core: Omukai (2000, §2.1) gives it as the
size of the central flat region, and N21 (§2) take the density uniform across
it. $`M_\mathrm{J}`$ is therefore the mass of a uniform sphere of diameter
$`\lambda_\mathrm{J}`$, and the column densities are one-sided, from its centre
to its edge (Chapter 6, §6.1.2). N21 write eq. 43 with $`M_\mathrm{J}`$ without defining
it; the lines of constant Jeans mass in their Fig. 1 (labelled 10⁻² to 10⁶ M☉)
give $`M_\mathrm{J}/(\rho\lambda_\mathrm{J}^3)`$ = 0.48–0.92 with μ = 1.22 and
$`\rho = (1 + 4y_\mathrm{He})\,m_\mathrm{H} n_\mathrm{H}`$, $`y_\mathrm{He}`$ =
0.083, against π/6 = 0.52 here. The sphere of radius $`\lambda_\mathrm{J}`$,
4π/3 = 4.19, would need μ ≥ 3.3 there, above the 2.29 of fully molecular gas.
At $`n_\mathrm{H} = 10^4\,\mathrm{cm^{-3}}`$ and $`T = 200\,\mathrm{K}`$
(atomic gas, μ = 1.23) $`M_\mathrm{J}`$ = 8.8 × 10² M☉, the ~1000 M☉ that O05
quote (§1; O05 do not write the formula). Above $`B_\mathrm{crit}`$ the magnetic
pressure would suppress the contraction (N21, §4, text after eq. 43); the
one-zone model neglects the magnetic field (README, §3).

---

## 1.2 Implementation

### 1.2.1 Initial conditions

Table 1.4 lists the default initial state.

Table 1.4: default initial conditions of the collapse applications. Each
value is a runtime parameter (`docs/parameters.md`). $`y_\mathrm{Li}`$ is the
Li/H ratio of Chapter 3.

| Quantity | Default |
|---|---|
| $`n_\mathrm{H}`$ [cm⁻³] | 0.1 |
| $`T`$ [K] | 100 |
| $`y(\mathrm{H^+})`$ | 10⁻⁴ |
| $`y(\mathrm{H_2})`$ | 6 × 10⁻⁷ |
| $`y(\mathrm{HD})`$ | 4 × 10⁻¹⁰ |
| $`y(\mathrm{Li^+})`$ | $`y_\mathrm{Li}`$ |
| $`z`$ | 0 |

The abundances of H⁺, H₂ and HD are the intergalactic values after
recombination (Galli & Palla 2013; N19 and N21, §2). The remaining H
and D are neutral atoms: $`y(\mathrm{H}) = 1 - y(\mathrm{H^+}) - 2y(\mathrm{H_2}) - y(\mathrm{HD})`$ and $`y(\mathrm{D}) = y_\mathrm{D} - y(\mathrm{HD})`$; D⁺ starts at zero. He is neutral and Li fully ionized
(N19, §2). The electrons balance the positive ions. In the metal models C
and O start as neutral atoms and Mg as Mg⁺ (N21, §2). Na and K start
entirely in the dust (N21, §2); the minimal metal network has no Na and K. Chapters 4 and 5 give the metal and
dust abundances.

The initial ε follows from $`T`$ through the equation of state (§1.1.3). The
initial pressure is $`(1 + y_\mathrm{He})\,n_\mathrm{H} k_\mathrm{B} T`$. It
counts one particle per H nucleus and so omits the electrons ($`+10^{-4}`$ per
H nucleus) and the pairing of H into H₂ and HD ($`-6\times10^{-7}`$). For the
default abundances it is smaller than $`\rho k_\mathrm{B} T/(\mu m_\mathrm{p})`$
by a relative $`9.2 \times 10^{-5}`$. The difference affects the compression
term of the first step only.

### 1.2.2 One step of the collapse

Each step of width $`\Delta t`$ splits the chemistry from the compression.

1. With $`\rho^n`$, $`T^n`$ and the composition $`y^n`$, compute $`t_\mathrm{ff}`$,
   $`t_\mathrm{eff}`$ and $`\lambda_\mathrm{J}`$ (§1.1). In variant C,
   $`t_\mathrm{eff} = t_\mathrm{ff}/\sqrt{\max(1 - f, 10^{-10})}`$, so
   $`t_\mathrm{eff} \le 10^5\, t_\mathrm{ff}`$. With the `effective` option
   (§1.1.2), $`f`$ comes from the estimate of the previous steps and
   $`t_\mathrm{eff} \le 4.47\, t_\mathrm{ff}`$, and $`\Delta t`$ is cut to
   $`0.011513\, t_\mathrm{eff}`$ if it is larger.
2. Build the shielding inputs from $`\lambda_\mathrm{J}`$ and $`t_\mathrm{eff}`$:
   the line columns over
   $`L_\mathrm{sh} = \min(\lambda_\mathrm{J}/2, 3 v_\mathrm{D} t_\mathrm{eff})`$, with the Doppler parameter
   $`v_\mathrm{D}`$ of the coolant, and the continuum column $`\rho\lambda_\mathrm{J}/2`$
   (Chapter 6, §6.1.2), the attenuated cosmic-ray ionization rate and, in
   builds with `ARCHE_XRAY`, the attenuated X-ray ionization rate
   (Chapter 7).
3. Advance the chemistry and the cooling over $`\Delta t`$ at fixed
   $`\rho^n`$. The chemistry step integrates the abundances together with its
   own energy equation, which has no compression term. It returns the end
   composition $`y^{n+1}`$, μ and $`\gamma_\mathrm{ad}`$ of $`y^{n+1}`$ at $`T^n`$,
   and the interval mean $`\bar\Lambda_\mathrm{net}`$ of the net cooling rate.
   Its own end temperature is discarded.
4. Advance the density and the energy explicitly:

   $`\displaystyle \rho^{n+1} = \rho^n \left(1 + \frac{\Delta t}{t_\mathrm{eff}}\right), \qquad \varepsilon^{n+1} = \varepsilon^n - \bar\Lambda_\mathrm{net}\,\Delta t + \frac{P^n\,(\rho^{n+1} - \rho^n)}{(\rho^n)^2} .`$

   The compression term is $`-P\,\Delta(1/\rho)`$ to first order in
   $`\Delta t/t_\mathrm{eff}`$, with $`P`$ at the start of the step.
5. Recover the temperature: $`T^{n+1}`$ is the root of
   $`\varepsilon(y^{n+1}, T) = \varepsilon^{n+1}`$ in $`[1, 10^{12}]`$ K
   (Chapter 2, §2.2.1). With μ of step 3,
   $`P^{n+1} = \rho^{n+1} k_\mathrm{B} T^{n+1}/(\mu m_\mathrm{p})`$ and
   $`n_\mathrm{H}^{n+1} = \rho^{n+1}/[(1 + 4y_\mathrm{He})\,m_\mathrm{p}]`$.

The output row of a step holds the state before step 4, with the rates of
step 3.

### 1.2.3 Time step

The width of step $`n+1`$ is set at the end of step $`n`$, from quantities of
step $`n`$. The first step has $`\Delta t = 0.1`$ s. Steps 2 to
$`N_\mathrm{init} + 1`$ use $`\Delta t = \delta_\mathrm{init}\, t_\mathrm{eff}^n`$.
Later steps use

```math
\Delta t = \min\!\left[\delta\, \min(t_\mathrm{cool}, t_\mathrm{eff}^n),
  \ \delta_\mathrm{chem}\, t_\mathrm{chem}\right] \quad [\mathrm{s}],
\qquad
t_\mathrm{cool} = \frac{\varepsilon^{n+1}}{|\bar\Lambda_\mathrm{net}|} \quad [\mathrm{s}],
\qquad
t_\mathrm{chem} = \max\!\left(\Delta t^n,\ \min_i \frac{y_i^{n+1}\, \Delta t^n}{|y_i^{n+1} - y_i^n|}\right) \quad [\mathrm{s}].
```

$`\bar\Lambda_\mathrm{net}`$ is the interval mean of step $`n`$ and
$`\Delta t^n`$ the width of step $`n`$. The minimum in $`t_\mathrm{chem}`$ runs
over the species with $`y_i^{n+1} > 10^{-30}`$ and
$`|y_i^{n+1} - y_i^n| > 10^{-40}`$. $`t_\mathrm{cool} = 10^{50}`$ s when
$`\bar\Lambda_\mathrm{net} = 0`$.

Step $`n+1`$ recomputes $`t_\mathrm{eff}`$ from its own state (§1.2.2, item 1),
so its density increment is
$`\Delta\rho/\rho = \Delta t/t_\mathrm{eff}^{n+1}`$. Where
$`t_\mathrm{eff}^n \le t_\mathrm{cool}`$ and the chemistry limit is off, this
is $`\delta\, t_\mathrm{eff}^n/t_\mathrm{eff}^{n+1}`$: equal to δ while
$`t_\mathrm{eff}`$ changes little between steps. It departs from δ at a jump
of $`f_\mathrm{ret}`$ in variant B, by the factor
$`f_{\mathrm{ret},i}/f_{\mathrm{ret},i+1}`$. With the `adiabatic` option of
variant C, $`\Delta\rho/\rho`$ can reach order unity when $`t_\mathrm{eff}`$
drops sharply between steps, as when $`1 - f`$ leaves the floor of §1.2.2.
Example: $`t_\mathrm{eff}`$ falling from $`10^5\, t_\mathrm{ff}`$ to
$`10^2\, t_\mathrm{ff}`$ gives $`\Delta\rho/\rho = 10^{-3} \times 10^3 = 1`$.
The first-order update of step 4
is then inaccurate. With the `effective` option, $`t_\mathrm{eff}`$ changes by
at most a factor 4.47 between steps, and §1.2.2 (item 1) also cuts $`\Delta t`$
to $`0.011513\, t_\mathrm{eff}`$.

Table 1.5: time-step parameters (`docs/parameters.md`). $`N_\mathrm{init}`$ is
the number of short initial steps after the first.

| Symbol | Parameter | Meaning | Default |
|---|---|---|---|
| $`\delta`$ | `*_DT_FACTOR` | fraction of $`\min(t_\mathrm{cool}, t_\mathrm{eff})`$ | 10⁻³ |
| $`\delta_\mathrm{init}`$ | `*_DT_FACTOR_INIT` | fraction of $`t_\mathrm{eff}`$ in the initial steps | 10⁻⁸ |
| $`N_\mathrm{init}`$ | `*_N_INIT_STEPS` | number of initial steps | 10 |
| $`\delta_\mathrm{chem}`$ | `*_DT_FACTOR_CHEM` | fraction of $`t_\mathrm{chem}`$ | 10⁵⁰ (no limit) |

### 1.2.4 End of a run

A run ends normally when $`n_\mathrm{H}`$ exceeds $`n_\mathrm{H,stop}`$
(`*_XNH_STOP`, default $`10^{21}`$ cm⁻³) after the update of a step. The last
output row is the state before that update. The other ends are failures
(Table 1.6).

**Range of validity and the default $`n_\mathrm{H,stop}`$.**  The default is
$`10^{21}`$ cm⁻³. Around this density the model leaves the range of its
assumptions and inputs. The density of each point below shifts by a factor of a
few with the metallicity and the variant of $`t_\mathrm{eff}`$.

- **Pressure support.** $`\gamma_\mathrm{eff} \ge 4/3`$ from about
  $`10^{21}`$ cm⁻³ on. Self-similar collapse solutions exist only for
  $`\gamma < 4/3`$ (O05, §2); beyond it a hydrostatic core forms, and $`T`$ of
  this model is not a prediction. The default variant A
  ($`f_\mathrm{ret} = 1`$) stays in free fall there, without any pressure
  support; variant C with the `effective` option holds $`f = 0.95`$ (§1.1.2).
  For $`Z \gtrsim 10^{-5}\,Z_\odot`$ the metal models also have
  $`\gamma_\mathrm{eff} \ge 4/3`$ in parts of the range
  $`10^{11}`$–$`10^{17}`$ cm⁻³, so this point alone does not set the default.
- **Partition functions.** The atomic and diatomic tables of Barklem & Collet
  (2016) end at 10⁴ K, which a run reaches at 1–4 × 10²¹ cm⁻³. Above 10⁴ K
  these partition functions are held at their end values (Chapter 2, §2.2.2).
- **Gas opacity of the metal models.** At $`T \ge 8000`$ K the source of the
  default table is identified (OPAL) only for $`\log_{10} R \le 1`$, with
  $`R = \rho/T_6^3`$ [g cm⁻³] and $`T_6 = T/10^6`$ K (Chapter 6, §6.2.5). At
  8000 K and $`n_\mathrm{H} = 10^{21}`$ cm⁻³, $`\log_{10} R = 3.6`$.
- **Saha solution.** It uses the ionization energies of isolated atoms
  (Chapter 8, §8.1.1). The surrounding charges lower them by
  $`\Delta\chi`$ [erg], which raises
  $`n_\mathrm{e}\, n_\mathrm{H^+} / n(\mathrm{H})`$, with $`n(\mathrm{H})`$ the
  density of neutral H, by the factor $`e^{\Delta\chi/k_\mathrm{B}T}`$. For
  singly charged ions the model of Stewart & Pyatt (1966; Crowley 2014, §2.2) gives
  $`\Delta\chi/k_\mathrm{B}T = \frac{1}{4}[(1 + 6K)^{2/3} - 1]`$, with
  $`K = e^2/(\lambda_\mathrm{D} k_\mathrm{B} T)`$, the Debye length
  $`\lambda_\mathrm{D} = (k_\mathrm{B} T/8\pi n_\mathrm{e} e^2)^{1/2}`$ [cm]
  and the elementary charge $`e`$ [esu]. The lowering that enters the Saha
  equation is smaller (Crowley 2014, §5.3), so with $`n_\mathrm{e}`$ and $`T`$ of
  the model the factor is at most about 1.2 at $`10^{21}`$ cm⁻³ and 2.5 at
  $`10^{22}`$ cm⁻³.

To run to $`10^{23}`$ cm⁻³, set `PRIM_XNH_STOP=1e23` or `METAL_XNH_STOP=1e23` in
the environment. With `run_collapse.sh`, the option `--common-xnh-stop 1e23` or
the key `COMMON_XNH_STOP=1e23` in the parameter file sets both runs;
`COMMON_XNH_STOP` is not read from the environment. The test grid G
(`tests/collapse/`) and the examples for N19 and for N21, Figs. 10 and 11, set the
density themselves.

Table 1.6: exit codes of the collapse applications, written to the standard
output and to the output file attribute `exit_code`. Code 2 is not used.

| Code | Condition |
|---:|---|
| 0 | $`n_\mathrm{H} > n_\mathrm{H,stop}`$ |
| 1 | step count exceeds `*_MAX_ITER` (default 10⁶) |
| 3 | $`\varepsilon \le 0`$ after the update of §1.2.2 |
| 4 | $`n_\mathrm{H}`$, $`T`$, $`\varepsilon`$ or $`n_\mathrm{H,stop}`$ not finite |
| 5 | the chemistry step failed |
| 6 | $`T \le 0`$, or $`\log_{10} T`$ or $`\log_{10} \varepsilon`$ changed by more than 0.5 dex in one step |

The tests after each step run in the order 4, 3, 6, 0, so a step that also
crosses $`n_\mathrm{H,stop}`$ is not reported as 0 when the state is broken
([output_schema.md](../output_schema.md#exit-codes)).

The model has no physical stopping criterion, such as the formation of a
hydrostatic core. Where $`\Delta t = \delta\, t_\mathrm{eff}`$ (§1.2.3), a slowed
collapse costs physical time, not steps.

---

## References

Barklem & Collet (2016); Crowley (2014); Galli & Palla (2013); Higuchi et al.
(2018, H18); Hirano et al. (2014); Mather et al. (1999); Nakauchi et al. (2019, N19,
2021, N21); Omukai (2000); Omukai et al. (2005, O05); Stewart & Pyatt (1966). Full
entries are in [references.md](references.md).
