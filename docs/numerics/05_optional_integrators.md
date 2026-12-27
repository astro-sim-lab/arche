[← 4. Conservation and operator splitting](04_conservation.md) · [Contents](README.md) · [6. Auxiliary solvers →](06_auxiliary_solvers.md)

# 5. Optional integrators

The default integrator is the backward Euler method of Chapters 1–3. Two
parameters replace it, or part of it. How to choose and set them is described in
[parameters.md](../parameters.md) (`PRIM_SOLVER`, `PRIM_INTEGRATOR`) and the
[API reference, §5](../api_reference.md); this chapter gives the methods.

Table 5.1: integrators of `chem_full_step`.

| Setting | Method | Order | Error estimate | Models |
|---|---|---:|---|---|
| default | backward Euler (Chapters 1–3) | 1 | step doubling | all |
| `Integrator::BackwardEulerBDF2` | backward Euler, continued by variable-step BDF | 1–2 | difference from a predictor | all |
| `ChemSolver::rosenbrock_rodas3` | Rosenbrock method RODAS3 | 3 | embedded, order 2 | primordial |
| `ChemSolver::per_species_substep` | backward differences of one species at a time | 1 | none | primordial, $`J_{21} = 0`$ |
| `ChemSolver::backward_euler_one_step_checked` | backward Euler, the whole call in one step where it can be solved | 1 | none; a check of the end state | primordial |

All of them use the projection of Chapter 4 after each step, and the step of the
Saha regime (§1.1.5) above its threshold density. The source code is in
`solve/bdf.h`, `solve/rosenbrock.h`, `solve/per_species_substep.h` and
`solve/chemistry.h`.

![Step patterns of the five methods](../img/numerics/fig5_1.svg)

Figure 5.1: the steps of the five methods. Black: known state; colour: solutions.

Notation local to this chapter: $`x' = f(x)`$ is the system of equations; $`q`$ is
the order of a BDF step; $`w = h/h_\mathrm{prev}`$ the ratio of successive step
widths; $`g`$ the coefficient of the implicit term; $`s`$ the number of stages of a
Rosenbrock method; $`C_i`$ and $`D_i`$ in §5.1.3 are the creation rate and the
destruction frequency of species $`i`$; $`\epsilon`$ is the error estimate of
Chapter 3.

---

## 5.1 Method

### 5.1.1 Backward Euler continued by BDF2

**Step.** The backward differentiation formula of order 2 determines
$`x_{n+1}`$ from the parabola through $`x_{n-1}`$, $`x_n`$ and $`x_{n+1}`$, whose
slope at $`t_{n+1}`$ is set to $`f(x_{n+1})`$. For steps of unequal width,

```math
x_{n+1} - c - g\, h\, f(x_{n+1}) = 0, \qquad
c = \frac{(1 + w)^2\, x_n - w^2\, x_{n-1}}{1 + 2w}, \qquad
g = \frac{1 + w}{1 + 2w} .
```

It is applied to the abundances and to $`e`$. With $`c = x_n`$ and $`g = 1`$ it is
backward Euler (order 1). The radiative cooling is taken at the end of the step.

**Limit of the step ratio.** For $`f = 0`$ the formula reads

```math
x_{n+1} - x_n = \frac{w^2}{1 + 2w} \left( x_n - x_{n-1} \right) .
```

Perturbations do not grow if the factor stays below 1, that is for
$`w^2 - 2w - 1 < 0`$ or $`w < 1 + \sqrt{2}`$. This is the known limit of
zero-stability (Emmrich 2005, §1). ARCHE uses $`w \le 2`$, for which the factor is
at most 4/5.

**Error estimate.** The predictor $`x^\mathrm{P}`$ is the polynomial through the
last $`q + 1`$ solutions, extrapolated to $`t_{n+1}`$. Let
$`K = x^{(q+1)}/(q+1)!`$. The error of an interpolating polynomial gives, to
leading order,

```math
x^\mathrm{P} - x(t_{n+1}) = -K \prod_{j=0}^{q} (t_{n+1} - t_{n-j}), \qquad
x_{n+1} - x(t_{n+1}) = g\, h\, K \prod_{j=0}^{q-1} (t_{n+1} - t_{n-j}) ,
```

the second from the error of the slope of the polynomial at $`t_{n+1}`$.
Eliminating $`K`$, the error of the step follows from the difference of the two
values (Milne's device):

```math
x_{n+1} - x(t_{n+1}) =
\frac{g h}{g h + t_{n+1} - t_{n-q}} \left( x_{n+1} - x^\mathrm{P} \right) .
```

![The BDF2 step, its predictor and its error estimate](../img/numerics/fig5_2.svg)

Figure 5.2: a BDF2 step of constant width for $`dx/dt = -x`$, with its predictor.

The factor is 2/11 for BDF2 and 1/3 for BDF1 at constant step width.

**Positivity.** No linear multistep method of order 2 or higher keeps every
solution non-negative for all step sizes (Bolley & Crouzeix 1978, Theorem 3).
Where $`c_i < -a_\mathrm{tol}`$ for any species, the step is taken with order 1.

**Newton iteration.** The matrix is that of §2.2.1 with $`g h`$ in place of
$`h`$, reused from step to step (a chord iteration). Convergence is tested as in
LSODE (Radhakrishnan & Hindmarsh 1993, eqs. 2.98–2.102): with the weighted norm
$`\delta_m`$ of correction $`m`$ and the observed rate of convergence

```math
c_m = \max\left( 0.2\, c_{m-1}, \frac{\delta_m}{\delta_{m-1}} \right), \qquad c_1 = 0.7 ,
```

the iteration has converged when $`\delta_m \min(1, 1.5\, c_m) \le 0.3`$. LSODE
uses a limit that depends on the order; the fixed limit of 0.3 and the rules for a
new matrix (§5.2.1) are ARCHE's own.

### 5.1.2 RODAS3

A Rosenbrock method replaces the Newton iteration by $`s`$ linear systems with the
same matrix (Hairer & Wanner 1991, §IV.7). ARCHE uses RODAS3 of Sandu et al.
(1997, §4): four stages, three evaluations of $`f`$ (the first two stages share one),
order 3 with an embedded solution of order 2; both are L-stable. In the form that the code evaluates,

```math
\left( \frac{1}{h\gamma} I - J_f \right) u_i = f(X_i) + \frac{1}{h} \sum_{j < i} \mathsf{C}_{ij}\, u_j ,
\qquad X_i = x_n + \sum_{j < i} \mathsf{A}_{ij}\, u_j ,
```

```math
x_{n+1} = x_n + \sum_{i=1}^{s} m_i u_i , \qquad
x_{n+1} - \hat x_{n+1} = \sum_{i=1}^{s} e_i u_i ,
```

with $`J_f = \partial f/\partial x`$ at $`x_n`$ and $`\hat x`$ the embedded
solution.

Table 5.2: coefficients of RODAS3, $`\gamma = 1/2`$. Entries not listed are zero.

| Coefficient | Value |
|---|---|
| $`\mathsf{A}_{31}`$, $`\mathsf{A}_{41}`$, $`\mathsf{A}_{43}`$ | 2, 2, 1 |
| $`\mathsf{C}_{21}`$ | 4 |
| $`\mathsf{C}_{31}`$, $`\mathsf{C}_{32}`$ | 1, −1 |
| $`\mathsf{C}_{41}`$, $`\mathsf{C}_{42}`$, $`\mathsf{C}_{43}`$ | 1, −1, −8/3 |
| $`m_1, m_2, m_3, m_4`$ | 2, 0, 1, 1 |
| $`e_1, e_2, e_3, e_4`$ | 0, 0, 0, 1 |

They follow from the coefficients $`\alpha_{ij}`$, $`\gamma_{ij}`$, $`b_i`$ and
$`\hat b_i`$ of Sandu et al. (1997, §4) by the change of variables
$`u_i = h \sum_j \gamma_{ij} k_j`$ with the stage slopes $`k_j`$: with
$`\Gamma = (\gamma_{ij})`$,

```math
\mathsf{A} = \alpha\, \Gamma^{-1}, \qquad
\mathsf{C} = \gamma^{-1} I - \Gamma^{-1}, \qquad
m = b\, \Gamma^{-1}, \qquad
e = (b - \hat b)\, \Gamma^{-1} .
```

The same values are in the Kinetic PreProcessor (Sandu & Sander 2006). In this
form no product of $`J_f`$ with a vector is needed.

**Variables.** The state is $`x = (y, e/e_0)`$, not $`(y, T)`$: in $`(y, T)`$ the
heat capacity would multiply $`dT/dt`$ and change along the step. $`T`$ follows
from the equation of state at every stage. The Jacobian is formed from the
derivatives in $`(y, T)`$ of §2.2.1 with

```math
\left. \frac{\partial T}{\partial y_j} \right|_e = - \frac{\partial e/\partial y_j}{\partial e/\partial T} , \qquad
\left. \frac{\partial T}{\partial e} \right|_y = \frac{1}{\partial e/\partial T} .
```

**Accuracy of the Jacobian.** The order of a Rosenbrock method holds only for the
exact $`J_f`$. This differs from Newton's method, where $`J`$ affects the
convergence but not the result. The energy row is therefore differenced to second
order (§5.2.2).

**Step size.** With an estimate of order $`h^3`$ the exponent in §3.1.2 is
$`-1/3`$:

```math
h_\mathrm{next} = h \times \min\left( 5, \frac{0.9}{\epsilon^{1/3}} \right)
\;\; (\epsilon \le 1), \qquad
h \times \max\left( 0.2, \min\left( 0.9, \frac{0.9}{\epsilon^{1/3}} \right) \right)
\;\; (\epsilon > 1) .
```

$`\epsilon`$ is the larger of the root mean square over the abundances and the error
of $`T`$ alone in units of $`r_{\mathrm{tol},T} T`$, so that the error of $`T`$ is
not averaged with those of the abundances.

### 5.1.3 Per-species sub-steps

This is the scheme of Anninos et al. (1997), as used for primordial gas at high
density by Yoshida et al. (2006, eqs. 41–43). The rate of every species is written
as creation minus destruction, $`dy_i/dt = C_i - D_i y_i`$, and the backward
difference is solved for one species at a time,

```math
y_i \leftarrow \frac{y_i + h\, C_i}{1 + h\, D_i}
\qquad \text{(Yoshida et al. 2006, eq. 41)},
```

with $`C_i`$ and $`D_i`$ computed from the latest abundances (a Gauss–Seidel
sweep). $`T`$ is fixed during the sweep; the energy then follows explicitly,

```math
e_1 = e_0 - h \left[ \Lambda_\mathrm{chem} + \Lambda_\mathrm{rad}(y, T_0) - \Gamma \right] .
```

The abundances stay non-negative without solving a linear system. The scheme has
no error estimate; the width of a sub-step is a fraction of the shortest of the
following times,

```math
h = \varepsilon_\mathrm{s} \min\left(
\frac{e}{|\Lambda_\mathrm{rad} - \Gamma|},\;
\frac{e}{|\Lambda_\mathrm{chem}|},\;
\frac{y_\mathrm{e}}{|\dot y_\mathrm{e}|},\;
\frac{y_\mathrm{H}}{|\dot y_\mathrm{H}|},\;
\frac{y_\mathrm{H_2}}{|\dot y_\mathrm{H_2}|} \right) ,
```

the last one only above $`\rho/m_\mathrm{p} = 10^7`$ cm⁻³. Yoshida et al. (2006,
eqs. 42–43) take the cooling time and the times of the electrons and of H, with a
factor of 0.1, and 0.01 above 10⁷ cm⁻³. ARCHE differs from these papers as
follows:

- all species, including H⁻ and H₂⁺, are advanced by the formula above; Anninos et
  al. (1997) take H⁻ and H₂⁺ at their equilibrium;
- each species is solved together with the later species of the sweep that feeds it
  most strongly, as a $`2 \times 2`$ system of the two backward differences. A fast
  exchange between two species, such as D⁺ + H ⇌ D + H⁺, otherwise violates the
  element totals in proportion to $`h`$ times the rate of the exchange;
- the reactions of the deuterated species are left out of the updates of H, H⁺ and
  H₂, and their effect on these three is added after the sweep;
- the electron abundance follows from charge neutrality, and the projection of
  Chapter 4 restores the element totals after every sub-step;
- the radiative and the chemical time are limited separately, so that a balance of
  heating and cooling does not lengthen the sub-step.

### 5.1.4 One checked step

The call is one backward Euler step over the whole of $`\Delta t`$, or several where
`ChemParams::internal_max_step` is smaller. There is no error estimate. If the
solution of a step fails or its projection is refused, the step is repeated with
$`h/4`$, as in §3.1.2, and the next step again covers the rest of the interval.
Afterwards the end state is compared with the input. If H₂, e⁻, HD or $`T`$ has changed
by more than a limit, or if the call cannot be completed (§3.2.3), the result is
discarded and the call is repeated with the default integrator. The check is
empirical: it measures how much the state changed, not the error.

---

## 5.2 Implementation

### 5.2.1 BDF

A call starts with backward Euler. BDF takes over when backward Euler has made
three attempts, at least one of them accepted, without finishing the interval; the
start and the end of its last accepted step are the first two points of the
history. Calls that need few steps therefore remain with backward Euler.

Table 5.3: constants of the BDF option (`solve/bdf.h`).

| Constant | Value | Meaning |
|---|---|---|
| `kHandoverAttempts` | 3 | attempts of backward Euler before the hand-over |
| `kTolFactor` | 0.1 | factor on $`r_\mathrm{tol}`$ and $`r_{\mathrm{tol},T}`$ in the BDF steps: step doubling keeps the better of its two solutions, the predictor estimate does not |
| `kGrowMax` | 2 | largest ratio of successive widths |
| `kSafety` | 0.9 | $`h_\mathrm{next}/h = 0.9\, \epsilon^{-1/(q+1)}`$, at least 0.2 |
| `kHold` | 1.2 | a ratio between 1 and this value is replaced by 1, so that the matrix can be reused |
| `kLuReuse` | 0.5 | the matrix is reused while $`g h`$ differs by at most this fraction from that at its factorization |
| `kKappa` | 0.3 | limit of the convergence test |
| `kMaxChord` | 3 | corrections per matrix |
| `kBeShrinkRun`, `kBeShrink` | 2, 0.1 | before the first accepted step, from the second refusal in a row by the error estimate, backward Euler shortens its step by this additional factor: it needs only one accepted step, and its error estimate can grow as the step shrinks |

**Order 1** is used for the first step, for the step after a failed Newton
iteration or projection, where
$`c_i < -a_\mathrm{tol}`$, and to repeat a step that crosses $`T_\mathrm{rad}`$
(§1.1.2).

**New matrix within a step.** If a correction is not finite, or if from the second
correction on the observed rate predicts that the test will not be met within the
corrections left ($`\delta_m \min(1, 1.5 c_m)\, c_m^{3-m} > 0.3`$ for correction
$`m`$ of 3), the matrix is built once at the current iterate. Up to three more
corrections follow, each accepted by the monotonicity test of §2.1.2 in the
weighted norm; only the first of them is damped. These converge at
$`\delta_m \le 0.3`$. If a solution that began with a reused matrix still fails, it
is repeated from the predictor with a new matrix. The rule for coverage kinks
(§2.1.5) applies.

**Back to backward Euler.** The rest of a call returns to backward Euler in the Saha
regime and after two failures in a row (Newton iteration or projection). With X-ray
ionization the option is not used, since its splitting does not fit a multistep
method.

**Returned rates.** A multistep step does not change $`e`$ by $`h`$ times its
end-state rate. The rates of the end state are scaled by a common factor so that the
change of $`e`$ is exact. Where the net rate is below $`10^{-3}`$ of the sum of the
magnitudes of its terms, or has the other sign, the difference goes into
$`\Lambda_\mathrm{chem}`$ instead.

`SolveStatus::bdf_handovers`, `bdf_steps`, `bdf_order1_steps`, `bdf_returns` and
`bdf_newton_evaluations` count the hand-over, the steps, the steps of order 1, the
return to backward Euler and the evaluations of the residual.

### 5.2.2 RODAS3

- **Jacobian.** Second-order differences in $`y_j`$ for the energy row, with the
  relative step $`10^{-5}`$: central where $`y_j`$ allows it, one-sided with three
  points otherwise. The derivatives $`\partial e/\partial y_j`$ use a step of
  $`10^{-4}`$ per H nucleus; the other parts are those of Table 2.1.
- **Negative abundances.** The method does not keep abundances non-negative. $`f`$ is
  evaluated at $`\max(y, 0)`$. A stage or an end state below
  $`-(a_\mathrm{tol} + r_\mathrm{tol} |y_i|)`$ refuses the attempt; a smaller negative
  value of the end state is set to 0.
- **Jumps of $`f`$.** The method is linearised at the start of the step and can stall
  in front of a temperature at which $`f`$ jumps (§1.1.4): the error estimate refuses
  every step across the jump, and the steps it accepts leave $`T`$ unchanged at its
  rounding. After three such cycles (`kRosStallCycles`) the rest of the call uses
  backward Euler; `SolveStatus::ros_be_attempts` counts its attempts.
- **Rates.** The rates of a step are the means of those at its start and its end. The
  difference to the exact change of $`e`$ goes into $`\Lambda_\mathrm{chem}`$: the net
  rate is exact, and its division among the terms is approximate.

### 5.2.3 Per-species sub-steps

- **Order of the sweep:** H, H⁺, He, He⁺, He²⁺, e⁻, H⁻, H₂⁺, H₂, then the other species
  without D, then D, D⁺, HD⁺, HD, D⁻ and the other species with D.
- $`\varepsilon_\mathrm{s}`$ is `ChemParams::substep_eps`, 0.05 by default.
- **Density limit:** above $`\rho/m_\mathrm{p} = 10^{14}`$ cm⁻³
  (`substep_max_n_nuclei`) the call uses the default integrator.
- An absent species has no destruction frequency $`D_i`$ from its rate; it is
  computed at $`y_i = 10^{-30}`$.

### 5.2.4 One checked step

Table 5.4: limits of the change over a call, in dex
($`\lvert \Delta \log_{10} \rvert`$).

| Quantity | Limit | Parameter |
|---|---|---|
| $`y_\mathrm{H_2}`$, $`y_\mathrm{e}`$ | 0.05 | `check_dlog_y` |
| $`y_\mathrm{HD}`$ | 0.025 | `check_dlog_y_HD` |
| $`T`$, where the larger of the two values is at least 1000 K (`check_T_min`) | 0.005 | `check_dlog_T` |
| $`T`$ below that | 0.02 | `check_dlog_T_cold` |

An abundance below $`10^{-14}`$ is replaced by that value before the comparison.
`SolveStatus::check_fallbacks` tells whether the call was repeated, and
`check_fallbacks_failed` whether a failure was the cause.

---

## References

- Anninos P., Zhang Y., Abel T., Norman M. L., 1997, New Astron., 2, 209
- Bolley C., Crouzeix M., 1978, RAIRO Anal. Numér., 12, 237
- Emmrich E., 2005, J. Appl. Math. Comput., 19, 33
- Hairer E., Wanner G., 1991, Solving Ordinary Differential Equations II. Springer
- Radhakrishnan K., Hindmarsh A. C., 1993, NASA RP-1327
- Sandu A. et al., 1997, Atmos. Environ., 31, 3459
- Sandu A., Sander R., 2006, Atmos. Chem. Phys., 6, 187
- Yoshida N., Omukai K., Hernquist L., Abel T., 2006, ApJ, 652, 6

Full entries are in [references.md](references.md).
