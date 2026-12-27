[← 2. Newton iteration and linear systems](02_newton_and_linear.md) · [Contents](README.md) · [4. Conservation and operator splitting →](04_conservation.md)

# 3. Error control and step size

One call covers its interval $`\Delta t`$ with internal steps whose width follows
an estimate of the local error. This chapter gives the estimate, the rule for the
step size, and what the tolerances do and do not bound. The source code is the
function `chem_integrate_adaptive` in `solve/chemistry.h`; the quantities shared
with the BDF option are in `solve/interval.h`.

Notation local to this chapter: $`a`$ is the solution of one step of width $`h`$,
$`b`$ that of two steps of $`h/2`$ from the same start; $`\epsilon`$ is the error
estimate in units of the tolerances; $`p`$ is the order of a method, whose local
error is of order $`h^{p+1}`$.

---

## 3.1 Method

### 3.1.1 Step doubling

Every attempt solves one step of width $`h`$ and two steps of width $`h/2`$. The
local error of backward Euler ($`p = 1`$) is $`C h^2`$ to leading order, with
$`C`$ depending on the solution, so that

```math
a = y(t + h) + C h^2 + O(h^3), \qquad
b = y(t + h) + 2\, C \left( \tfrac{h}{2} \right)^2 + O(h^3)
  = y(t + h) + \tfrac{1}{2}\, C h^2 + O(h^3) .
```

The difference $`a - b = \tfrac{1}{2} C h^2`$ equals the error of $`b`$. The
attempt is accepted if

```math
\epsilon = \lVert b - a \rVert_w \le 1 ,
```

with the weighted norm of the [README](README.md), §4, over all abundances and
$`T`$, and $`b`$ is kept.

Where a species relaxes in a time much shorter than $`h`$, both solutions end near
its quasi-steady state, because backward Euler is L-stable (§1.1.2). The estimate
is then small, as the true error is.

![One step and two half steps of backward Euler](../img/numerics/fig3_1.svg)

Figure 3.1: step doubling for $`dy/dt = -y/t_\mathrm{relax}`$ with
$`h = 0.9\, t_\mathrm{relax}`$. The estimate $`a - b`$ and the error of $`b`$ are equal to leading order in $`h`$.

The combination $`2b - a`$ would be of second order. It is not used: it can be
negative, and no linear one-step method of order 2 or higher keeps every solution
non-negative for all step sizes (Bolley & Crouzeix 1978, Theorem 1). Backward
Euler does for linear production and decay.

### 3.1.2 Step size

Since $`\epsilon \propto h^{p+1} = h^2`$, the width that would give
$`\epsilon = 1`$ is $`h\, \epsilon^{-1/2}`$. The next width is the usual
prediction with a safety factor and bounds (Sandu et al. 1997, §3.3),

```math
h_\mathrm{next} = h \times \min\left( 5, \frac{0.9}{\sqrt{\epsilon}} \right)
\quad (\epsilon \le 1), \qquad
h_\mathrm{next} = h \times \max\left( 0.2, \min\left( 0.9, \frac{0.9}{\sqrt{\epsilon}} \right) \right)
\quad (\epsilon > 1) .
```

Sandu et al. (1997) bound the change by 10 and 0.1. An attempt that was refused for
any other reason, namely a failed Newton iteration, a refused projection
(§4.2.2) or an error estimate that is not finite, is repeated with $`h/4`$.

### 3.1.3 What the tolerances bound

The tolerances bound the **local** error, that of one internal step, and as a root
mean square over the $`N + 1`$ unknowns. They do not bound the error of the
result of a call.

With $`\epsilon \approx 1`$ in every step, $`h \propto r_\mathrm{tol}^{1/2}`$, so
the number of steps grows as $`r_\mathrm{tol}^{-1/2}`$. Each step adds an error
of order $`r_\mathrm{tol}`$, and the sum over a call falls only as

```math
r_\mathrm{tol}^{-1/2} \times r_\mathrm{tol} = r_\mathrm{tol}^{1/2} .
```

A tolerance smaller by a factor 100 therefore reduces the error of a call by
about 10, at 10 times the number of steps. The
[API reference, §8](../api_reference.md#8-what-chem_full_step_-does-internally)
describes how to check the convergence of a calculation.

---

## 3.2 Implementation

### 3.2.1 Starting points of the iterations

The three solutions of an attempt share their work where that does not change
the equations:

- the full step and the first half step start from the state at the start of the
  step;
- the second half step starts from the end of the full step, which has the same
  end time, and with the matrix factorized in the first half step, which has the
  same width;
- a temperature root (§1.1.3) starts from an estimate: the full step from the
  trend of the last accepted step, the first half step from the middle of the
  start and the end of the full step, the second from the end of the full step.

### 3.2.2 First step

The first width is $`\Delta t`$, or `ChemParams::internal_max_step` if that is
smaller. If the cell holds the width that the control proposed at the end of its
last call (`ChemCell::step_hint`), the smaller of the two is taken, provided that
$`n_\mathrm{H}`$, $`T`$, the ionization rate, $`J_{21}`$ and the continuum column
have each changed by at most 10 % since (`kStepHintMaxChange`). A width that was
cut by the end of the interval does not replace the proposal of the control.

### 3.2.3 Constants and limits

Table 3.1: step-size control.

| Quantity | Value |
|---|---|
| tolerances | $`r_\mathrm{tol} = r_{\mathrm{tol},T} = 10^{-4}`$, $`a_\mathrm{tol} = 10^{-14}`$ per H nucleus (`ChemParams`) |
| safety factor (`kSafety`) | 0.9 |
| largest growth, largest reduction (`kGrowMax`, `kShrinkMin`) | 5, 0.2 |
| after a failure (`kShrinkFail`) | 0.25 |
| smallest $`\epsilon`$ in the formula for the next width | $`10^{-10}`$ |
| end of the interval | less than $`h_\mathrm{min} = 8 \times 2^{-52}\, \Delta t`$ remains |
| attempts per call (`internal_max_steps`) | $`10^5`$ |

The error control may take $`h`$ below $`h_\mathrm{min}`$, since a stiff start can
need first steps many orders of magnitude shorter than $`\Delta t`$. A step that
failures have shortened below $`h_\mathrm{min}`$ ends the call: a cause that does not
disappear with $`h`$ lies in the state and not in the step. A call ends with
`solver_failed` and the reason in `SolveStatus::reason`; the cell is then
restored to its input.

$`a_\mathrm{tol}`$ is the same for all species. Below it an abundance is not
controlled: the integration may not follow a species that grows from far below
$`a_\mathrm{tol}`$.

### 3.2.4 Returned rates

The rates of an accepted step are the means of its two half steps, and those of a
call the means of its steps, weighted with their widths. With §1.2.3,

```math
e(\Delta t) = e(0) - \Delta t\, \langle \Lambda_\mathrm{net} \rangle ,
```

so the host's update with the returned $`\Lambda_\mathrm{net}`$ gives the internal
energy at the end of the integration. The call returns the input temperature
unchanged; the host computes the new one from its energy.

---

## References

- Bolley C., Crouzeix M., 1978, RAIRO Anal. Numér., 12, 237
- Sandu A. et al., 1997, Atmos. Environ., 31, 3459

Full entries are in [references.md](references.md).
