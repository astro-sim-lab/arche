[← Contents](README.md) · [Contents](README.md) · [2. Newton iteration and linear systems →](02_newton_and_linear.md)

# 1. Implicit step

This chapter gives the equations that one step of the default integrator solves.
The unknowns are all abundances and the temperature at the end of the step,
solved together. The source code is in `solve/integrator.h`: `evaluate` computes
the residual, `be_step` solves one step, `saha_step` one step in the Saha regime.

Notation local to this chapter: a superscript 0 and the index 0 mark the start of
the step, no mark its end; $`\Lambda_\mathrm{rad}`$ is the sum of the line and the
continuum cooling, $`\Lambda_\mathrm{chem}`$ the chemical cooling and
$`\Gamma`$ the ionization heating by cosmic rays (and radioactive elements), all
per unit mass [erg g⁻¹ s⁻¹]; $`T_\mathrm{rad}`$ is the temperature of the
background radiation; $`G(T)`$ is the residual of the energy equation with the
abundances solved at $`T`$.

---

## 1.1 Method

### 1.1.1 Backward Euler for the abundances and the energy

A step of width $`h`$ from $`(y^0, T_0)`$ solves $`F(y, \tau) = 0`$ with
$`\tau = T/T_0`$ and

```math
F_i = y_i - y_i^0 - h\, r_i(y, T) \qquad (i = 1, \dots, N),
```

```math
F_{N+1} = \frac{1}{e_0} \left\{ e(y, T) - e_0
 + h \left[ \Lambda_\mathrm{chem}
 + \tfrac{1}{2} \left( \Lambda_\mathrm{rad}(y^0, T_0) + \Lambda_\mathrm{rad}(y, T) \right)
 - \Gamma \right] \right\} .
```

Every row is dimensionless, and so is every unknown. The rates $`r_i`$, the
chemical cooling and the heating are taken at the end of the step (backward
Euler). Only the radiative cooling is the mean of its values at the two ends
(trapezoidal rule): the forms with the start value alone and with the end value
alone err in opposite directions, and the mean cancels the leading error of the
two.

Everything the right-hand side depends on is evaluated at the current iterate:
the rate coefficients, the mean molecular weight, the grain temperature, the
continuum depth and the escape probabilities of the lines. The solution
therefore does not depend on values left from an earlier step, except for the
starting points of the inner iterations.

$`\Lambda_\mathrm{chem}`$ reads the change $`y - y^0`$ of the abundances over the
step ([physics, §6.1.8](../physics/06_cooling_heating.md)). Two processes change
the abundances without being part of the change it reads:

- **Lyman–Werner channels.** The dissociation of H₂ and HD and the detachment of
  H⁻ are first-order sinks in $`r_i`$, applied at fixed $`e`$
  ([physics, §7.2.1](../physics/07_external_irradiation.md)).
- **Release of evaporating grains.** It enters $`F_i`$ as a constant source plus
  first-order sinks of the grain species
  ([physics, §5.1.4](../physics/05_grains.md)).

### 1.1.2 Stability, and the radiative term across $`T_\mathrm{rad}`$

A method is L-stable if its amplification factor $`R(z)`$ for
$`x' = \lambda x`$, $`z = h\lambda`$, satisfies $`|R| \le 1`$ for
$`\mathrm{Re}\, z \le 0`$ and $`R \to 0`$ as $`z \to -\infty`$ (Sandu et al.
1997, Appendix). Fast modes then relax in one step, whatever its width. The two
rules used here have

```math
R_\mathrm{BE}(z) = \frac{1}{1 - z} \;\to\; 0, \qquad
R_\mathrm{mean}(z) = \frac{1 + z/2}{1 - z/2} \;\to\; -1 .
```

The mean is stable but not L-stable. Where the radiative term is stiff, its end
state solves $`\Lambda_\mathrm{rad}(T) = -\Lambda_\mathrm{rad}(T_0)`$ and lies on
the other side of the equilibrium. This matters at $`T_\mathrm{rad}`$. All
radiative terms but Ly α vanish at $`T = T_\mathrm{rad}`$ and have the sign of
$`T - T_\mathrm{rad}`$, so radiation alone moves $`T`$ towards
$`T_\mathrm{rad}`$ and never across it. Let $`\Lambda_\mathrm{rad}`$ be linear in
$`T`$ on each side of $`T_\mathrm{rad}`$, with the slope $`s_0`$ on the side of the
start and $`s_1`$ on the other side. The energy equation with the radiative term
alone then gives, for a step that crosses,

```math
T - T_\mathrm{rad} = \frac{1 - a_0}{1 + a_1} \left( T_0 - T_\mathrm{rad} \right) ,
\qquad
a_i = \frac{h\, s_i}{2\, \partial e / \partial T} .
```

The step crosses where $`a_0 > 1`$. The estimate of step doubling
([§3.1](03_step_control.md)) compares it with two steps of half the width, and
refuses only a part of the crossings:

- Stiff on both sides ($`a_0, a_1 \gg 1`$): the end is at $`-s_0/s_1`$ times the
  distance of the start, for every $`h`$. The second half step crosses again and
  returns to the side of the start, so the two results differ by more than the
  crossing.
- Stiff on the side of the start only ($`a_0 \gg 1 \gg a_1`$): the end is at
  $`-a_0`$ times the distance of the start, and the half steps go half as far.
- In both cases a crossing small enough for the tolerance is accepted. A large one is
  accepted where $`\Lambda_\mathrm{rad}`$ is flat just beyond $`T_\mathrm{rad}`$
  and steep further away, for the widths at which both results stop at the steep
  part. The grain energy balance `tgas_field`
  ([parameters](../parameters.md#grain-energy-balance-metal_grain_balance)) can
  have this form once the continuum is optically thick; the default,
  `emitter_field`, has no such change of slope at $`T_\mathrm{rad}`$.

![Overshoot of the background temperature by the mean of the radiative term](../img/numerics/fig1_1.svg)

Figure 1.1: a radiative term that is stiff on both sides of $`T_\mathrm{rad}`$. Left: the mean
ends where $`\Lambda_\mathrm{rad}`$ has the opposite value of the start. Right: the same in
time; the exact solution relaxes to $`T_\mathrm{rad}`$.

A step that starts on one side of $`T_\mathrm{rad}`$ and ends on the other is
therefore solved again with $`\Lambda_\mathrm{rad}(y, T)`$ in place of the mean.
Backward Euler cannot cross: with $`\Lambda_\mathrm{rad}(T_\mathrm{rad}) = 0`$ and
$`e`$ increasing in $`T`$, the radiative part of $`F_{N+1} = 0`$ has its root on
the side of the start. Chemical heat and ionization heating may still carry
$`T`$ across.

Ly α has no background term and is positive at $`T_\mathrm{rad}`$, but its factor
$`e^{-1.18348\times10^5\,\mathrm{K}/T}`$ is $`7\times10^{-18}`$ at 3000 K and smaller
below, so for $`T_\mathrm{rad} \lesssim 3\times10^3`$ K it is treated with the
other lines.

<!-- omukai2005 disabled:
The grain cooling with the option `omukai2005`
([parameters](../parameters.md#grain-energy-balance-metal_grain_balance)) does not
vanish at $`T_\mathrm{rad}`$ either: a remainder of the background radiation heats
the gas there, so radiation may carry $`T`$ across.
-->

The rule tests only $`T_\mathrm{rad}`$. Where heating puts the equilibrium of the
step above $`T_\mathrm{rad}`$, the mean can overshoot that equilibrium without
crossing $`T_\mathrm{rad}`$. This is an error of $`T`$ within the bound
$`T \ge T_\mathrm{rad}`$ of radiation alone. The kinetic steps of RODAS3 and of the
per-species method (§5.1.2, §5.1.3) do not apply the rule.

### 1.1.3 Fallback: species at fixed temperature

The coupled Newton iteration can fail, in particular where a rate changes
abruptly with $`T`$. The step is then split into two nested problems. For a trial
temperature $`T`$, the abundances solve

```math
y_i - y_i^0 - h\, r_i(y, T) = 0 \qquad (i = 1, \dots, N),
```

and the energy equation becomes one equation for $`T`$,

```math
G(T) \equiv F_{N+1}\!\left( y(T), T \right) = 0 .
```

$`G`$ is bracketed and then solved by the Illinois variant of false position
(Dowell & Jarratt 1971, §2). From a bracket $`[T_a, T_b]`$ with
$`G_a G_b < 0`$ the next point is

```math
T_c = \frac{T_a G_b - T_b G_a}{G_b - G_a} .
```

$`T_c`$ replaces the end whose $`G`$ has the same sign. When the same end is
replaced twice in succession, $`G`$ of the end that stays is halved in the
formula. Plain false position keeps one end for ever where $`G`$ is convex or
concave, and converges linearly; the halving restores fast convergence, of third
order per three evaluations (Dowell & Jarratt 1971, §2), and the root stays
bracketed.

In the Saha regime the bracket is closed by secant steps through the last two
points instead (the false-position point where the secant leaves the bracket).
A new point is kept at least $`0.6 \times 10^{-14} \max(T_a, T_b)`$ inside the
bracket, so that a secant that has reached the root crosses it, and the bracket
is bisected when three steps in succession have not halved its width.

### 1.1.4 A jump of the right-hand side

Some rate laws change at a fixed temperature $`T_*`$ (fits switched piecewise,
channels cut off). $`G`$ may then change sign at $`T_*`$ without a root: the
right-hand side below $`T_*`$ heats the gas to $`T_*`$, and the one above cools
it back. The bracket closes on $`T_*`$ with residuals $`G_a`$ and $`G_b`$ of
opposite sign and finite size at its ends. The step then ends at $`T_*`$ with a
convex combination of the two one-sided solutions,

```math
y = (1 - w)\, y_a + w\, y_b, \qquad w = \frac{G_a}{G_a - G_b} \in (0, 1),
```

and the same combination of their rates. At fixed $`T`$, $`e`$ is linear in
$`y`$, and so is the step's energy balance in the combined rates; hence
$`(1-w) G_a + w G_b = 0`$, and the energy equation holds. The elements and the
charge, which both solutions keep, are linear too and are kept.

$`w`$ is the fraction of the step spent under the right-hand side of end $`b`$.

![A jump of the residual at a temperature and the convex combination](../img/numerics/fig1_2.svg)

Figure 1.2: a jump of the right-hand side at $`T_*`$. The step is divided between the two
sides so that the energy equation holds.

This is the discrete form of the motion along a surface at which the right-hand
side of a differential equation is discontinuous and attracts from both sides:
there the velocity is a convex combination of the two one-sided velocities,
chosen tangent to the surface (Dieci, Elia & Lopez 2013, eqs. 3–6, following
Filippov 1988).

### 1.1.5 Saha regime

In the Saha regime the abundances are the equilibrium composition
$`y^\mathrm{S}(T)`$ with the element totals of the step's start, and the same
energy equation is solved for $`T`$ alone, by the bracketed root of §1.1.3 with
$`y(T) = y^\mathrm{S}(T)`$. The rule at $`T_\mathrm{rad}`$ applies as in §1.1.2.
The equilibrium and the choice of the regime are described in
[physics, Chapter 8](../physics/08_saha_equilibrium.md).

---

## 1.2 Implementation

### 1.2.1 Order of the solvers

`be_step` tries, in this order:

1. the coupled Newton iteration of Chapter 2, from the starting point the driver
   gives it (§3.2.1);
2. the same from the start state $`(y^0, T_0)`$, if a different starting point was
   given;
3. the fallback at fixed temperature (`fixed_T_step`).

If all fail, the attempt is refused and repeated with a shorter step (Chapter 3).
A solution that crosses $`T_\mathrm{rad}`$ is solved again by the same sequence
with the radiative term at the end state. If that fails, the attempt is refused:
the solution with the mean lies across $`T_\mathrm{rad}`$ and is not used.
`SolveStatus::trad_resolves` and `trad_resolve_failures` count these solutions
and their failures; `temperature_iterations` counts the fallbacks.

### 1.2.2 The bracketed temperature

Table 1.1: constants of the temperature root (`bracketed_T_step`).

| Quantity | Value |
|---|---|
| first trial | $`T_0`$, or an estimate of the end temperature from the last step |
| search for a bracket from $`T_0`$ | $`T`$ × 0.8 if $`G > 0`$, × 1.25 if $`G < 0`$, at most 60 times |
| search from an estimate | relative steps $`r_{\mathrm{tol},T}`$, 4 $`r_{\mathrm{tol},T}`$, … below 0.25, then as above |
| search in the Saha regime, from $`T_0`$ or an estimate | relative steps $`r`$, 4 $`r`$, … below 0.25, then as above; $`r = \lvert G \rvert`$ of the first trial, held within $`7.5 \times 10^{-15}`$ and 0.2 |
| end of the iteration (`kRootRelTol`) | $`\lvert T_a - T_b \rvert \le 10^{-14} \max(T_a, T_b)`$ |
| iterations | at most 400; an open bracket refuses the attempt |
| jump (`kJumpResidual`) | $`\lvert G \rvert > 10^{-10}`$ at both ends, with opposite sign |

The bracket is closed to the rounding of $`T`$ because the residual left at the
end is moved into $`\Lambda_\mathrm{chem}`$ (§1.2.3): in the Saha regime the
composition depends so steeply on $`T`$ that a wider bracket would leave an
error that accumulates from call to call. A trial point that rounding puts
outside the bracket is replaced by its midpoint. The first new point never
halves a residual.

The abundances at a trial temperature are solved by an undamped Newton iteration
(`species_at_T`), started from the abundances at the previous trial temperature,
with the convergence criterion of §2.1.4.

### 1.2.3 Energy returned by a step

The host applies $`e \leftarrow e - \Delta t\, \Lambda_\mathrm{net}`$ and computes
$`T`$ from $`e`$ and the returned abundances. For this to give the end state of
the integration, the residual of the energy equation that is left at convergence
is moved into $`\Lambda_\mathrm{chem}`$:

```math
\Lambda_\mathrm{chem} \leftarrow \Lambda_\mathrm{chem} - \frac{e_0}{h} F_{N+1} ,
```

so that $`e_0 - h \Lambda_\mathrm{net} = e(y, T)`$ holds to rounding.

---

## References

- Dieci L., Elia C., Lopez L., 2013, J. Differ. Equ., 254, 1800
- Dowell M., Jarratt P., 1971, BIT, 11, 168
- Filippov A. F., 1988, Differential Equations with Discontinuous Righthand Sides. Kluwer
- Sandu A. et al., 1997, Atmos. Environ., 31, 3459

Full entries are in [references.md](references.md).
