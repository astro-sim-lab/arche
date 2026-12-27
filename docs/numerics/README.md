[1. Implicit step →](01_implicit_step.md)

# Numerical methods of ARCHE

This document describes how ARCHE solves the equations of its physical model:
the discretisation in time, the Newton iteration, the linear systems, the
control of the step size and the conservation of the elements and the charge.
The equations themselves, with the sources of the rate coefficients and the
cooling functions, are in [`docs/physics/`](../physics/README.md); how to call
the library is in the [API reference](../api_reference.md).

Each method is stated in the form the code uses, with the source it is taken
from, cited down to the section or equation number, and with the points in
which the code departs from that source. A method without a citation is
ARCHE's own; the text then gives its derivation.

---

## 1. Chapters

| Chapter | Topic |
|---|---|
| [1. Implicit step](01_implicit_step.md) | the discretised equations of the abundances and the internal energy, the radiative term across $`T_\mathrm{rad}`$, the fallback at fixed temperature |
| [2. Newton iteration and linear systems](02_newton_and_linear.md) | Newton matrix, damping, convergence; every linear system of the code with its size and its solver |
| [3. Error control and step size](03_step_control.md) | step doubling, the step size, what the tolerances bound |
| [4. Conservation and operator splitting](04_conservation.md) | projection onto the element and charge totals, the photoprocesses split from the step |
| [5. Optional integrators](05_optional_integrators.md) | BDF2, RODAS3, per-species sub-steps, one checked step |
| [6. Auxiliary solvers](06_auxiliary_solvers.md) | root finds, interpolation and quadrature inside the physical model |
| [References](references.md) | bibliography |

---

## 2. The problem

At fixed density, one call of `chem_full_step` advances the abundances
$`y_i`$ of $`N`$ species and the specific internal energy $`e`$ over an interval
$`\Delta t`$:

```math
\frac{dy_i}{dt} = r_i(y, T), \qquad
\frac{de}{dt} = -\Lambda_\mathrm{net}(y, T), \qquad
e = e(y, T).
```

$`r_i`$ is the net rate of species $`i`$ from all reactions,
$`\Lambda_\mathrm{net}`$ the net cooling rate per unit mass, and $`e(y, T)`$ the
equation of state ([physics, Chapter 2](../physics/02_thermodynamics.md)). The
compression work is not part of the call; the caller applies it.

The system is stiff: its time scales, from fast ion–molecule reactions to the
evolution of the gas, differ by many orders of magnitude, and an explicit method
would have to follow the shortest of them. The default integrator is therefore
implicit, the backward Euler method with an error estimate.

## 3. One call

![Flow chart of one call of chem_full_step](../img/numerics/fig0_1.svg)

Figure 0.1: one call of `chem_full_step` with the default integrator.

1. The inputs are checked. An invalid value throws `std::invalid_argument`; a
   small net charge of the input is removed ([Chapter 4](04_conservation.md),
   §4.2.4).
2. The first step size is $`\Delta t`$, or the size the previous call of the same
   cell ended with ([Chapter 3](03_step_control.md), §3.2.2).
3. An attempt of width $`h`$ solves the equations once with $`h`$ and twice with
   $`h/2`$ ([Chapter 1](01_implicit_step.md)). Each solution is a Newton
   iteration on all abundances and the temperature together
   ([Chapter 2](02_newton_and_linear.md)). Above the threshold density of the
   Saha regime the composition is the equilibrium at $`T`$, and $`T`$ is the only
   unknown ([physics, Chapter 8](../physics/08_saha_equilibrium.md)).
4. The difference of the two solutions is the error estimate. It accepts or
   refuses the attempt and sets the next $`h`$ ([Chapter 3](03_step_control.md)).
5. The accepted abundances are projected onto the element totals and zero net
   charge, and the photoprocesses that are not part of the step are applied
   ([Chapter 4](04_conservation.md)).
6. Steps 3–5 repeat until $`\Delta t`$ is covered. The call returns the abundances
   and the rates averaged over $`\Delta t`$. If the interval cannot be covered, the
   cell is left as it was and `solver_failed` is set.

`ChemParams::solver` and `ChemParams::integrator` replace item 3, or part of it,
by another method ([Chapter 5](05_optional_integrators.md)).

---

## 4. Notation

The symbols of the physical model keep the meaning of
[physics, §4](../physics/README.md#4-notation-and-units), except that the
specific internal energy is written $`e`$ here. Quantities without a unit are
dimensionless.

| Symbol | Meaning | Unit |
|---|---|---|
| $`N`$ | number of species, 23, 15, 95 and 44 for `Nakauchi2019`, `Nakauchi2019_Minimal`, `Nakauchi2021` and `Nakauchi2021_Minimal` | |
| $`y_i`$ | abundance of species $`i`$ per H nucleus | |
| $`e`$ | specific internal energy | erg g⁻¹ |
| $`T_0`$, $`y^0`$, $`e_0`$ | state at the start of a step | K, –, erg g⁻¹ |
| $`\tau = T/T_0`$ | scaled temperature, the unknown of the Newton iteration | |
| $`x = (y, \tau)`$ | the $`N + 1`$ unknowns of a step | |
| $`h`$ | width of a step | s |
| $`\Delta t`$ | interval of one call (`dt`) | s |
| $`r_i`$ | net rate of species $`i`$ | s⁻¹ |
| $`J = \partial r / \partial y`$ | Jacobian of the rates | s⁻¹ |
| $`F(x)`$ | residual of the step equations | |
| $`A = \partial F/\partial x`$ | Newton matrix | |
| $`a_\mathrm{tol}`$, $`r_\mathrm{tol}`$, $`r_{\mathrm{tol},T}`$ | tolerances `atol`, `rtol`, `rtol_T` of `ChemParams` | |

The weighted norm of a difference $`(\delta y, \delta T)`$ between two states
$`a`$ and $`b`$ is

```math
\lVert (\delta y, \delta T) \rVert_w = \left\{ \frac{1}{N+1} \left[
\sum_{i=1}^{N} \left( \frac{\delta y_i}{a_\mathrm{tol} + r_\mathrm{tol} \max(|y_i^a|, |y_i^b|)} \right)^2
+ \left( \frac{\delta T}{r_{\mathrm{tol},T} \max(T^a, T^b)} \right)^2 \right] \right\}^{1/2} .
```

It is the root mean square of the LSODE code with one relative and one absolute
tolerance (Radhakrishnan & Hindmarsh 1993, eqs. 2.90–2.91), except that the
larger of the two states sets the weight, and that $`T`$ has no absolute
tolerance. A value of 1 means that the components differ by their tolerances on
average; a single component may differ by more.

---

Citations give the author, the year and the section or equation number. Full
entries are in [references.md](references.md).
The figures are schematic; `tools/python/plot_numerics_figures.py` draws them.
