[← 5. Optional integrators](05_optional_integrators.md) · [Contents](README.md) · [References →](references.md)

# 6. Auxiliary solvers

The evaluation of the step equations itself contains root finds, interpolations
and quadratures. This chapter lists the main ones with their methods and stopping
rules.
The equations they solve, their ranges and their failure behaviour are described
in the physics chapters named in the tables.

---

## 6.1 Method

Table 6.1: root finds.

| Problem | Method | Stop | Code | Physics |
|---|---|---|---|---|
| $`T`$ from the internal energy $`e`$ | secant iteration on $`\ln e(e^L) - \ln e`$ in $`L = \ln T`$; bisection where it fails | $`\lvert \delta L \rvert \le 10^{-14}`$ | `thermo/eos.cc` | [§2.2.1](../physics/02_thermodynamics.md) |
| Saha composition: $`y_\mathrm{e}`$, $`y_\mathrm{H}`$ and, with metals, $`y_\mathrm{C}`$, $`y_\mathrm{O}`$ | Newton iteration in $`\ln y`$ | $`\sum_j \lvert f_j / y_j \rvert \le 10^{-10}`$, or $`\lvert \delta \ln y \rvert \le 10^{-12}`$ | `core/saha_newton.h` | [§8.2.4](../physics/08_saha_equilibrium.md) |
| $`T`$ of a step, at fixed $`T`$ of the abundances or in the Saha regime | false position, Illinois variant; secant within the bracket in the Saha regime (§1.1.3) | relative width $`10^{-14}`$ | `solve/integrator.h` | [§8.2.3](../physics/08_saha_equilibrium.md) |
| dust temperature with the continuum depth | bracket in steps of 1 %, then false position, Illinois variant | relative width $`10^{-12}`$ | `cooling/grain.h` | [§6.2.4](../physics/06_cooling_heating.md) |
| escape probabilities of the C II, C I and O I lines | Newton iteration, 1 or 3 unknowns | $`\lvert \delta\beta \rvert \le 10^{-12}`$, or a relative limit that is relaxed with the number of iterations | `cooling/cooling_molecular.h` | [§6.2.3](../physics/06_cooling_heating.md) |
| level populations of H, $`n`$ = 1–5, with the escape of the lines | fixed-point iteration; each pass solves a linear system (§2.2.3) | relative change $`< 10^{-7}`$ | `kinetics/hydrogen_excitation.h` | [§3.1.2](../physics/03_primordial_network.md) |

Table 6.2: interpolation.

| Quantity | Method | Code | Physics |
|---|---|---|---|
| partition functions, 32-point tables | cubic spline of $`\log_{10} z`$ in $`\log_{10} T`$ with not-a-knot end conditions | `kinetics/partition_function.h` | [§2.2.2](../physics/02_thermodynamics.md) |
| partition functions, numeric tables | linear in $`T`$ | `kinetics/partition_function.h` | [§2.2.2](../physics/02_thermodynamics.md) |
| gas opacity table | bilinear in $`T/10^6\,\mathrm{K}`$ and $`\log_{10} R`$ | `kinetics/rates.h` | [§6.2.5](../physics/06_cooling_heating.md) |
| Planck functions of the mean gas opacity | $`\log`$ of the function linear in $`\log_{10} T`$, spacing 0.002 dex | `cooling/gas_opacity.h` | [§6.1.7](../physics/06_cooling_heating.md) |
| CO, OH and H₂O cooling tables | bilinear in $`\log_{10} T`$ and $`\log_{10} \tilde N`$ | `cooling/cooling_molecular.h` | [§6.2.2](../physics/06_cooling_heating.md) |
| momentum-transfer rate coefficients | linear in $`(\log T, \log\langle\sigma v\rangle)`$ | `mt_rate` | [§9.3.2](../physics/09_magnetic_diffusivity.md) |

Table 6.3: averages and quadrature.

| Quantity | Method | Physics |
|---|---|---|
| Rosseland mean of the gas opacity | trapezoidal rule on 64 nodes in $`\ln x`$, $`x = h\nu/k_\mathrm{B}T`$ | [§6.1.7](../physics/06_cooling_heating.md) |
| Planck functions of the gas opacity, tabulated | the same rule on 1024 nodes from 10 K to $`5\times10^5`$ K and on 64 nodes below 10 K and above $`10^6`$ K, blended between; H bound-free in closed form; H⁻ bound-free by Gauss–Legendre panels from its edge | [§6.1.7](../physics/06_cooling_heating.md) |
| averages over the grain sizes | bins of equal width in $`\ln a`$, 15 and 5 in the two segments of the size distribution | [§5.1.1](../physics/05_grains.md) |
| tables of the momentum-transfer rate coefficients | trapezoidal rule in $`\ln E`$ on 40001 points, made when the tables were built | [§9.3.2](../physics/09_magnetic_diffusivity.md) |

---

## 6.2 Implementation

- **Newton iteration in $`\ln y`$.** Every iterate is positive without a floor. A
  step is limited to $`\max \lvert \delta \ln y \rvert \le 2`$ and halved while the
  balances are not finite. The matrix is formed by forward differences with the
  step $`10^{-7}`$ in $`\ln y`$.
- **False position.** The searches that use the Illinois variant (Dowell &
  Jarratt 1971, §2) keep the root bracketed, so they converge also where the
  derivative jumps. A new point that rounding puts on or outside the bracket is
  replaced by the midpoint.
- **Escape probabilities.** An optically thick line has a root near zero, where a
  relative criterion alone cannot be met; hence the absolute limit. The cooling is
  proportional to $`\beta`$, so the error left is at most $`10^{-12}`$ of the
  optically thin cooling.
- **Level populations of H.** The escape probabilities of the lines depend on the
  populations. From the sixth iteration on, the next iterate is the average of the last
  one and the new populations. Without convergence after 120 iterations the populations
  are returned as NaN, so that the integrator refuses the step.
- **Cubic spline.** The second derivatives at the nodes solve a tridiagonal system,
  by elimination without pivoting (the Thomas algorithm). The not-a-knot condition
  makes the third derivative continuous at the second and at the last-but-one node,
  which eliminates the two unknowns at the ends. The coefficients are computed
  once.

---

## References

- Dowell M., Jarratt P., 1971, BIT, 11, 168

Full entries are in [references.md](references.md).
