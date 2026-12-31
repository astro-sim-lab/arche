[← 1. Implicit step](01_implicit_step.md) · [Contents](README.md) · [3. Error control and step size →](03_step_control.md)

# 2. Newton iteration and linear systems

The step equations of Chapter 1 are $`N + 1`$ nonlinear equations. They are solved
by a damped Newton iteration, whose linear systems are solved directly, by an LU
factorization of the dense matrix. The source code is in `solve/integrator.h`
(`coupled_step`, `assemble_newton_matrix`, `DenseLU`). §2.2.3 lists every linear
system of the code with its solver. Figure 2.3 shows the whole iteration.

Notation local to this chapter: $`d`$ is a Newton correction of $`x = (y, \tau)`$;
$`\bar d`$ the correction computed at a trial point with the matrix of the last
iterate; $`\alpha`$ the damping factor; $`M`$ the size of a linear system;
$`\lVert\cdot\rVert_2`$ the Euclidean norm of $`(y, \tau)`$ and
$`\lVert\cdot\rVert_w`$ the weighted norm of the [README](README.md), §4.

---

## 2.1 Method

### 2.1.1 Newton correction

At an iterate $`x`$ the full correction $`d`$ solves

```math
A\, d = -F(x), \qquad A = \frac{\partial F}{\partial x} =
\begin{pmatrix}
I - h J & -h\, T_0\, \partial r/\partial T \\
\partial F_{N+1}/\partial y & T_0\, \partial F_{N+1}/\partial T
\end{pmatrix} .
```

The species and the temperature are corrected together. The off-diagonal blocks
carry the coupling of the chemistry to the energy: the last column, how the
rates change with $`T`$; the last row, how the abundances change the cooling and
the heat capacity.

The new iterate is $`x + \alpha d`$ with $`0 < \alpha \le 1`$. An abundance that
this would make negative is set to 0.1 of its value instead (the positivity
clamp).

### 2.1.2 Damping

From a poor starting point the full correction can lead away from the solution.
A norm of $`F`$ is a poor guide here, because three-body reactions make $`F`$
strongly nonlinear in $`y`$ at high density. ARCHE uses the natural monotonicity
test of Deuflhard (2004): a trial point $`x_\alpha = x + \alpha d`$ is judged by
the simplified Newton correction there,

```math
A(x)\, \bar d = -F(x_\alpha) ,
```

which estimates the remaining distance to the solution, in the units of the
unknowns, and costs no new factorization. The trial is accepted if

```math
\lVert \bar d \rVert_2 \le \left( 1 - \frac{\alpha}{4} \right) \lVert d \rVert_2 .
```

![The monotonicity test for a scalar equation](../img/numerics/fig2_1.svg)

Figure 2.1: the test for the scalar equation $`F(x) = \arctan x = 0`$. The dashed lines
have the slope at $`x`$. The full step overshoots, and $`\bar d`$ from there is longer than
$`d`$; after half the step it is much shorter.

This is the restricted form of the test in the code NLEQ-ERR (Weimann 2006),
which implements the error-oriented algorithm of that book. ARCHE differs from
NLEQ-ERR in three points:

- a refused trial halves $`\alpha`$; NLEQ-ERR predicts the next $`\alpha`$ from an
  estimate of the nonlinearity;
- the first $`\alpha`$ is 1, reduced only so that $`T`$ changes by at most 20 %;
- the norm of the test is not scaled, so it measures the abundant species and
  the temperature. The trace species enter the convergence test (§2.1.4).

### 2.1.3 Reuse of the matrix

A factorization of an $`M \times M`$ matrix takes about $`2M^3/3`$ operations, and
a solution with it $`2M^2`$; the evaluation of the matrix itself is also costly.
If a full step ($`\alpha = 1`$) gave $`\lVert \bar d \rVert_2 \le 0.25\,
\lVert d \rVert_2`$, the iteration converges fast enough with the present matrix,
and $`\bar d`$ is the next correction (a chord iteration). Otherwise the matrix is
built again at the new iterate. A correction with an old matrix is tried at
$`\alpha = 1`$ alone; if it is refused, the matrix is built at the present iterate
and the correction is repeated.

### 2.1.4 Convergence

The iteration has converged when a full correction satisfies

```math
\lVert d \rVert_w \le 0.1 ,
```

that is, when the error left in the solution is small against the tolerances that
control the step. The criterion has three rules.

- **Full corrections only.** A damped correction is short because of
  $`\alpha`$, not because the solution is near. After a damped step the test uses
  $`\bar d`$.
- **Measured before the positivity clamp.** The clamp shortens a correction
  without bringing the iterate closer to a solution. An abundance at 0 stays at
  0 under the clamp even where the solution is positive.
- **A stalled iteration has failed.** Where no damping factor passes the test of
  §2.1.2, the iterate has not moved. It is accepted only if the full correction
  there meets the criterion above. Otherwise the attempt fails: the full step and
  the half steps would return the same unmoved state, and their difference, the
  error estimate, would be zero.

There is no absolute threshold other than $`a_\mathrm{tol}`$, because the
abundances span tens of orders of magnitude.

### 2.1.5 Kinks of the surface coverage

In `Nakauchi2021` the coefficients of the grain-surface reactions read the
coverage of the grains, for example $`\min(1, n[\mathrm{H_2O(p)}]/n_\mathrm{s})`$
with the density of surface sites $`n_\mathrm{s}`$. Their slope jumps where
H₂O, H₂, or H and D together, reach one monolayer
([physics, §5.1.2](../physics/05_grains.md)). A correction computed on one side
of such a kink says nothing about the distance to a solution on the other side.
A correction that meets the criterion of §2.1.4 therefore counts only if its
start, its end and the point at which its matrix was built lie on the same side
of every kink. If not, the matrix is built again at the end of the correction. A
second such crossing means that the iteration alternates between the two sides,
and the solution fails.

![A Newton correction across a kink of the surface coverage](../img/numerics/fig2_2.svg)

Figure 2.2: a correction across a coverage kink. It is small, but the solution lies
elsewhere, because the slope changes at one monolayer.

![Flow chart of the coupled Newton iteration](../img/numerics/fig2_3.svg)

Figure 2.3: the coupled Newton iteration. After a damped step the convergence test uses
$`\bar d`$ (§2.1.4). If a trial with an old matrix is refused, a new matrix is built instead
of halving $`\alpha`$ (§2.1.3).

---

## 2.2 Implementation

### 2.2.1 Entries of the Newton matrix

Table 2.1: how each part of $`A`$ is computed.

| Part | Computation |
|---|---|
| $`J_{ij}`$, reactions | analytic derivative of the mass-action terms at fixed rate coefficients (`compute_jacobian`) |
| $`J_{ij}`$, Lyman–Werner and grain-evaporation sinks | analytic |
| $`J_{ij}`$, coefficients that read the coverage of the grains ($`j`$ = H₂(p), H₂O(p), H(c), D(c); `Nakauchi2021`) | one-sided difference of the coefficients, one for H₂(p), one for H₂O(p) and one for the sum H(c) + D(c), which gives both columns |
| $`J_{ij}`$, coefficients that read the continuum ($`j`$ = H, H⁺, e⁻, H⁻, H₂, He; grain models with `abundances_tau`) | forward difference of the coefficients |
| column of $`\tau`$, all rows | forward difference in $`T`$ of the whole residual |
| energy row, species that enter the energy, the cooling or the heating | forward difference in $`y_j`$ at fixed rate coefficients |
| energy row, species that only emit lines | the exact slope of their line cooling, times the same difference |
| energy row, the continuum species above (grain models with `abundances_tau`) | forward difference in $`y_j`$ of the whole residual |
| energy row, all other species | 0 |

The differences are

```math
\delta T = 10^{-6}\, T \quad (\texttt{kFdT}), \qquad
\delta y_j = 10^{-7} \max(y_j, 10^{-12}) \quad (\texttt{kFdYRel}, \texttt{kFdYFloor}).
```

For the coefficients that read the coverage of the grains, $`y_j`$ is the
abundance of H₂(p), of H₂O(p), or the sum of H(c) and D(c), through which alone
the coefficients read these two. A difference across a kink of §2.1.5 would mix the
slopes of its two sides. Where $`y_j`$ is below a kink at $`s = n_\mathrm{s}/n_\mathrm{H}`$
and $`y_j + \delta y_j \ge s`$, the second point is therefore
$`\max(y_j - \delta y_j, 0)`$ or $`s`$ itself, whichever is farther from $`y_j`$. Both
belong to the lower side, because the coefficients are continuous at the kink. At and
above the kink the forward difference stays on the upper side.

Two cases remain. Where $`s`$ is less than about the smallest step, $`10^{-19}`$
(hardly any dust, or grains almost evaporated), the difference spans a good part of the
monolayer. It then gives the mean slope of the lower side, which is exact only for
coefficients linear in the coverage. And $`n_\mathrm{s}`$ depends on the grain temperature
where the grains evaporate, so the differences in $`T`$ and in the continuum species can
still cross a kink.

The rate coefficients also depend on the abundances through the mixing of the
low-density and the LTE limits and through the mean molecular weight. These
derivatives are left out.

$`F`$ itself is always evaluated in full, so the matrix does not enter the equations
that are solved or the criteria of §2.1.4 and §2.1.5. It does enter the corrections.
An iteration ends at a finite distance from the root, so another matrix can change the
accepted values, the number of iterations, whether an attempt
fails, and with it the sequence of steps. (RODAS3, §5.1.2, uses the matrix in its
equations, but only in models without grains.)

### 2.2.2 Limits and constants

Table 2.2: constants of the coupled Newton iteration.

| Constant | Value | Meaning |
|---|---|---|
| `kMaxNewton` | 50 | iterations |
| `kMaxBacktracks` | 30 | halvings of $`\alpha`$ with a matrix built at the iterate |
| `kMaxRelativeTStep` | 0.2 | largest $`\lvert \alpha\, \delta T \rvert / T`$ at the start of a line search |
| `kNewtonKappa` | 0.1 | convergence, §2.1.4 |
| `kMaxKinkCrossings` | 2 | crossings of a kink at which the solution fails, §2.1.5 |

The evaluations at one point $`(y, T)`$ are kept for the duration of an attempt
(`PointCache`: 6 points, and 16 results of the radiative terms), because the full
step and the first half step start from the same state. An entry is used only
where $`y`$ and $`T`$ are identical bit for bit. In the grain models the grain
temperature and the escape probabilities of an entry may have been iterated from
another starting point; they then differ within the tolerances of those
iterations (Chapter 6).

### 2.2.3 Linear systems

All linear systems are small, and all are solved directly. Except for the
tridiagonal one, the matrices are treated as dense: their zeros are not exploited.

Table 2.3: linear systems of ARCHE. Sizes that depend on the model are given in
the order `Nakauchi2019` / `Nakauchi2019_Minimal` / `Nakauchi2021` /
`Nakauchi2021_Minimal`.

| System | Size $`M`$ | Method | Code |
|---|---|---|---|
| Newton matrix of a step (backward Euler and BDF) | 24 / 16 / 96 / 45 | LU with partial pivoting | `DenseLU` |
| species at fixed $`T`$ (§1.1.3) | 23 / 15 / 95 / 44 | LU with partial pivoting | `DenseLU` in `species_at_T` |
| stages of RODAS3 (§5.1.2) | 24 / 16 / – / – | LU with partial pivoting, once per step | `DenseLU` in `ros::step` |
| Saha balances ([physics, §8.2.4](../physics/08_saha_equilibrium.md)) | up to 2 / 2 / 4 / 4 | Gaussian elimination with partial pivoting | `saha_lu_solve` |
| projection onto the invariants (§4.2.1) | 5 / 5 / 11 / 9 | Cholesky after scaling to a unit diagonal | `conservation::project` |
| escape probabilities of the fine-structure lines ([physics, §6.2.3](../physics/06_cooling_heating.md)) | 1 (C II) or 3 (C I, O I); metal models | Gauss–Jordan elimination with partial pivoting | `solve_esc_prob` |
| vibrational cascade of newly formed H₂ ([physics, §6.1.8](../physics/06_cooling_heating.md)) | 15 | LU with partial pivoting of the row-scaled matrix, with one step of iterative refinement | `h2cascade::Lu` |
| level populations of H, $`n`$ = 1–5 ([physics, §3.1.2](../physics/03_primordial_network.md)) | 5 | state reduction, without subtractions | `hydrogen_excitation::stationary` |
| pairs of species in a per-species sub-step (§5.1.3) | 2 | closed form | `per_species_substep` |
| cubic spline of the partition functions (§6.1) | 30 | elimination of a tridiagonal matrix | `make_bc16_spline` |

**LU with partial pivoting.** The matrix is factorized as $`A = P L U`$ with a
permutation $`P`$ of the rows, $`L`$ lower triangular with unit diagonal and
$`U`$ upper triangular; in each column the entry of largest magnitude becomes the
pivot. The solution then takes one forward and one backward substitution. This is
the standard method for general matrices (Anderson et al. 1999, §2.4.1).
`DenseLU` uses `PartialPivLU` of the Eigen library; the CMake build always
selects it (`ARCHE_USE_EIGEN`). If the headers are compiled without that macro,
`DenseLU` uses loops of its own, with the same pivoting rule. The two round
differently.

`DenseLU` checks every pivot: a pivot that is zero or not finite makes the
solution fail with `SolveFailure::singular_jacobian`. The object is aligned to 64
bytes, because Eigen divides its vectorized sums according to the address of the
data; with a fixed alignment the rounding is the same in every run.

**Cholesky.** For a symmetric positive-definite matrix $`G = L L^\mathsf{T}`$ no
pivoting is needed (Anderson et al. 1999, §2.4.1). The factorization fails if $`G`$
is not positive definite, which is also the test for it.

**State reduction.** The populations of the levels of H are the stationary state of
their transition rates. The levels are eliminated from the highest down: the paths
through the eliminated level are added to the direct rates between the lower ones
(Grassmann, Taksar & Heyman 1985). This is Gaussian elimination arranged so that only
sums, products and quotients of positive numbers occur, and very small populations keep
their relative accuracy.

**Scaling.** The rows of the cascade matrix are divided by their largest entries,
because its first row is a normalization ($`\sum_v \delta n_v = 0`$) and the others
are rates [s⁻¹]. The projection matrix is divided by the square roots of its
diagonal, because the element totals span nine orders of magnitude.

**Iterative refinement.** With the computed solution $`x`$ of $`A x = b`$, the
residual $`b - A x`$ is formed, a correction is solved with the same factors, and
is added to $`x`$. The residual is computed in the working precision, as in the
LAPACK routines (Anderson et al. 1999, §2.4.1).

### 2.2.4 Failure

A Newton iteration that fails returns the reason (`SolveFailure`): a non-finite
residual, a singular matrix, a stalled line search or a second crossing of a
kink (`line_search`), or too many iterations. The solvers of §1.2.1 then follow.

---

## References

- Anderson E. et al., 1999, LAPACK Users' Guide, 3rd edn. SIAM
- Deuflhard P., 2004, Newton Methods for Nonlinear Problems. Springer
- Grassmann W. K., Taksar M. I., Heyman D. P., 1985, Oper. Res., 33, 1107
- Weimann L., 2006, NLEQ-ERR, version 1.1.1. Zuse Institute Berlin

Full entries are in [references.md](references.md).
