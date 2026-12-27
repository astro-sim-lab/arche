[← 3. Error control and step size](03_step_control.md) · [Contents](README.md) · [5. Optional integrators →](05_optional_integrators.md)

# 4. Conservation and operator splitting

The reactions conserve every element, the number of grains and the charge. The
step equations keep these totals up to rounding and to the error left in the
Newton iteration. After every accepted step a projection restores them. The
photoprocesses that are not part of the step equations follow. The source code is
in `solve/conservation.h` (`project`, `build_invariants`), `solve/interval.h`
(`project_step`) and `solve/chemistry.h` (`apply_photo_split`).

Notation local to this chapter: $`y`$ is the solution of a step, $`y^0`$ its
start; $`C`$ is the $`m \times N`$ matrix of the invariants, whose row $`k`$ holds
the number of atoms of element $`k`$ in each species, the number of grains, or the
charge $`q_i`$ in units of the elementary charge; $`\Delta`$ is the correction of
$`y`$; $`b`$ holds the changes of the totals that $`\Delta`$ must make;
$`W = \mathrm{diag}(w_i)`$ are the weights of $`\Delta`$; $`\lambda`$ are Lagrange
multipliers.

---

## 4.1 Method

### 4.1.1 Why the step conserves, and what is left

For a row $`c`$ of $`C`$, $`c \cdot r = 0`$ for all $`y`$ and $`T`$, because every
reaction balances. Then also $`c^\mathsf{T} J = 0`$, and the Newton correction of
§2.1.1 satisfies

```math
c \cdot \left( y + d_y - y^0 \right) = 0
```

for any iterate $`y`$. A full correction thus restores the totals of the start. Two
sources of error remain. The addition $`y_i + d_{y,i}`$ rounds in proportion to
$`y_i`$, and the abundances of the species that share an element differ by
orders of magnitude, so these roundings do not cancel; over the many steps of a
calculation the totals would drift. Corrections limited by the positivity clamp
do not conserve either.

### 4.1.2 Projection

The projection finds the smallest correction $`\Delta`$ that gives the required
totals:

```math
\text{minimise} \;\; \sum_{i=1}^{N} \frac{\Delta_i^2}{w_i}
\quad \text{subject to} \quad C \Delta = b .
```

Setting the derivatives of
$`\tfrac{1}{2} \Delta^\mathsf{T} W^{-1} \Delta - \lambda^\mathsf{T} (C\Delta - b)`$
to zero gives $`\Delta = W C^\mathsf{T} \lambda`$, and with the constraint

```math
\left( C W C^\mathsf{T} \right) \lambda = b, \qquad
\Delta = W C^\mathsf{T} \lambda .
```

$`C W C^\mathsf{T}`$ is symmetric and, where every total has a carrier with
$`w_i > 0`$ and the rows are independent, positive definite. Its size is the
number of invariants, at most 11, so the projection costs little.

**Weights.** $`w_i = \max(y_i, 0)`$. The relative change of species $`i`$ is then

```math
\frac{\Delta_i}{y_i} = \sum_k C_{ki}\, \lambda_k ,
```

the same for all species of equal composition, whatever their abundance. Nearly
the whole absolute correction goes to the species that carry most of the element,
whose rounding caused the error. With equal weights ($`w_i = 1`$) a trace species
would receive the same absolute correction as the main carrier, which can exceed
its abundance by orders of magnitude. A species at zero stays at zero.

![Projection of two species with and without weights](../img/numerics/fig4_1.svg)

Figure 4.1: projection of two species that share an element, the second far less abundant.

**Targets of the elements and the grains.** Each total is that of the start of the
step, plus what the evaporation of grains released during the step:

```math
b_k = \sum_i C_{ki} \left( y_i^0 - y_i \right) + b_k^\mathrm{carry} .
```

The code has no reference for these totals of its own: in a hydrodynamics code the
composition of a cell also changes by advection. The sum is formed from the
differences $`y_i^0 - y_i`$, not from two totals, since those would cancel to their
rounding.

$`b_k`$ is usually smaller than the spacing of the floating-point numbers at the
main carrier, so part of it cannot be stored. The part that the rounding of
$`y_i + \Delta_i`$ left out is kept in the cell and added to the target of the next
step ($`b_k^\mathrm{carry}`$). The error of a total then stays at the rounding of
its largest term instead of growing with the number of steps.

**Target of the charge.** The charge has a reference: the gas is neutral. Its target
is zero, not the value at the start,

```math
b_q = - \sum_i q_i\, y_i .
```

**All rows together.** Repairing one total after another would undo the earlier
repairs, since a species such as LiH carries two elements. The single system above
satisfies all rows at once.

### 4.1.3 Operator splitting

Photoprocesses outside the step equations are applied after the projection
(first-order splitting): X-ray ionization after every step, and the
Lyman–Werner channels after a Saha step, whose equilibrium composition does not
contain them. In the kinetic steps the Lyman–Werner channels are part of the
equations (§1.1.1). A channel with the rate $`k`$ [s⁻¹] changes its species by

```math
\delta y = y \left( 1 - e^{-k h} \right) ,
```

the exact solution of first-order decay over the step at fixed $`k`$, which keeps
$`y \ge 0`$ for any $`h`$; the products receive the same amount. The rates and the
stoichiometry are given in [physics, §7.2](../physics/07_external_irradiation.md).
The specific internal energy is held fixed, except for the X-ray heating, and
$`T`$ follows from the equation of state at the new composition.

---

## 4.2 Implementation

### 4.2.1 Solution of the projection

The invariants are the elements of the model, the number of grains and the charge:
5 rows for both primordial models (H, He, D, Li, charge), 11 for `Nakauchi2021`
(H, He, D, Li, C, O, Na, K, Mg, grains, charge) and 9 for `Nakauchi2021_Minimal`
(without Na and K). The atoms locked in dust and ice count toward their elements.

When a reaction table is loaded, `build_invariants` checks that every reaction of
the table, including the Saha and the grain-surface reactions, balances in every
row. If one does not, no projection is possible and every step is refused with
`SolveFailure::invariants_unavailable`.

The normal matrix $`G = C W C^\mathsf{T}`$ is scaled to unit diagonal,
$`G_{kl} / \sqrt{G_{kk} G_{ll}}`$, and solved by a Cholesky factorization
(§2.2.3). A row whose carriers are all zero is left out; if such a row nevertheless
requires a correction, the projection is refused. The targets are accumulated in
`long double`.

### 4.2.2 Limits

A large correction would hide an error of the step. The projection is refused, and
the step repeated with $`h/4`$, if for any species

- $`|\Delta_i| > 10^{-2}\, y_i`$ (`kMaxRelShift`), unless
  $`|\Delta_i| \le 10^{-16}`$ (`kMaxAbsShift`); or
- $`|\Delta_i| > a_\mathrm{tol} + r_\mathrm{tol}\, y_i`$, with the larger of the values
  before and after the projection.

The second limit is the stricter one at the default tolerances: the projection may
not change an abundance by more than the error allowed for the step. It is not
applied to `per_species_substep`, whose steps do not conserve the totals (§5.1.3).
The exception in the first concerns species far below $`a_\mathrm{tol}`$, for which
a relative limit has no meaning. `SolveStatus::projection_max_relative` gives the
largest relative correction of a call.

**No negative abundance.** The solution of §4.1.2 does not contain the condition
$`y_i + \Delta_i \ge 0`$. It can violate it where the only charge carriers are traces.
If they are all cations, the relative correction is
$`q_i \lambda_q`$ with $`\lambda_q \approx -1`$: a singly charged ion is removed, but a
doubly charged one would go to $`-y_i`$. The same holds for a doubly charged grain
where only electrons are in excess. A species with $`y_i \le 10^{-16}`$ that would become
negative is therefore set to zero and the system is solved again for the others, one
species at a time, until none is negative. The result satisfies all rows. It is not in
general the smallest correction that keeps $`y \ge 0`$; the difference is of the size
of the traces. A remainder $`|y_i + \Delta_i| \le 8\varepsilon\, y_i`$ (`kZeroRoundoff`,
$`\varepsilon = 2^{-52}`$) is the rounding of the solution; such a species is set to
zero in the same way.

### 4.2.3 Stored corrections

Within $`10^{-2}\, y_i`$, $`y_i`$ and $`y_i + \Delta_i`$ differ by less than a factor of
two, so their difference is computed without rounding error (Sterbenz's lemma).
The code uses it to find the correction that was stored, and from it
$`b_k^\mathrm{carry}`$. The remainder is kept in `ChemCell::cons_carry`; a cell
object that is used for another fluid cell must be reset with
`ChemCell::reset_var`.

### 4.2.4 Charge of the input

A charged input is a defect of the state the host passes, since a gas cannot hold a
net charge of this size over a fluid cell. Before the first step it is treated as
follows:

1. The projection is tried with the first limit of §4.2.2 alone. If it is accepted and
   changes an abundance by more than the second limit, the input is neutralised once,
   and `SolveStatus::input_neutralized` is set. It is also neutralised, without setting
   the flag, if an abundance changes by more than $`10^{-2}`$ of itself: the charge is
   then not small against its carriers (e.g. electrons without ions), and no reaction
   can remove it. A smaller charge is left to the projection of the steps.
2. If it is refused and the net charge is at most $`a_\mathrm{tol}`$, the charge is
   moved onto the electrons. Where they are too few to take it (an excess of negative
   ions or grains), the projection is repeated with $`a_\mathrm{tol}`$ in place of the
   $`10^{-16}`$ of the first limit.
3. Otherwise the call throws `std::invalid_argument`.

---

No publication is cited in this chapter; the projection is derived in §4.1.2. The
full list is in [references.md](references.md).
