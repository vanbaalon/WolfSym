# Hypergeometric shifts, poles and limits

The exact layer under the hypergeometric heads: one declaration of a family (its term ratio) generates the
series, the coefficient recurrence, the θ-ODE, local exponents, rank and the exceptional parameter divisors;
contiguity operators reduce any integer shift of the parameters to the jet basis [F, θF] with rational
coefficients, the singular divisor of the path and an exact certificate; three-term parameter recurrences are
propagated in the numerically stable direction (forward, or Olver/Miller for minimal solutions); poles in
parameters are classified, Laurent jets in a parameter have exact coefficients where possible, and resonant
connection formulas (c − a − b or a − b an integer) are expanded as a whole, giving the logarithmic formulas.
All 1331 shifts (m, n, k) ∈ [−5, 5]³ of 2F1 agree with mpmath to 40 digits; resonant limits agree to 100+ digits.

## Declarations

- [`hypergeom.hyper_family`](hypergeom.hyper_family.md) — the declaration of pFq(upper; lower; z): a `Family` that generates the series, recurrence, θ-ODE, local exponents, rank and divisors.
- [`hypergeom.annihilator`](hypergeom.annihilator.md) — the θ-operator L (θ = z d/dz) with L F = 0: θ ∏(θ + b_j − 1) − z ∏(θ + a_i) for pFq.
- [`hypergeom.HolonomicSystem`](hypergeom.HolonomicSystem.md) — the HolonomicSystem of a family: annihilating θ-operator, singular points, local exponents, rank, irregular points and exceptional parameter divisors.

## Shifts

- [`hypergeom.hyper_shift_reduce`](hypergeom.hyper_shift_reduce.md) — F(params + shift) = Σ r_k θ^k F with rational coefficients r_k, the lattice path, its singular divisor and an exact certificate.
- [`hypergeom.contiguous_relation`](hypergeom.contiguous_relation.md) — the linear relation with polynomial coefficients among r + 1 contiguous functions (default a − 1, a, a + 1), certified.

## Stable recurrences

- [`hypergeom.hyper_shift_recurrence`](hypergeom.hyper_shift_recurrence.md) — the three-term recurrence A(n) y(n+1) + B(n) y(n) + C(n) y(n−1) = 0 of y(n) = F(params + n·direction).
- [`hypergeom.analyse_recurrence`](hypergeom.analyse_recurrence.md) — the Poincaré-Perron characteristic data: y(n+1)/y(n) ~ t n^κ (1 + μ/n) per solution class, and which class is minimal.
- [`hypergeom.propagate_recurrence`](hypergeom.propagate_recurrence.md) — y(target) from anchor values in the stable direction: forward for dominant or neutral solutions (precision raised by the estimated loss), Olver's backward algorithm (checked by Miller) for the minimal solution.
- [`hypergeom.hyper_shift_evaluate`](hypergeom.hyper_shift_evaluate.md) — F(params + N·direction) by the stable recurrence, with anchors from mpmath.
- [`hypergeom.recurrent_hypergeom_case`](hypergeom.recurrent_hypergeom_case.md) — a RecurrenceCase: a target head, anchor shift, recurrence direction and length (the HGE §12.5 fixtures 'minimal_solution' and 'dominant_solution').

## Poles and limits

- [`hypergeom.hyper_poles`](hypergeom.hyper_poles.md) — the pole families of F in the parameter c; `.at(c0)` classifies a point as Regular, Removable, Pole(order) or Unknown.
- [`hypergeom.hyper_laurent`](hypergeom.hyper_laurent.md) — the Laurent jet of F in ε = parameter − around: coefficients (functions of z) with closed forms where known, exact series and numerical values.
- [`hypergeom.hyper_parameter_limit`](hypergeom.hyper_parameter_limit.md) — the limit at a parameter point: the value, the cancelled series (removable) or the closed form of a regularized family at a lower pole; ParameterPole for an ordinary function at a pole.

## Unit argument

- [`hypergeom.pfq_near_one`](hypergeom.pfq_near_one.md) — a certified ball for q+1Fq(a; b; z) on, near and across |z| = 1, including z = 1 itself when Re(Σb − Σa) > 0 (principal branch, continuous from below on z > 1).
- [`hypergeom.hyper_unit_argument`](hypergeom.hyper_unit_argument.md) — the behaviour of q+1Fq at z = 1: s, the case (generic / zero-balanced / integer-balanced), the exact leading term, F(1) and the certified connection constants with closed forms.
- [`hypergeom.buhring_value_at_one`](hypergeom.buhring_value_at_one.md) — F(1) of q+1Fq by Bühring's generalized Gauss formula with Levin acceleration (mpmath; a heuristic cross-check), or None where it does not apply.

## Mellin–Barnes and divergent series

- [`hypergeom.hyper_mb_representation`](hypergeom.hyper_mb_representation.md) — the Mellin–Barnes integral of a pFq (or U) head with its pole families, strip, convergence and residue bookkeeping (an MBRepresentation).
- [`hypergeom.hyper_mb_deform`](hypergeom.hyper_mb_deform.md) — moves the contour to Re s = c and returns the moved integral plus the crossed residues (value = moved integral + Σ weight · residue).
- [`hypergeom.hyper_mb_residues`](hypergeom.hyper_mb_residues.md) — the first n residues (exact, merged at colliding poles) of the Mellin–Barnes representation of F on the left or right side.
- [`hypergeom.hyper_mb_value`](hypergeom.hyper_mb_value.md) — (value, how): F through its Mellin–Barnes representation - the residue series that converges at z, the holonomic transport on the boundary circle, or quadrature on a vertical line.
- [`hypergeom.hyper_divergent`](hypergeom.hyper_divergent.md) — the value of a divergent pFq (p > q + 1) under the Mellin–Barnes prescription (principal (−z)^s).
- [`hypergeom.hyper_formal_series`](hypergeom.hyper_formal_series.md) — the formal (divergent) series of a pFq with p > q + 1: exact coefficients, optimal truncation and Stokes lines, but no value.

## Parameter derivatives and ε-expansions

- [`hypergeom.hyper_parameter_derivative`](hypergeom.hyper_parameter_derivative.md) — ∂^order F/∂(parameter)^order as the derivative node hypergeometricPFQDerivative (fixed heads: their derivative heads); `diff(F, a)` gives the same node.
- [`hypergeom.hyper_epsilon_expand`](hypergeom.hyper_epsilon_expand.md) — the Laurent expansion in eps of pFq with parameters a_i0 + α_i eps, b_j0 + β_j eps: HPL coefficients (MZVs at z = 1) for integer base points; at half-integer base points HPLs/MPLs of an algebraic cover (u = (1 − √(1−z))/(1 + √(1−z)), u = √z or u = 2z − 2√(z² − z): letters {0, ±1} or {0, 1, 2}) where the family is polylogarithmic; else a holonomic answer with certified numerics (also beyond |z| < 1).

## Tutorial

```python
from wolfsymb import *
from wolfsymb.hypergeom import *
a, b, c, z = symbols("a b c z")
F = hyper_family([a, b], [c], z)
annihilator(F)                                   # θ(θ + c - 1) - z(θ + a)(θ + b)
hyper_shift_reduce(F, (2, -1, 3)).coefficients   # F(a+2, b-1; c+3) = r0 F + r1 θF
contiguous_relation(F)                           # DLMF 15.5.11 (up to a factor)
hyper_poles(F, wrt=c).at(0)                      # Pole(1), unless a, b ∈ ℤ≤0
hyper_parameter_limit(hyper_family([a, b], [c], z, regularized=True), {c: 0})   # a b z 2F1~(a+1, b+1; 2; z)
hyper_parameter_limit(F, constraint=c - a - b, value=1).expr(2)                  # the log formula at z = 1
```
