# hypergeom.transition_matrix

> `hypergeom.transition_matrix(ode, path, digits=30)`  
> the certified transition matrix of the jets (f, …, f^(r−1)) along a path of ordinary points.

*Module:* `wolfsymb.hypergeom`

## Details

- T maps the jet (f, f', ..., f^(r−1)) at path[0] to the jet at path[−1] for every solution; the path must avoid the singular points (UnsupportedDomainError otherwise). Entries are certified complex balls (a BallMatrix: `[i, j]`, `@`, `to_lists()`, `max_radius()`, `contains_identity()`).
- Works for any LinearODE with polynomial coefficients, not only hypergeometric equations.

## Examples

### Basic examples

```python
transition_matrix(LinearODE([[1], [], [1]]), [0, 2*I, 3], digits=15)
```
```text
= BallMatrix(
  [[-0.989992496600445457271572794731261302 +/- 1.30e-36] + [+/- 1.30e-36]*I, [0.14112000805986722210074480280811028 +/- 1.30e-36] + [+/- 1.30e-36]*I],
  [[-0.14112000805986722210074480280811028 +/- 1.79e-37] + [+/- 1.79e-37]*I, [-0.9899924966004454572715727947312613024 +/- 1.79e-37] + [+/- 1.79e-37]*I])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Algorithms and credits

- Ordinary points: Taylor expansion of the jet basis by the coefficient recurrence of sum p_k(z) D^k; the
  coefficients are computed in floating point and the error f - f_N is bounded through the residual
  q = L f_N with the majorant method (Cauchy majorant of the companion system in scaled coordinates
  s^i f^(i), the majorant equation solved in closed form), so the bound covers truncation and rounding.
  Steps stay inside a certified disk free of zeros of the leading coefficient (Braess–Hadeler inclusion of
  the roots) with a safety factor; transition matrices are multiplied along the polygon; the working precision
  is raised until the requested digits are reached.
- Regular singular points: the canonical Frobenius basis t^(λ+n_i) log^k(t)/k! + … from the θ-form
  Σ t^j Q_j(θ) (logarithms when indicial roots differ by integers, decided exactly), with a geometric majorant
  of the coefficient vectors beyond the last indicial root and Cauchy bounds for the derivatives.
- Homotopy classes: the reduced word of ray crossings (one ray per finite singular point) in the free group.
- M. Mezzarobba, *NumGfun: a package for numerical and analytic computation with D-finite functions*, ISSAC
  2010, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); *Rigorous multiple-precision evaluation of
  D-finite functions in SageMath*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967); *Truncation bounds for
  differentially finite series*, Ann. H. Lebesgue 2 (2019). D. Braess, K. P. Hadeler, *Simultaneous inclusion
  of the zeros of a polynomial*, Numer. Math. 21 (1973). Arb/FLINT ball arithmetic (F. Johansson).

## Related functions

[`hypergeom.connection_matrix`](hypergeom.connection_matrix.md)

## Guides

[Hypergeometric continuation, monodromy and asymptotics](guide-hypergeometric-continuation.md)
