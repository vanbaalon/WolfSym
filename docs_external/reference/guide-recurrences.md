# Recurrences and generating functions

Closed forms of linear recurrences with constant and polynomial coefficients (characteristic roots, hypergeometric and d'Alembertian solutions, undetermined coefficients, variation of constants), first-order sums and products, simple nonlinear recurrences and rational generating functions. Every closed form is checked against the recurrence before it is returned.

## Solving

- [`rsolve`](rsolve.md) — the closed form of f(n) for a recurrence and optional initial values f(k) = v (Mathematica's RSolve).

## Generating functions

- [`generating_function`](generating_function.md) — the sum of a(n) x^n over n >= 0 in closed form.
- [`series_coefficient`](series_coefficient.md) — the coefficient of x^n in a rational function of x, in closed form.

## Tutorial

Recurrences appear as the discrete form of equations of motion and as relations among integrals: a transfer-matrix
recursion, the coefficients of a Frobenius series, an integration-by-parts reduction in n. `rsolve` returns the
closed form that a physicist would otherwise guess and verify.

```python
from wolfsymb import *
n = symbol("n")
f = function("f", 1)
rsolve([f(n + 2) - 4*f(n + 1) + 3*f(n), f(0) - 1, f(1) - 2], f(n), n)   # (3^n + 1)/2
rsolve([f(n + 1) - (n + 1)*f(n), f(0) - 1], f(n), n)                    # n!
```

See also: [Calculus, series, limits and numerics](guide-calculus.md) for the series whose coefficients these are,
and [Integers and number theory](guide-number-theory.md).
