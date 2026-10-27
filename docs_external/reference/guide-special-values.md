# Special values

Exact values of named functions at special arguments, from a registry of tabulated rules (each carries its
reference, for example DLMF 25.6.2, and is checked against Arb at 50 digits in the test suite). `special_values`
rewrites every subexpression with a known value; `simplify` calls it. Covered: ζ(2n), ζ(−n); Li_s(−1), Li₂(1/2),
Li₃(1/2), Li₂ at the golden-ratio arguments and at ±i; Bessel J, Y, I, K of half-integer order (all orders n + 1/2);
Γ at half-integers and Γ(a)Γ(1 − a); Airy functions at 0; complete elliptic K and E at k² = 1/2, −1 and the singular
values k₂, k₃; sin, cos, tan, sec, csc and cot at rational multiples of π with denominators 5, 8, 10, 12, 15, 16, 20,
24, 30, 60 (denominators 1, 2, 3, 4, 6 fold when built). Anything else stays unevaluated. Other stages add rules with
`wolfsymb.specialvalues.register`.

## Rewriting

- [`special_values`](special_values.md) — expr with every subexpression of known special value replaced by its exact value.
- [`special_value`](special_value.md) — the value of one call (or product) by the first applicable rule, else None.

## Tutorial

Special values turn a function evaluated at a special argument into the constant a physicist expects: the
Stefan-Boltzmann integral, the Casimir regularisation of 1 + 2 + 3 + ..., the polylogarithms in a one-loop
integral. No numerics are involved, and every rule carries its reference.

```python
from wolfsymb import *
from fractions import Fraction
special_values(gamma(4) * zeta(4))    # pi^4/15: the integral of x^3/(exp(x) - 1) over x > 0, Stefan-Boltzmann
special_values(zeta(-1))              # -1/12: the Casimir sum 1 + 2 + 3 + ...
special_values(polyLog(2, Fraction(1, 2)))   # pi^2/12 - log(2)^2/2
```

See also: [Rules and rewriting](guide-rewriting.md) to add your own rule, and
[Calculus, series, limits and numerics](guide-calculus.md) for the numerical check in ball arithmetic.
