# Trigonometric identities

Trigonometric and hyperbolic identities: expansion of sums and multiple angles, reduction of powers and
products to multiple angles, conversion to and from exponentials, simplification, and an exact decision
procedure for identities through exponential forms (used by equivalent and simplify). Exact values: sin, cos,
tan, sec, csc and cot at rational multiples of π with denominators 1, 2, 3, 4, 6 fold when built (L0), and the
inverse functions at those values (asin(1/2) = π/6, atan(√3) = π/3); simplify adds the nested radicals at the
denominators 5, 8, 10, 12, their inverses (atan(2 − √3) = π/12) and polygamma(1, 1/4) = π² + 8 Catalan
(`trig.exact_values`; the rules are in docs_external/semantics.md §4).

## Transformations

- [`trig_expand`](trig_expand.md) — sin, cos and tan of sums and integer multiples written through sin and cos of the atoms.
- [`trig_reduce`](trig_reduce.md) — products and powers of sin and cos written as sums of sin and cos of multiple angles.
- [`trig_to_exp`](trig_to_exp.md) — sin, cos, tan, sec, csc, cot and their hyperbolic versions written through exp.
- [`exp_to_trig`](exp_to_trig.md) — exponentials with imaginary exponents combined into cos and sin.
- [`trig_simplify`](trig_simplify.md) — the smallest of the expression, its expansion and its reduction; 0 for an identity.
- [`trig_factor`](trig_factor.md) — sums of trigonometric and hyperbolic terms written as products.

## Deciding identities

- [`trig_identity`](trig_identity.md) — `True` when lhs = rhs follows from the exponential forms, else `None` (undecided here).

## Exact values

- [`trig.exact_values`](trig.exact_values.md) — expr with the exact values of trigonometric functions at rational multiples of π with denominators 5, 8, 10, 12, of their inverses, and of polygamma(1, 1/4), polygamma(1, 3/4).
- [`sin`](sin.md) — the sine function.
- [`sec`](sec.md) — the secant 1/cos(z).
- [`Catalan`](Catalan.md) — Catalan's constant G = β(2) = Σ (−1)^k/(2k + 1)² = 0.9159655941…

## Tutorial

```python
from wolfsymb import *
x, y = symbols("x y")
trig_expand(cos(3*x))                     # 4 * cos(x)^3 - 3 * cos(x)
trig_reduce(sin(x)**4)                    # cos(4 * x) / 8 - cos(2 * x) / 2 + 3/8
trig_to_exp(sin(x))                       # -1/2 * I * (exp(I * x) - exp(-I * x))
exp_to_trig(exp(I*x))                     # cos(x) + I * sin(x)
equivalent(tan(2*x), 2*tan(x)/(1 - tan(x)**2))   # True
simplify(cos(x)**4 - sin(x)**4)           # cos(2 * x)
```
