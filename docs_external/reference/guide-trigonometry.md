# Trigonometric identities

Trigonometric and hyperbolic identities: expansion of sums and multiple angles, reduction of powers and
products to multiple angles, conversion to and from exponentials, simplification, and an exact decision
procedure for identities through exponential forms (used by equivalent and simplify).

## Transformations

- [`trig_expand`](trig_expand.md) — sin, cos and tan of sums and integer multiples written through sin and cos of the atoms.
- [`trig_reduce`](trig_reduce.md) — products and powers of sin and cos written as sums of sin and cos of multiple angles.
- [`trig_to_exp`](trig_to_exp.md) — sin, cos, tan, sinh, cosh and tanh written through exp.
- [`exp_to_trig`](exp_to_trig.md) — exponentials with imaginary exponents combined into cos and sin.
- [`trig_simplify`](trig_simplify.md) — the smallest of the expression, its expansion and its reduction; 0 for an identity.

## Deciding identities

- [`trig_identity`](trig_identity.md) — `True` when lhs = rhs follows from the exponential forms, else `None` (undecided here).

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
