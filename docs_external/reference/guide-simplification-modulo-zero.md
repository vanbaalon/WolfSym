# Simplification modulo equations and zero recognition

simplify_modulo reduces an expression by the Groebner basis of equation assumptions (trigonometric and exponential atoms become polynomial variables); is_zero and the script functions isZero and equivalent decide whether a constant or expression is zero by an exact ladder and never answer True from numerics alone.

## Modulo equations

- [`simplify_modulo`](simplify_modulo.md) — simplify an expression modulo polynomial, trigonometric and exponential equations.

## Zero recognition

- [`is_zero`](is_zero.md) — True, False or None for expr == 0 by an exact ladder.

## Tutorial

Equations such as `cos(x) = 1/2` or `a^2 = a + 1` generate an ideal; `simplify_modulo` reduces the target by its
Groebner basis and returns the smallest normal form among several elimination orders. `simplify(expr, modulo=eqs)`
does the same after the ordinary search.

```python
from wolfsymb import *
from wolfsymb.modsimp import simplify_modulo
simplify_modulo(parse("sin(x)^2"), ["cos(x) == 1/2"])      # 3/4
simplify_modulo(parse("a^3"), ["a^2 == a + 1"])            # 2 a + 1
```

`is_zero` and `equivalent` return True, False or unknown (None; `Unknown` in scripts). True is always a proof.
