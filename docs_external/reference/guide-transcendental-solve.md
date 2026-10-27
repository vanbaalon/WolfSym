# Transcendental and radical equations

solve for one unknown when the equation is not polynomial: inversion of exp, log, trigonometric, hyperbolic and power heads with general integer-constant families, polynomials in f(x), Lambert W, and radicals verified exactly. The result is never wrong or silently partial.

## Solving

- [`solve_transcendental`](solve_transcendental.md) — solutions of one equation in one unknown beyond polynomials.
- [`TranscendentalSolutions`](TranscendentalSolutions.md) — returns a TranscendentalSolutions: one {x: value} per solution family.

## Lambert W

- [`product_log`](product_log.md) — the principal Lambert W function W_0(z).
- [`product_log_numeric`](product_log_numeric.md) — a ball with `digits` digits for W_k(z) (Arb acb_lambertw).
- [`product_log_derivative`](product_log_derivative.md) — W_k(z) / (z (1 + W_k(z))).

## Tutorial

Use `solve_transcendental` for the equations of statistical and quantum physics that polynomial solvers cannot
touch: Wien's displacement law, a bound-state matching condition, a resonance position. The answer is exact, with
every integer constant and parameter condition stated.

```python
from wolfsymb import *
S = solve_transcendental("(x - 5)*exp(x) + 5 == 0", "x", domain="reals")
S                                                  # x = 0 and x = 5 + W_0(-5 e^-5): the Wien constant
product_log_numeric(0, -5*exp(-5), 15)            # -0.0348857682557237, so x = 5 + W_0 = 4.9651142...: h c / (lambda_max k T)
solve_transcendental("tan(x) == 1", "x")           # pi/4 + pi C1, C1 in Z
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) for the polynomial case,
[Assumptions and conditional calculation](guide-assumptions.md) for the `assumptions` option, and
[Special values](guide-special-values.md).
