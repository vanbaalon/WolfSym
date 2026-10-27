# Radicals and Gamma ratios in simplify

Exact denesting of square and cube roots, canonical rationalisation of numeric algebraic denominators (with opt-in symbolic conjugates), and reduction of Gamma, factorial, binomial, pochhammer and beta ratios. All three run inside simplify (options denest, rationalize, gamma) and are available as functions; Mathematica's Simplify does none of them.

## Radicals

- [`rationalize_denominator`](rationalize_denominator.md) — write numeric algebraic denominators over a rational denominator.
- [`denest_radicals`](denest_radicals.md) — replace nested square and cube roots of numeric algebraic numbers by denested forms.

## Gamma functions

- [`gamma_simplify`](gamma_simplify.md) — reduce ratios and products of Gamma, factorial, binomial, pochhammer and beta.

## Tutorial

These tools tidy the radicals and Gamma functions that come out of loop and phase-space calculations: a threshold
written as sqrt(3 + 2 sqrt(2)), a denominator 1/(sqrt(x) + sqrt(y)), a ratio of Gamma functions with shifted
arguments. They run inside `simplify`, and each can be switched off by an option.

```python
from wolfsymb import *
x = symbol("x")
simplify(parse("sqrt(3 + 2*sqrt(2))"))                  # sqrt(2) + 1
simplify(parse("1/(1 + sqrt(2))"))                      # sqrt(2) - 1
gamma_simplify(gamma(x + 3) / gamma(x + 1))             # (x + 1)(x + 2)
gamma_simplify(gamma(x) * gamma(1 - x))                 # pi / sin(pi x)
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) for the exact value of a radical, and
[Special values](guide-special-values.md) for Gamma at half-integers.
