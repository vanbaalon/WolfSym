# evaluate_mod

> `evaluate_mod(e, vars, points, p)`  
> the values of a rational expression at many integer points modulo a prime p < 2⁶²; `None` where a denominator vanishes.

*Module:* `wolfsymb`

## Details

- Each row of `points` gives the values of `vars`; values are reduced mod p first.
- `I` requires p ≡ 1 (mod 4) and maps to the square root of −1 returned by FLINT's `n_sqrtmod`.
- Calls, constants (π, e, …) and non-integer powers raise `UnsupportedDomainError`.
- The expression is compiled once into a straight-line program over its DAG; the points are evaluated in word-size modular arithmetic. Use it for fast per-step checks; `equivalent` remains the exact decision.

## Examples

### Basic examples

```python
evaluate_mod((x**2 + 1)/(x - 1), [x], [[2], [1], [3]], 13)
```
```text
= [5, None, 5]
```

### Scope

```python
evaluate_mod(x*y/3 - 1, [x, y], [[1, 3], [2, 5]], 101)
```
```text
= [0, 36]
```

```python
evaluate_mod(x**2 + I, [x], [[1], [2]], 13)
```
```text
= [6, 9]
```

### Applications

A probabilistic identity check: a nonzero rational function of degree d vanishes at a random point with probability <= d/p:


```python
import random
random.seed(1)
p = 2**61 - 1
pts = [[random.randrange(p) for _ in range(2)] for _ in range(5)]
evaluate_mod(1/(x - y) - 1/(x + y) - 2*y/(x**2 - y**2), [x, y], pts, p)
```
```text
= [0, 0, 0, 0, 0]
```

### Possible issues

```python
# raises: I needs p = 1 mod 4
evaluate_mod(x**2 + I, [x], [[1]], 11)
```
```text
! UnsupportedDomainError: evaluate_mod: I needs a prime p = 1 mod 4
```

```python
# raises: functions are not evaluated modulo p
evaluate_mod(sin(x), [x], [[1]], 13)
```
```text
! UnsupportedDomainError: evaluate_mod: functions and constants are not supported
```

## Algorithms and credits

- Word-size modular arithmetic with FLINT's `n_mulmod2_preinv`, `n_invmod` and `n_sqrtmod`.
- Probabilistic identity testing: J. T. Schwartz, *Fast probabilistic algorithms for verification of polynomial
  identities*, J. ACM 27 (1980), [doi:10.1145/322217.322225](https://doi.org/10.1145/322217.322225); R. Zippel (1979).

## Related functions

[`equivalent`](equivalent.md) · [`together`](together.md) · [`solve_linear`](solve_linear.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
