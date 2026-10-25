# evaluate

> `evaluate(e, {x: v, ...})`  
> substitutes exact values (backend "exact", the default) and returns an expression.
>
> `evaluate(e, backend="arb", digits=30)`  
> the numerical value in ball arithmetic, as a `Ball` with `digits` correct significant digits (Mathematica: `N[e, digits]`).

*Module:* `wolfsymb`

## Details

- `backend="arb"` needs a closed expression (free symbols raise `UnsupportedDomainError`; substitute first). It supports numbers, π, e, γ_E, the elementary functions, Γ, ζ, ψ⁽ᵐ⁾, Stieltjes constants, multiple zeta values and Euler sums (batched), η-functions, HPLs and Goncharov polylogarithms.
- The working precision is doubled until the requested accuracy is reached (`NumericalPrecisionError` after 8 attempts: exact zeros that L0 does not see, singular or ill-conditioned values). A ball around 0 that is small enough is returned as 0.
- The result is certified (`Ball.certified`) unless an η-word of depth ≥ 2 was summed with an estimated tail.
- It is never used to decide exact equality (see `equivalent`).
- Python floats are never accepted (`ExactnessError`): give rationals as `Fraction` or `rational(p, q)`.
- `digits` is between 1 and 100000.

## Examples

### Basic examples

```python
evaluate(sin(x) + y, {x: 1, y: 2})
```
```text
= sin(1) + 2
```

```python
evaluate(x**2 + 1, {x: Fraction(1, 2)})
```
```text
= 5/4
```

```python
evaluate(exp(pi * sqrt(163)), backend='arb', digits=40)
```
```text
= 262537412640768743.9999999999992500725972
```

### Scope

```python
evaluate(gamma(Fraction(1, 3)), backend='arb', digits=30)
```
```text
= 2.67893853470774763365569294097
```

```python
evaluate(log(-2), backend='arb', digits=20)
```
```text
= 0.69314718055994530942 + 3.1415926535897932385*I
```

```python
evaluate(zeta(3), backend='arb', digits=50)
```
```text
= 1.2020569031595942853997381615114499907649862923405
```

```python
evaluate(zeta(5, 3), backend='arb', digits=30)
```
```text
= 0.0377076729848475440113047822937
```

The Stieltjes constant gamma_1 from the Laurent series of zeta at 1:


```python
evaluate(-series(zeta(1 + x), x, 0, 1).coefficient(1), backend='arb', digits=20)
```
```text
= -0.072815845483676724861
```

```python
evaluate(hpl(Fraction(1, 2), 0, 1), backend='arb', digits=20)
```
```text
= 0.58224052646501250590
```

### Options

```python
evaluate(x + 1, substitutions={x: 2}, backend='exact')
```
```text
= 3
```

### Properties and relations

Cancellations to zero are recognised within the requested accuracy:


```python
evaluate(sin(1)**2 + cos(1)**2 - 1, backend='arb', digits=20).radius < 1e-20
```
```text
= True
```

eta words of depth >= 2 are summed with an estimated tail (not certified):


```python
evaluate(eta(Fraction(1, 2) + I, 2, 1), backend='arb', digits=10).certified
```
```text
= False
```

### Possible issues

```python
# raises: substitute values first
evaluate(x + 1, backend='arb')
```
```text
! UnsupportedDomainError: evaluate: free symbol 'x'; substitute values first
```

```python
# raises: Python floats are not exact
evaluate(sin(x), {x: 0.5})
```
```text
! ExactnessError: Python floats and complex numbers are not converted to exact numbers; use rational(p, q) or I
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `substitutions` | Mapping \| None | `None` | a mapping symbol -> value applied first |
| `backend` | str | `'exact'` | ``backend="exact"`` substitutes and returns an expression (a number when nothing symbolic is left); ``backend="arb"`` returns a Ball with ``digits`` significant digits. |
| `digits` | int | `30` | ``backend="exact"`` substitutes and returns an expression (a number when nothing symbolic is left); ``backend="arb"`` returns a Ball with ``digits`` significant digits. |

## Algorithms and credits

- Ball (midpoint–radius) arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision
  midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66 (2017),
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831). Elementary functions, Γ (`acb_gamma`), ζ (`acb_zeta`),
  ψ⁽ᵐ⁾ (`acb_polygamma`) and Stieltjes constants (`acb_dirichlet_stieltjes`) are Arb's.
- The precision starts at about 3.32 × digits + 36 bits and is doubled (up to 8 times) until the ball
  has the requested relative accuracy; a ball around 0 with radius below 2^−(3.32·digits + 4) counts as 0.

## Related functions

[`Ball`](Ball.md) · [`substitute`](substitute.md) · [`equivalent`](equivalent.md) · [`polylog.mzv`](polylog.mzv.md) · [`codegen.compile`](codegen.compile.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
