# Ball

> `Ball`  
> a numerical value in ball arithmetic returned by `evaluate(..., backend="arb")`: decimal midpoints and a radius.

*Module:* `wolfsymb`

## Details

- Fields: `real`, `imag` (midpoints as decimal strings with the requested significant digits), `radius` (a float: the larger of the real and imaginary radii, an upper bound that saturates at 2^-1000 for tiny radii and is inf beyond the double range), `certified` (True when every truncation error is bounded), `rad` (the same radius exactly, "m e" = m·2^e).
- `radius_exact` (a Fraction), `radius_log10` and `radius_text` ("1.01e-1004", rounded up) give the radius at any magnitude; the repr shows `radius_text`.
- `str(b)` gives the midpoint (`re + im*I` when complex); `complex(b)` and `float(b)` (real values only; `TypeError` otherwise) give double-precision approximations.

## Examples

### Basic examples

```python
b = evaluate(gamma(Fraction(1, 3)), backend='arb', digits=25)
str(b)
```
```text
= 2.678938534707747633655693
```

```python
b.radius < 1e-25, b.certified
```
```text
= (True, True)
```

```python
float(b)
```
```text
= 2.6789385347077475
```

### Scope

```python
c = evaluate(log(-2), backend='arb', digits=15)
c.real, c.imag, complex(c)
```
```text
= ('0.693147180559945', '3.14159265358979', (0.6931471805599453+3.141592653589793j))
```

```python
# radii far outside the double range
h = evaluate(exp(1000), backend='arb', digits=20)
h.radius, h.radius_text, h.radius_log10
```
```text
= (inf, '2.41e+403', 403.3818876064124)
```

```python
evaluate(gamma(Fraction(1, 3)), backend='arb', digits=400).radius_text
```
```text
= 1.54e-410
```

### Possible issues

```python
# raises: the value is not real
float(evaluate(log(-2), backend='arb'))
```
```text
! TypeError: the value is not real
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `certified` | bool | `True` | ``certified`` is True when the ball is a proved enclosure (every truncation error bounded); False when a tail was only estimated (eta words of depth >= 2). |
| `rad` | str | `''` |  |

## Algorithms and credits

- Ball (midpoint–radius) arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision
  midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66 (2017),
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831). Elementary functions, Γ (`acb_gamma`), ζ (`acb_zeta`),
  ψ⁽ᵐ⁾ (`acb_polygamma`) and Stieltjes constants (`acb_dirichlet_stieltjes`) are Arb's.
- The precision starts at about 3.32 × digits + 36 bits and is doubled (up to 8 times) until the ball
  has the requested relative accuracy; a ball around 0 with radius below 2^−(3.32·digits + 4) counts as 0.

## Related functions

[`evaluate`](evaluate.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
