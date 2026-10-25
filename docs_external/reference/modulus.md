# modulus

> `modulus(z)`  
> the modulus |z|; `wolfsymb.abs(z)` is the same for expressions (and Python's `abs` on Python numbers, so `from wolfsymb import *` leaves `abs(-3)` alone).

*Module:* `wolfsymb`

## Details

- L0: |a + bI| = sqrt(a² + b²) exactly (abs(3 + 4I) = 5, abs(1 + I) = sqrt(2)); |x| = x for positive and −x for negative symbols; abs(abs(z)) = abs(z); abs(conjugate(z)) = abs(z); abs(r u) = |r| abs(u) for real r.
- d|f| = re(conjugate(f) f′)/|f| with respect to a real variable (undefined where f = 0).
- Not holomorphic: derivatives use the rules for a real variable (`symbol('x', real=True)`); with respect to a variable not known to be real the derivative stays unevaluated (a derivative head, as Mathematica's `Re'[z]`), and evaluating it is unsupported.
- Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.
- Mathematica: `Abs[z]`.

## Examples

### Basic examples

```python
abs(3 + 4*I), abs(1 + I), abs(-2*u)
```
```text
= (5, sqrt(2), 2 * abs(u))
```

```python
p = symbol('p', positive=True)
abs(p), abs(-p)
```
```text
= (p, p)
```

```python
x = symbol('x', real=True)
diff(abs(x**2 + I*x), x)
```
```text
= re((x^2 - I * x) * (2 * x + I)) / abs(x^2 + I * x)
```

### Scripts

```ws
abs(3 + 4 I)
abs(-2 u)
```
```text
5
2 * abs(u)
```

## Algorithms and credits

- Exact values (L0): sin, cos and tan at rational multiples of π with denominator 1, 2, 3, 4 or 6;
  exp(iqπ) for integer and half-integer q; principal branches as in Mathematica (log(−1) = iπ).
- Series through the lazy engine (see `series`); high numeric orders through FLINT's `fmpq_poly_*_series`.
- Numerical values: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831)).

## Related functions

[`series`](series.md) · [`diff`](diff.md) · [`evaluate`](evaluate.md) · [`limit`](limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
