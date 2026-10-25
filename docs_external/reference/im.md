# im

> `im(z)`  
> the imaginary part of z.

*Module:* `wolfsymb`

## Details

- L0: exact on Gaussian numbers; im(x) = 0 for x known real; im(conjugate(z)) = −im(z); im(r u) = r im(u) for real r.
- Not holomorphic: derivatives use the rules for a real variable (`symbol('x', real=True)`); with respect to a variable not known to be real the derivative stays unevaluated (a derivative head, as Mathematica's `Re'[z]`), and evaluating it is unsupported.
- Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.
- Mathematica: `Im[z]`.

## Examples

### Basic examples

```python
im(3 + 4*I), im(conjugate(u))
```
```text
= (4, -im(u))
```

```python
x = symbol('x', real=True)
im(x), im(3*I*x**2 + 2*x)
```
```text
= (0, 3 * x^2)
```

### Scripts

```ws
im(3 + 4 I)
im(conjugate(u))
```
```text
4
0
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
