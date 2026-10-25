# arg

> `arg(z)`  
> the principal argument of z, in (−π, π].

*Module:* `wolfsymb`

## Details

- L0: exact on the axes and at multiples of π/4, otherwise atan(b/a) with the quadrant correction (arg(1 + 2I) = atan(2)); arg(p) = 0, arg(−p) = π for a positive symbol p.
- The negative real axis belongs to the upper side: arg(−1) = π. Approached from below the value tends to −π.
- arg(0) is undefined: it stays `arg(0)` and evaluation raises `UndefinedValueError` (never 0). A ball that cannot be separated from 0, or from the cut (−∞, 0], raises `NumericalPrecisionError`. Generated C code gives NAN at 0.
- d arg(f) = im(f′/f) with respect to a real variable.
- Not holomorphic: derivatives use the rules for a real variable (`symbol('x', real=True)`); with respect to a variable not known to be real the derivative stays unevaluated (a derivative head, as Mathematica's `Re'[z]`), and evaluating it is unsupported.
- Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.
- Mathematica: `Arg[z]`.

## Examples

### Basic examples

```python
arg(I), arg(-1), arg(-2 - 2*I), arg(1 + 2*I)
```
```text
= (pi / 2, pi, -3 * pi / 4, atan(2))
```

```python
evaluate(arg(-1 + Fraction(1, 10**20)*I), backend='arb', digits=20)
```
```text
= 3.1415926535897932385
```

### Possible issues

arg(0) is undefined:


```python
arg(0)
```
```text
= arg(0)
```

### Scripts

```ws
arg(I)
arg(-1)
arg(1 + I)
```
```text
pi / 2
pi
pi / 4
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
