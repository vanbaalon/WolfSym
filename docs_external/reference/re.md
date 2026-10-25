# re

> `re(z)`  
> the real part of z.

*Module:* `wolfsymb`

## Details

- L0: exact on Gaussian numbers (re(3 + 4I) = 3); re(x) = x for x known real (real-assumed symbols, real constants, projections, real functions of them); re(conjugate(z)) = re(z); re(r u) = r re(u) for real r; re of a sum of known-real terms with Gaussian coefficients takes the real parts of the coefficients.
- Not holomorphic: derivatives use the rules for a real variable (`symbol('x', real=True)`); with respect to a variable not known to be real the derivative stays unevaluated (a derivative head, as Mathematica's `Re'[z]`), and evaluating it is unsupported.
- Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.
- Mathematica: `Re[z]`.

## Examples

### Basic examples

```python
re(3 + 4*I), re(conjugate(u)), re(2*u)
```
```text
= (3, re(u), 2 * re(u))
```

```python
x = symbol('x', real=True)
re(3*I*x**2 + 2*x)
```
```text
= 2 * x
```

```python
diff(re(x**2 + I*x**3), x)
```
```text
= 2 * x
```

### Scope

```python
evaluate(re(exp(I)), backend='arb', digits=20)
```
```text
= 0.54030230586813971740
```

### Scripts

```ws
re(3 + 4 I)
re(conjugate(u))
```
```text
3
u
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
