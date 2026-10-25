# conjugate

> `conjugate(z)`  
> the complex conjugate of z.

*Module:* `wolfsymb`

## Details

- L0: exact on Gaussian numbers; conjugate(conjugate(z)) = z; conjugate(x) = x for x known real; conjugate(c u) = conjugate(c) conjugate(u) for a number c.
- Not holomorphic: derivatives use the rules for a real variable (`symbol('x', real=True)`); with respect to a variable not known to be real the derivative stays unevaluated (a derivative head, as Mathematica's `Re'[z]`), and evaluating it is unsupported.
- Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.
- Mathematica: `Conjugate[z]`.

## Examples

### Basic examples

```python
conjugate(3 + 4*I), conjugate(conjugate(u)), conjugate((2 + I)*u)
```
```text
= (3 - 4 * I, u, (2 - I) * conjugate(u))
```

### Scripts

```ws
conjugate(3 + 4 I)
conjugate(conjugate(u))
```
```text
3 - 4 * I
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
