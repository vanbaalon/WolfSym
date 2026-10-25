# erf

> `erf(z)`  
> the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire).
>
> `erfc(z)`  
> 1 − erf(z).

*Module:* `wolfsymb`

## Details

- L0: erf(0) = 0, erfc(0) = 1. Derivative 2/√π e^(−z²); series through closed-form derivatives. Mathematica `Erf`, `Erfc`; LaTeX erf, erfc. Real C code: C99 `erf`, `erfc`.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `Erf[z]`.

## Examples

### Basic examples

```python
evaluate(erf(Fraction(1, 2)), backend='arb', digits=20)
```
```text
= 0.52049987781304653768
```

```python
diff(erf(x), x)
```
```text
= 2 * exp(-x^2) / sqrt(pi)
```

```python
series(erf(x), x, 0, 6)
```
```text
= 2 * x / sqrt(pi) - 2 * x^3 / (3 * sqrt(pi)) + x^5 / (5 * sqrt(pi)) + O(x^7)
```

### Scripts

```ws
erf(0)
erfc(0)
N(erf(1), 12)
N(erfc(1), 12)
```
```text
0
1
0.842700792950
0.157299207050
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
