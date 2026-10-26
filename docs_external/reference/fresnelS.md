# fresnelS

> `fresnelS(z)`  
> the Fresnel integral S(z) = ∫₀ᶻ sin(πt²/2) dt (entire).
>
> `fresnelC(z)`  
> C(z) = ∫₀ᶻ cos(πt²/2) dt.

*Module:* `wolfsymb`

## Details

- Mathematica's normalisation (`FresnelS`, `FresnelC`, as Arb with normalized = 1). ∫sin(x²) = √(π/2) S(√(2/π) x). L0: S(0) = C(0) = 0. LaTeX S, C. No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `FresnelS[z]`.

## Examples

### Basic examples

```python
evaluate(fresnelS(1), backend='arb', digits=20)
```
```text
= 0.43825914739035476608
```

```python
integrate(sin(x**2), x)
```
```text
= sqrt(2) * sqrt(pi) * fresnelS(sqrt(2) * x / sqrt(pi)) / 2
```

```python
diff(fresnelC(x), x)
```
```text
= cos(pi * x^2 / 2)
```

### Scripts

```ws
N(fresnelS(1), 10)
N(fresnelC(1), 10)
```
```text
0.4382591474
0.7798934004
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
