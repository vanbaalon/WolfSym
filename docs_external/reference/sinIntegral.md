# sinIntegral

> `sinIntegral(z)`  
> the sine integral Si(z) = ∫₀ᶻ sin(t)/t dt (entire).
>
> `cosIntegral(z)`  
> the cosine integral Ci(z) = γ + log z + ∫₀ᶻ (cos t − 1)/t dt.
>
> `sinhIntegral(z), coshIntegral(z)`  
> the hyperbolic sine and cosine integrals Shi, Chi.

*Module:* `wolfsymb`

## Details

- Answers of `integrate` (plan P7): ∫sin(x)/x = Si(x), ∫cos(x)/x = Ci(x), ∫sinh(x)/x = Shi(x). Cut z ∈ (−∞, 0] for Ci and Chi (Ci(−x) = Ci(x) + iπ), as Mathematica; Si and Shi are entire, odd and real on the real line. L0: Si(0) = Shi(0) = 0. Derivatives sin(z)/z, cos(z)/z, sinh(z)/z, cosh(z)/z. Mathematica `SinIntegral`, `CosIntegral`, `SinhIntegral`, `CoshIntegral`; LaTeX Si, Ci, Shi, Chi. No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `SinIntegral[z]`.

## Examples

### Basic examples

```python
evaluate(sinIntegral(1), backend='arb', digits=20)
```
```text
= 0.94608307036718301494
```

```python
integrate(sin(x)/x, x)
```
```text
= sinIntegral(x)
```

```python
diff(cosIntegral(x**2), x)
```
```text
= 2 * cos(x^2) / x
```

```python
evaluate(cosIntegral(-1), backend='arb', digits=15)
```
```text
= 0.337403922900968 + 3.14159265358979*I
```

### Scope

```python
integrate(cosh(x)/x, x)
```
```text
= coshIntegral(x)
```

```python
series(sinIntegral(x), x, 1, 3)
```
```text
= sinIntegral(1) + sin(1) * (x - 1) + (x - 1)^2 * (cos(1) / 2 - sin(1) / 2) + (x - 1)^3 * (sin(1) / 6 - cos(1) / 3) + O((x - 1)^4)
```

### Scripts

```ws
N(sinIntegral(1), 10)
N(cosIntegral(1), 10)
N(sinhIntegral(1), 10)
N(coshIntegral(1), 10)
```
```text
0.9460830704
0.3374039229
1.057250875
0.8378669410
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
