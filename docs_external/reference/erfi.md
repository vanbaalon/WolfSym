# erfi

> `erfi(z)`  
> the imaginary error function erfi(z) = −i erf(iz) = 2/√π ∫₀ᶻ e^(t²) dt (entire).

*Module:* `wolfsymb`

## Details

- ∫e^(x²) = √π erfi(x)/2. L0: erfi(0) = 0. Derivative 2/√π e^(z²). Mathematica `Erfi`; LaTeX erfi. No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `Erfi[z]`.

## Examples

### Basic examples

```python
evaluate(erfi(1), backend='arb', digits=20)
```
```text
= 1.6504257587975428760
```

```python
integrate(exp(x**2), x)
```
```text
= sqrt(pi) * erfi(x) / 2
```

```python
diff(erfi(x), x)
```
```text
= 2 * exp(x^2) / sqrt(pi)
```

### Scripts

```ws
erfi(0)
N(erfi(1), 10)
```
```text
0
1.650425759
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
