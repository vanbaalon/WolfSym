# logIntegral

> `logIntegral(z)`  
> the logarithmic integral li(z) = Ei(log z) = PV∫₀ᶻ dt/log t.

*Module:* `wolfsymb`

## Details

- ∫1/log(x) = li(x). Cut z ∈ (−∞, 0]; li(1) is infinite; real on (0, 1) and (1, ∞) (the principal value across 1), as Mathematica `LogIntegral`. L0: li(0) = 0. Derivative 1/log z. LaTeX li. No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `LogIntegral[z]`.

## Examples

### Basic examples

```python
evaluate(logIntegral(2), backend='arb', digits=20)
```
```text
= 1.0451637801174927848
```

```python
integrate(1/log(x), x)
```
```text
= logIntegral(x)
```

```python
diff(logIntegral(x), x)
```
```text
= 1 / log(x)
```

### Scripts

```ws
N(logIntegral(2), 10)
```
```text
1.045163780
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
