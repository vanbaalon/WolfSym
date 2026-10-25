# expIntegralEi

> `expIntegralEi(z)`  
> the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt.
>
> `expIntegralE(n, z)`  
> E_n(z) = ∫₁^∞ e^(−zt) t^(−n) dt.

*Module:* `wolfsymb`

## Details

- Cut z ∈ (−∞, 0) (Ei) and z ∈ (−∞, 0] (E_n at non-integer n), as Mathematica. Ei′ = eᶻ/z, d/dz E_n = −E_{n−1}; d/dn is a derivative head. Mathematica `ExpIntegralEi`, `ExpIntegralE[n, z]`. No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `ExpIntegralEi[z]`.

## Examples

### Basic examples

```python
evaluate(expIntegralEi(1), backend='arb', digits=20)
```
```text
= 1.8951178163559367555
```

```python
diff(expIntegralE(3, x), x)
```
```text
= -expIntegralE(2, x)
```

```python
evaluate(expIntegralEi(-1), backend='arb', digits=15)
```
```text
= -0.219383934395520
```

### Scripts

```ws
N(expIntegralEi(1), 10)
N(expIntegralE(2, 1), 10)
```
```text
1.895117816
0.1484955068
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
