# ellipticK

> `ellipticK(m)`  
> the complete elliptic integral of the first kind, parameter m.
>
> `ellipticE(m)`  
> the complete elliptic integral of the second kind.

*Module:* `wolfsymb`

## Details

- Parameter m, as Mathematica's `EllipticK[m]` (not the modulus k = √m). Cut m ∈ (1, ∞); on it the values agree with Mathematica (K(2) = 1.3110… − 1.3110… i). K(1) is infinite. ellipticE has two forms by arity, as in Mathematica: ellipticE(m) is the complete integral, ellipticE(phi, m) the incomplete one (see `ellipticF`); Π is `ellipticPi`.
- L0: K(0) = E(0) = π/2, E(1) = 1. K′(m) = (E − (1 − m)K)/(2m(1 − m)), E′(m) = (E − K)/(2m). No C code.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `EllipticK[m]`.

## Examples

### Basic examples

```python
evaluate(ellipticK(Fraction(1, 2)), backend='arb', digits=20)
```
```text
= 1.8540746773013719184
```

```python
diff(ellipticE(x), x)
```
```text
= (ellipticE(x) - ellipticK(x)) / (2 * x)
```

```python
evaluate(ellipticK(2), backend='arb', digits=15)
```
```text
= 1.31102877714606 + -1.31102877714606*I
```

### Scripts

```ws
ellipticK(0)
N(ellipticK(1/2), 10)
N(ellipticE(1/2), 10)
```
```text
pi / 2
1.854074677
1.350643881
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
