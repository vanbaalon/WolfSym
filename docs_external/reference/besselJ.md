# besselJ

> `besselJ(nu, z), besselY(nu, z)`  
> Bessel functions of the first and second kind.
>
> `besselI(nu, z), besselK(nu, z)`  
> modified Bessel functions.

*Module:* `wolfsymb`

## Details

- Order first, as Mathematica's `BesselJ[nu, z]`. Principal values: cut z ∈ (−∞, 0] (for J and I only at non-integer order); values on the cut agree with Mathematica.
- L0: J_n(0) = I_n(0) = [n = 0] for integer n. d/dz: J′ = (J_{ν−1} − J_{ν+1})/2 (also Y), I′ = (I_{ν−1} + I_{ν+1})/2, K′ = −(K_{ν−1} + K_{ν+1})/2; d/dν is an unevaluated derivative head.
- Real C code for J and Y with an integer order only (POSIX `jn`, `yn`); I, K and complex code are unsupported.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `BesselJ[nu, z]`.

## Examples

### Basic examples

```python
evaluate(besselJ(0, 1), backend='arb', digits=20)
```
```text
= 0.76519768655796655145
```

```python
nu = symbol('nu')
diff(besselK(nu, x), x)
```
```text
= -besselK(nu - 1, x) / 2 - besselK(nu + 1, x) / 2
```

```python
series(besselJ(0, x), x, 0, 6)
```
```text
= 1 - x^2 / 4 + x^4 / 64 - x^6 / 2304 + O(x^7)
```

```python
evaluate(besselJ(Fraction(1, 3), -2), backend='arb', digits=15)
```
```text
= 0.221469909074288 + 0.383597134864327*I
```

### Scripts

```ws
N(besselJ(0, 1), 10)
N(besselY(0, 1), 10)
N(besselI(0, 1), 10)
N(besselK(0, 1), 10)
```
```text
0.7651976866
0.08825696422
1.266065878
0.4210244382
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
