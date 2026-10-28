# parabolicCylinderD

> `parabolicCylinderD(nu, z)`  
> Weber's parabolic cylinder function D_ν(z) (entire in z).

*Module:* `wolfsymb`

## Details

- Solves w″ + (ν + 1/2 − z²/4) w = 0 and decays for z → +∞; D_ν = U(−ν − 1/2, ·) in DLMF 12. Derivative d/dz D_ν(z) = z/2 D_ν(z) − D_(ν+1)(z) (DLMF 12.8.3); in ν a derivative head. `dsolve` writes Weber equations u″ = (α X² + δ) u with the pair D_ν(s X), D_(−ν−1)(i s X), s⁴ = 4α, as Mathematica's `DSolve`.
- Numerically (Arb): 2^(ν/2) e^(−z²/4) U(−ν/2, 1/2, z²/2) (Tricomi U) for Re z > 0, where D decays; elsewhere √π 2^(ν/2) e^(−z²/4) (M(−ν/2, 1/2, z²/2)/Γ((1−ν)/2) − √2 z M((1−ν)/2, 3/2, z²/2)/Γ(−ν/2)) with Kummer's M (DLMF 12.7.14, 12.4.1, 12.2.6–7). Checked against mpmath `pcfd` and Mathematica.
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `ParabolicCylinderD[nu, z]`.

## Examples

### Basic examples

```python
evaluate(parabolicCylinderD(Fraction(1, 3), 2), backend='arb', digits=20)
```
```text
= 0.47409275560253521396
```

```python
nu = symbol('nu')
diff(parabolicCylinderD(nu, x), x)
```
```text
= x * parabolicCylinderD(nu, x) / 2 - parabolicCylinderD(nu + 1, x)
```

```python
y = function('y', 1)
dsolve(diff(y(x), x, 2) - (x**2 + 2)*y(x), y(x))
```
```text
= C1 * parabolicCylinderD(-3/2, sqrt(2) * x) + C2 * parabolicCylinderD(1/2, I * sqrt(2) * x)
```

```ws
N(parabolicCylinderD(1/2, 3), 20)
```
```text
0.18488179000504490795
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
