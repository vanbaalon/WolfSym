# polyLog

> `polyLog(s, z)`  
> the polylogarithm Li_s(z) = Σ_{k≥1} zᵏ/kˢ, order first; polyLog(2, z) is the dilogarithm.

*Module:* `wolfsymb`

## Details

- Order first, as Mathematica's `PolyLog[s, z]` (the 3-argument Nielsen form is not a head). Cut z ∈ (1, ∞). L0: Li_s(0) = 0, Li₁(z) = −log(1 − z), Li₀(z) = z/(1 − z), Li_s(1) = ζ(s) for integer s ≥ 2. d/dz Li_s = Li_{s−1}(z)/z (so d/dz Li₂(z) = −log(1 − z)/z); d/ds is a derivative head. Values: Arb `acb_polylog`. Answers of `integrate`: ∫log(x)/(1 − x) = Li₂(1 − x), ∫log(1 + x)/x = −Li₂(−x). LaTeX Li_s. Harmonic polylogarithms: `hpl` (Li₂(x) = H(0, 1; x)).
- Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the backends: real C code only where libm has the function.
- Mathematica: `PolyLog[s, z]`.

## Examples

### Basic examples

```python
polyLog(2, 1)
```
```text
= zeta(2)
```

```python
evaluate(polyLog(2, Fraction(1, 2)), backend='arb', digits=20)
```
```text
= 0.58224052646501250590
```

```python
diff(polyLog(3, x), x)
```
```text
= polyLog(2, x) / x
```

```python
integrate(log(x)/(1 - x), x)
```
```text
= polyLog(2, 1 - x)
```

### Scope

```python
polyLog(1, x)
```
```text
= -log(1 - x)
```

```python
integrate(x*exp(x)/(1 + exp(x)), x)
```
```text
= x * log(exp(x) + 1) + polyLog(2, -exp(x))
```

```python
evaluate(polyLog(2, 3), backend='arb', digits=15)
```
```text
= 2.32018042331310 + -3.45139229522320*I
```

### Scripts

```ws
polyLog(2, 1)
N(polyLog(2, 1/2), 10)
```
```text
zeta(2)
0.5822405265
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
