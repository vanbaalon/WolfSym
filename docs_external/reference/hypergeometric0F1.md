# hypergeometric0F1

> `hypergeometric0F1(b, z)`  
> the confluent hypergeometric limit function ₀F₁(; b; z) = Σ zᵏ/((b)ₖ k!).

*Module:* `wolfsymb`

## Details

- Entire in z; 0F1(; ν+1; −z²/4) = Γ(ν+1) (z/2)^(−ν) J_ν(z) (hyper_simplify writes the Bessel form).
- Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series (Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).
- The ordinary function raises `ParameterPole` (E_PARAMETER_POLE) at a lower parameter 0, −1, −2, … unless the series terminates first; the Regularized form is finite there. In batches a parameter pole is `nonfinite`.
- d/dz is a closed form (contract §1: d/dz pFq = ∏a/∏b · pFq(a+1; b+1; z)); a derivative in a parameter is an unevaluated derivative head (HG4 computes them). `series` in z: the coefficients at z = 0, Taylor coefficients from d/dz at other regular points; branch points and cut points are refused (germs: HG3).
- Mathematica `Hypergeometric0F1[b, z]`; LaTeX ₀F₁(; b; z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometric0F1`.

## Examples

### Basic examples

```python
hypergeometric0F1(b, 0)
```
```text
= 1
```

```python
evaluate(hypergeometric0F1(Fraction(1, 3), 2), backend='arb', digits=25)
```
```text
= 12.99753821569410448569811
```

```python
diff(hypergeometric0F1(b, x), x)
```
```text
= hypergeometric0F1(b + 1, x) / b
```

```python
series(hypergeometric0F1(b, x), x, 0, 2)
```
```text
= 1 + x / b + x^2 / (2 * (b^2 + b)) + O(x^3)
```

### Scope

```python
hyper_simplify(hypergeometric0F1(b, -x**2/4))
```
```text
= (1/2)^(1 - b) * x^(1 - b) * Gamma(b) * besselJ(b - 1, x)
```

### Possible issues

```python
# raises: a lower parameter at a pole: ParameterPole (the regularized form is finite)
evaluate(hypergeometric0F1(-2, Fraction(1, 3)), backend='arb')
```
```text
! ParameterPole: hypergeometric0F1: the lower parameter -2 is a pole of the ordinary function (the series reaches a zero denominator before it terminates); hypergeometric0F1Regularized is finite there
```

### Scripts

```ws
hypergeometric0F1(b, 0)
N(hypergeometric0F1(1/3, 2), 15)
```
```text
1
12.9975382156941
```

## Errors

- `E_PARAMETER_POLE`: a lower parameter at a pole of the ordinary function

## Algorithms and credits

- Values: F. Johansson, "Computing hypergeometric functions rigorously", ACM Trans. Math. Softw. 45 (2019),
  [arXiv:1606.06977](https://arxiv.org/abs/1606.06977); FLINT/Arb `acb_hypgeom_0f1`, `_1f1`, `_u`, `_2f1`
  (with the flags for exact integer parameter differences), `_pfq`.
- Conventions and identities: NIST DLMF chapters 13 (Kummer), 15 (Gauss), 16 (generalized), 10 (Bessel),
  [dlmf.nist.gov](https://dlmf.nist.gov); Mathematica's documentation of Hypergeometric2F1 etc.
- Oracle: Mathematica 15.0.1 (tests/fixtures/hypergeom/reference.json, 341 points, 50 digits).

## Related functions

[`hyper`](hyper.md) · [`hyper_eval`](hyper_eval.md) · [`hyper_simplify`](hyper_simplify.md)

## Guides

[Hypergeometric functions](guide-hypergeometric.md)
