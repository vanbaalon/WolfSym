# hypergeometric2F1Regularized

> `hypergeometric2F1Regularized(a, b, c, z)`  
> ₂F₁(a, b; c; z)/Γ(c), entire in a, b and c.

*Module:* `wolfsymb`

## Details

- At c = −m: (a)_{m+1}(b)_{m+1} z^(m+1)/(m+1)! ₂F₁(a+m+1, b+m+1; m+2; z); 0 when an upper parameter terminates the series first. Same cut as 2F1.
- Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series (Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).
- d/dz is a closed form (contract §1: d/dz pFq = ∏a/∏b · pFq(a+1; b+1; z)); a derivative in a parameter is an unevaluated derivative head (HG4 computes them). `series` in z: the coefficients at z = 0, Taylor coefficients from d/dz at other regular points; branch points and cut points are refused (germs: HG3).
- Mathematica `Hypergeometric2F1Regularized[a, b, c, z]`; LaTeX ₂F̃₁(a, b; c; z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometric2F1Regularized`.

## Examples

### Basic examples

```python
hypergeometric2F1Regularized(a, b, -2, 0)
```
```text
= 0
```

```python
evaluate(hypergeometric2F1Regularized(1, Fraction(1, 3), -2, Fraction(1, 2)), backend='arb', digits=20)
```
```text
= 1.3065847924835721709
```

```python
hyper_simplify(hypergeometric2F1Regularized(1, 1, 0, x))
```
```text
= x / (1 - x)^2
```

### Scripts

```ws
N(hypergeometric2F1Regularized(1, 1/3, -2, 1/2), 15)
```
```text
1.30658479248357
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
