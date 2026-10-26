# hypergeometricPFQRegularized

> `hypergeometricPFQRegularized(a_list, b_list, z)`  
> ₚF_q(a; b; z)/∏Γ(bⱼ), finite at the lower-parameter poles.

*Module:* `wolfsymb`

## Details

- With lower poles −mⱼ the series starts at K = max mⱼ + 1: z^K ∏(a)_K/(K! ∏Γ(b+K)) times a (p+1)F(q+1). Same layout and limits as hypergeometricPFQ.
- Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series (Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).
- Mathematica `HypergeometricPFQRegularized[{a..}, {b..}, z]`; LaTeX ₚF̃_q(a; b; z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometricPFQRegularized`.

## Examples

### Basic examples

```python
evaluate(hypergeometricPFQRegularized([1, 2, 3], [4, -1], Fraction(1, 2)), backend='arb', digits=20)
```
```text
= 1.4578706662452502959
```

```python
hypergeometricPFQRegularized([a], [b, c], 0)
```
```text
= 1 / (Gamma(b) * Gamma(c))
```

### Scripts

```ws
N(hypergeometricPFQRegularized({1, 2, 3}, {4, -1}, 1/2), 15)
```
```text
1.45787066624525
```

## Errors

- `E_NO_CERTIFIED_METHOD`: as hypergeometricPFQ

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
