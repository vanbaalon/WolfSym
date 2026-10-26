# hypergeometricPFQ

> `hypergeometricPFQ(a_list, b_list, z)`  
> the generalized hypergeometric function ₚF_q(a₁…aₚ; b₁…b_q; z) = Σ ∏(aᵢ)ₖ/∏(bⱼ)ₖ zᵏ/k!.

*Module:* `wolfsymb`

## Details

- Stored as the reserved variadic head hypergeometricPFQ(p, q, a₁…aₚ, b₁…b_q, z) (version 1 of the head in CBOR and FacetIR); (p, q) = (0, 1), (1, 1), (2, 1) normalise to the fixed heads. Printed in Mathematica as HypergeometricPFQ[{a…}, {b…}, z].
- Values: p ≤ q entire (acb_hypgeom_pfq); p = q + 1 for |z| < 1 (and 1F0 = (1 − z)^(−a) everywhere); continuation of q+1Fq beyond the unit disc and the value at z = 1 are HG3/HG4 work and raise `NoCertifiedMethod`, as do non-terminating p > q + 1 series (no value without a stated summation).
- Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series (Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).
- The ordinary function raises `ParameterPole` (E_PARAMETER_POLE) at a lower parameter 0, −1, −2, … unless the series terminates first; the Regularized form is finite there. In batches a parameter pole is `nonfinite`.
- d/dz in closed form; a derivative in a parameter raises (HG4: parameter jets). Series in z at 0.
- Mathematica `HypergeometricPFQ[{a..}, {b..}, z]`; LaTeX ₚF_q(a; b; z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometricPFQ`.

## Examples

### Basic examples

```python
hypergeometricPFQ([1, 2, 3], [4, 5], x)
```
```text
= hypergeometricPFQ(3, 2, 1, 2, 3, 4, 5, x)
```

```python
hypergeometricPFQ([a, b], [c], x)
```
```text
= hypergeometric2F1(a, b, c, x)
```

```python
evaluate(hypergeometricPFQ([1, 2, 3], [Fraction(5, 2), Fraction(7, 2)], Fraction(1, 3)), backend='arb', digits=25)
```
```text
= 1.308411894474633687213174
```

```python
diff(hypergeometricPFQ([1, a, 2], [b, 3], x), x)
```
```text
= 2 * a * hypergeometricPFQ(3, 2, 2, a + 1, 3, b + 1, 4, x) / (3 * b)
```

### Scope

```python
to_mathematica(hypergeometricPFQ([1, 2, 3], [4, 5], x))
```
```text
= HypergeometricPFQ[{1, 2, 3}, {4, 5}, x]
```

```python
series(hypergeometricPFQ([1, 2, 3], [4, 5], x), x, 0, 2)
```
```text
= 1 + 3 * x / 10 + 3 * x^2 / 25 + O(x^3)
```

```python
evaluate(hypergeometricPFQ([-2, 1, 1], [], 5), backend='arb')
```
```text
= 91.0000000000000000000000000000
```

### Possible issues

```python
# raises: 3F2 beyond the unit disc needs analytic continuation (HG3/HG4)
evaluate(hypergeometricPFQ([1, 2, 3], [4, 5], 2), backend='arb')
```
```text
! NoCertifiedMethod: hypergeometricPFQ: |z| >= 1 for a q+1Fq series needs analytic continuation (not available yet: HG3/HG4)
```

### Scripts

```ws
hypergeometricPFQ({1, 2, 3}, {4, 5}, x)
N(hypergeometricPFQ({1, 2, 3}, {5/2, 7/2}, 1/3), 15)
```
```text
hypergeometricPFQ(3, 2, 1, 2, 3, 4, 5, x)
1.30841189447463
```

## Errors

- `E_PARAMETER_POLE`: a lower parameter at a pole of the ordinary function
- `E_NO_CERTIFIED_METHOD`: q+1Fq with |z| >= 1, or a divergent p > q + 1 series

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
