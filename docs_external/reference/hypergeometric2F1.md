# hypergeometric2F1

> `hypergeometric2F1(a, b, c, z)`  
> Gauss's hypergeometric function ₂F₁(a, b; c; z) = Σ (a)ₖ(b)ₖ/(c)ₖ zᵏ/k!.

*Module:* `wolfsymb`

## Details

- Principal branch: the cut z ∈ (1, ∞), continuous from below (as Mathematica and DLMF): the value at z = 3 is the limit from Im z < 0. Arb's continuation (transformations z ↦ 1−z, 1/z, 1/(1−z), z/(z−1) and corner cases) with the exact-integer-difference flags (a−b, c−a, c−b, a+b−c integer) when the differences are exact integers.
- z = 1: Gauss's sum when Re(c − a − b) > 0; otherwise the series diverges (no finite value).
- Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series (Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).
- The ordinary function raises `ParameterPole` (E_PARAMETER_POLE) at a lower parameter 0, −1, −2, … unless the series terminates first; the Regularized form is finite there. In batches a parameter pole is `nonfinite`.
- d/dz is a closed form (contract §1: d/dz pFq = ∏a/∏b · pFq(a+1; b+1; z)); a derivative in a parameter is an unevaluated derivative head (HG4 computes them). `series` in z: the coefficients at z = 0, Taylor coefficients from d/dz at other regular points; branch points and cut points are refused (germs: HG3).
- hyper_simplify: elementary (log, atan, asin, (1−z)^(−a)), elliptic K, E (parameter m), Gauss at z = 1, Kummer at z = −1, Gauss's second and Bailey's theorems at z = 1/2.
- Mathematica `Hypergeometric2F1[a, b, c, z]`; LaTeX ₂F₁(a, b; c; z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometric2F1`.

## Examples

### Basic examples

```python
hypergeometric2F1(a, b, c, 0)
```
```text
= 1
```

```python
evaluate(hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(1, 5), 3), backend='arb', digits=30)
```
```text
= -0.732757968130532859488002091513 + -0.675166690322385102319061462218*I
```

```python
diff(hypergeometric2F1(a, b, c, x), x)
```
```text
= a * b * hypergeometric2F1(a + 1, b + 1, c + 1, x) / c
```

```python
series(hypergeometric2F1(a, b, c, x), x, 0, 2)
```
```text
= 1 + a * b * x / c + x^2 * (a^2 * b^2 / 2 + a^2 * b / 2 + a * b^2 / 2 + a * b / 2) / (c^2 + c) + O(x^3)
```

### Scope

```python
evaluate(hypergeometric2F1(Fraction(1, 2), Fraction(1, 2), 2, 1), backend='arb', digits=20)
```
```text
= 1.2732395447351626862
```

```python
evaluate(hypergeometric2F1(Fraction(1, 3), Fraction(4, 3), Fraction(7, 3), 2 + I), backend='arb', digits=20)
```
```text
= 0.94361872832452370850 + 0.51754908877280189201*I
```

```python
evaluate(hypergeometric2F1(-2, Fraction(1, 3), -5, Fraction(3, 2)), backend='arb', digits=15)
```
```text
= 1.25000000000000
```

```python
to_mathematica(hypergeometric2F1(a, b, c, x)), latex(hypergeometric2F1(a, b, c, x))
```
```text
= ('Hypergeometric2F1[a, b, c, x]', '{}_{2}F_{1}\\left(a, b; c; x\\right)')
```

### Properties and relations

```python
hyper_simplify(hypergeometric2F1(1, 1, 2, x))
```
```text
= -log(1 - x) / x
```

```python
hyper_simplify(hypergeometric2F1(Fraction(1, 2), Fraction(1, 2), 1, x))
```
```text
= 2 * ellipticK(x) / pi
```

### Possible issues

```python
# raises: a genuine pole: c = -5 is reached before the series terminates (a = -6)
evaluate(hypergeometric2F1(-6, Fraction(1, 3), -5, Fraction(1, 2)), backend='arb')
```
```text
! ParameterPole: hypergeometric2F1: the lower parameter -5 is a pole of the ordinary function (the series reaches a zero denominator before it terminates); hypergeometric2F1Regularized is finite there
```

### Scripts

```ws
N(hypergeometric2F1(1/2, 1/2, 1, 1/3), 20)
diff[x](hypergeometric2F1(a, b, c, x))
```
```text
1.1038457727972122543
a * b * hypergeometric2F1(a + 1, b + 1, c + 1, x) / c
```

## Conventions

- cut z in (1, inf), continuous from below
- Mathematica's argument order (a, b, c, z)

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
