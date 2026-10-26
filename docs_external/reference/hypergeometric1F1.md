# hypergeometric1F1

> `hypergeometric1F1(a, b, z)`  
> Kummer's confluent hypergeometric function M(a, b, z) = ₁F₁(a; b; z).

*Module:* `wolfsymb`

## Details

- Entire in z. Kummer's ODE z F'' + (b − z) F' − a F = 0.
- Values: certified balls by Arb (`evaluate(..., backend='arb')`, `evaluate_batch`), precision escalated until the requested digits hold; a terminating series (an upper parameter −n) is summed exactly as a polynomial, also when a lower parameter −m with m ≥ n would be a pole of the infinite series (Mathematica's convention). L0 folds only trivial values: z = 0 → 1 (regularized: 1/∏Γ(b), 0 at a pole) and a zero upper parameter; nothing else is expanded (`hyper_simplify` does that).
- The ordinary function raises `ParameterPole` (E_PARAMETER_POLE) at a lower parameter 0, −1, −2, … unless the series terminates first; the Regularized form is finite there. In batches a parameter pole is `nonfinite`.
- d/dz is a closed form (contract §1: d/dz pFq = ∏a/∏b · pFq(a+1; b+1; z)); a derivative in a parameter is an unevaluated derivative head (HG4 computes them). `series` in z: the coefficients at z = 0, Taylor coefficients from d/dz at other regular points; branch points and cut points are refused (germs: HG3).
- hyper_simplify: 1F1(a; a; z) = exp(z), 1F1(1/2; 3/2; −z²) = √π erf(z)/(2z), 1F1(a; 2a; z) through I_{a−1/2}, 1F1(a; a+1; −z) through the incomplete gamma function (Γ(a, z) = z^a E_{1−a}(z)).
- Mathematica `Hypergeometric1F1[a, b, z]`; LaTeX ₁F₁(a; b; z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometric1F1`.

## Examples

### Basic examples

```python
evaluate(hypergeometric1F1(Fraction(1, 3), Fraction(2, 5), -7), backend='arb', digits=25)
```
```text
= 0.08534762300808125819037764
```

```python
diff(hypergeometric1F1(a, b, x), x)
```
```text
= a * hypergeometric1F1(a + 1, b + 1, x) / b
```

```python
hyper_simplify(hypergeometric1F1(Fraction(1, 2), Fraction(3, 2), -x**2))
```
```text
= sqrt(pi) * erf(x) / (2 * x)
```

### Scope

```python
evaluate(hypergeometric1F1(85, 146, 23), backend='arb', digits=30)
```
```text
= 1004066.59826764801451336299558
```

```python
hypergeometric1F1(-2, -5, x), hyper_simplify(hypergeometric1F1(-2, -5, x))
```
```text
= (hypergeometric1F1(-2, -5, x), x^2 / 20 + 2 * x / 5 + 1)
```

### Possible issues

```python
# raises: terminating before the pole: a polynomial; a pole before termination raises
evaluate(hypergeometric1F1(-5, -3, Fraction(1, 2)), backend='arb')
```
```text
! ParameterPole: hypergeometric1F1: the lower parameter -3 is a pole of the ordinary function (the series reaches a zero denominator before it terminates); hypergeometric1F1Regularized is finite there
```

### Scripts

```ws
N(hypergeometric1F1(1/3, 2/5, -7), 15)
diff[x](hypergeometric1F1(a, b, x))
```
```text
0.0853476230080813
a * hypergeometric1F1(a + 1, b + 1, x) / b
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
