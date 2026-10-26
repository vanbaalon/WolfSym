# hypergeometricU

> `hypergeometricU(a, b, z)`  
> Tricomi's confluent hypergeometric function U(a, b, z), the solution of Kummer's ODE with U ~ z^(−a) at infinity.

*Module:* `wolfsymb`

## Details

- Principal branch with the cut z ∈ (−∞, 0], continuous from above on it (as Mathematica). Entire in a, b (no parameter poles). U(a, b, 0) = Γ(1 − b)/Γ(a − b + 1) for Re(b) < 1, infinite otherwise. L0: U(0, b, z) = 1.
- d/dz U = −a U(a+1, b+1, z); no series at the branch point z = 0.
- hyper_simplify: U(a, a+1, z) = z^(−a), U(1/2, 1/2, z) = √π e^z erfc(√z), U(a, 2a, z) through K_{a−1/2}.
- Mathematica `HypergeometricU[a, b, z]`; LaTeX U(a, b, z); FacetIR, CBOR and scripts use the native name; the converter maps the Mathematica name and mathematica/WolfSymb.wl defines `WHypergeometricU`.

## Examples

### Basic examples

```python
evaluate(hypergeometricU(Fraction(1, 3), Fraction(2, 5), 7), backend='arb', digits=25)
```
```text
= 0.5028258779070842449826572
```

```python
evaluate(hypergeometricU(Fraction(1, 3), Fraction(2, 5), -7), backend='arb', digits=25)
```
```text
= 0.2773366613180829265577871 + -0.4785706621968023835298725*I
```

```python
diff(hypergeometricU(a, b, x), x)
```
```text
= -a * hypergeometricU(a + 1, b + 1, x)
```

### Scope

```python
hyper_simplify(hypergeometricU(a, a + 1, x))
```
```text
= x^(-a)
```

```python
evaluate(hypergeometricU(Fraction(1, 3), Fraction(1, 2), 0), backend='arb')
```
```text
= 1.57022875346980137132130142044
```

### Scripts

```ws
N(hypergeometricU(1, 2, 3), 15)
diff[x](hypergeometricU(a, b, x))
```
```text
0.333333333333333
-a * hypergeometricU(a + 1, b + 1, x)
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
