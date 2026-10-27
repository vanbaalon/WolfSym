# algint.integrate_algebraic

> `algint.integrate_algebraic(f, x, sample)`  
> an antiderivative of a sum of R(x)·√P terms (deg P ≤ 4), valid around the sample.

*Module:* `wolfsymb.algint`

## Details

- By the degree of the radicand: rational; √(a + bx) made rational; quadratic: elementary (log, asin); cubic and quartic: the algebraic part G√s plus the basis part integrated from the nearest root (a boundary of the region, so the antiderivative holds on all of it).
- Third-kind parts with rational coefficients go through the torsion test (`algint.pseudoelliptic`): a torsion residue divisor gives logarithms (or arctangents) of algebraic functions instead of Π.
- Quartics without real roots: forms continuous on the whole real line (Legendre's substitution through the common harmonic pair of the two root pairs; F(2 atan(x/b)|m), E(2 atan(x/b)|m) for even quartics, G&R 3.165). With a third-kind part (real poles or a residue at infinity: 1/((x − 2)√(x⁴ + 1)), x/√(x⁴ + x³ + x² + x + 1)) the Weierstrass model of the curve is used: Z = √s/λ + q(x), V = (4x + b) Z + r₁, dx/√s = (2/λ) dZ/V, a Hermite reduction on V² = 8(Z−e₁)(Z−e₂)(Z−e₃), and ∫dZ/((Z − Z₀)V) = (Π(n, φ|m) − F(φ|m))/((Z₀ − e₃)k) with the amplitude φ = acos(−V/((Z − e₃)√(8(Z − e₂)))) ∈ (0, π), continuous in x. A pole on the real loop (n > 1) uses Cauchy's principal value by DLMF 19.7.9 (Π(m/n) and a logarithm, no complex Π); the elementary part is written with log|u|. The result is real and continuous on every interval between the poles.
- Several real intervals (the radicand's real roots and the poles split the line): the formula of the sample holds on its own interval; the other intervals are tried with it (certified quadrature on a grid) and integrated at their own sample points when it fails, giving a `piecewise` function (an interval without a closed form gets the unevaluated `integral` from its sample point). Boundaries: rational roots and surds (factors of degree ≥ 3 with real roots keep the single interval of the sample).
- Degree ≥ 5 (genus ≥ 2): the Hermite reduction of `hyperelliptic.reduce`; the elementary part G√P and logarithms of Pell-Abel units are explicit, the remaining classes (x^i dx/√P, simple poles) are `integral(f(t), t, x0, x)` nodes from the sample point, evaluated with `hyperelliptic.numeric_value`.
- Odd integrands with even radicands by u = x² (pseudo-elliptic cases become elementary); even ones from 0 as odd functions (F(asin x|m), E(asin x|m), x·R_F(...)), valid on both sides of 0.
- `sample`: a value of x (and of the parameters) inside the interval wanted. Used by `integrate(f, x)` when its rules give nothing.

## Examples

### Basic examples

```python
integrate_algebraic(sqrt(x**2 + x + 1), x, {x: Fraction(1, 3)})
```
```text
= sqrt(x^2 + x + 1) * (x / 2 + 1/4) + 3 * log(2 * x + 2 * sqrt(x^2 + x + 1) + 1) / 8
```

```python
integrate_algebraic(1/sqrt((1 - x**2)*(1 - k**2*x**2)), x, {x: Fraction(1, 3), k: Fraction(1, 2)})
```
```text
= ellipticF(asin(x), k^2)
```

```python
integrate_algebraic(x/sqrt(1 - x**4), x, {x: Fraction(1, 3)})
```
```text
= asin(x^2) / 2
```

## Related functions

[`integrate`](integrate.md) · [`algint.integrate_trig`](algint.integrate_trig.md) · [`elliptic.definite`](elliptic.definite.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
