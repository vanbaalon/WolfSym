# algint.integrate_algebraic

> `algint.integrate_algebraic(f, x, sample)`  
> an antiderivative of a sum of R(x)·√P terms (deg P ≤ 4), valid around the sample.

*Module:* `wolfsymb.algint`

## Details

- By the degree of the radicand: rational; √(a + bx) made rational; quadratic: elementary (log, asin); cubic and quartic: the algebraic part G√s plus the basis part integrated from the nearest root (a boundary of the region, so the antiderivative holds on all of it).
- Third-kind parts with rational coefficients go through the torsion test (`algint.pseudoelliptic`): a torsion residue divisor gives logarithms (or arctangents) of algebraic functions instead of Π.
- Quartics without real roots: forms continuous on the whole real line when there is no third-kind part (Legendre's substitution through the common harmonic pair of the two root pairs; F(2 atan(x/b)|m), E(2 atan(x/b)|m) for even quartics, G&R 3.165); with a third-kind part the antiderivative holds above a base point below the sample.
- Odd integrands with even radicands by u = x² (pseudo-elliptic cases become elementary); even ones from 0 as odd functions (F(asin x|m), E(asin x|m), x·R_F(...)), valid on both sides of 0.
- `sample`: a value of x (and of the parameters) inside the interval wanted. Used by `integrate(f, x)` when its rules give nothing.

## Examples

### Basic examples

```python
integrate_algebraic(sqrt(x**2 + x + 1), x, {x: Fraction(1, 3)})
```
```text
= x * sqrt(x^2 + x + 1) / 2 + 3 * log(2 * x + 2 * sqrt(x^2 + x + 1) + 1) / 8 + sqrt(x^2 + x + 1) / 4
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
