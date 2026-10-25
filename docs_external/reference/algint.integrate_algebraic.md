# algint.integrate_algebraic

> `algint.integrate_algebraic(f, x, sample)`  
> an antiderivative of a sum of R(x)·√P terms (deg P ≤ 4), valid around the sample.

*Module:* `wolfsymb.algint`

## Details

- By the degree of the radicand: rational; √(a + bx) made rational; quadratic: elementary (log, asin); cubic and quartic: the algebraic part G√s plus the basis part integrated from the nearest root (a boundary of the region, so the antiderivative holds on all of it).
- Odd integrands with even radicands by u = x² (pseudo-elliptic cases become elementary); from 0 the canonical F(asin x|m), E(asin x|m).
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

[Integration and elliptic integrals](guide-integration.md)
