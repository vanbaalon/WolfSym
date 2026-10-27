# minimal_polynomial

> `minimal_polynomial(expr, x)`  
> the minimal polynomial over the rationals of an algebraic number, in x.

*Module:* `wolfsymb.algebraic`

## Details

- The expression is built from rational numbers, `I`, rational powers, sums, products and `root` objects. FLINT qqbar computes the exact value; its degree is limited to 512. A transcendental or symbolic input (`pi`, `sqrt(y)`) raises `E_UNSUPPORTED_DOMAIN`.
- Mathematica: `MinimalPolynomial[expr, x]`.

## Examples

### Basic examples

```python
minimal_polynomial(parse('sqrt(2) + sqrt(3)'), x)
```
```text
= x^4 - 10 * x^2 + 1
```

```python
minimal_polynomial(parse('2^(1/3)'), x)
```
```text
= x^3 - 2
```

```ws
minimalPolynomial(sqrt(2) + sqrt(3), x)
```
```text
x^4 - 10 * x^2 + 1
```

## Returns

polynomial in x with primitive integer coefficients and positive leading coefficient

## Errors

- `E_UNSUPPORTED_DOMAIN`: the expression is not algebraic (a symbol, pi, exp(1), a non-rational power), the polynomial has no rational coefficients, the index is out of range, or a result would exceed the degree limit 512

## Related functions

[`root_reduce`](root_reduce.md) · [`root`](root.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
