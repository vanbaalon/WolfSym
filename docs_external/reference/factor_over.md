# factor_over

> `factor_over(p, extension=None, variables=None)`  
> factor a polynomial over Q(extension), univariate or multivariate.

*Module:* `wolfsymb.numberfield`

## Details

- `extension` is an algebraic number (rational powers, I, `root` objects), a list of them, a `NumberField`, or `'automatic'` (the algebraic numbers in the coefficients). Also available as the `extension=` option of `factor` and `Extension -> a` in scripts. The factors are irreducible over the field, with content cleared in the generators and a rational constant in front; every result was checked against Mathematica's `Factor[p, Extension -> a]` (degrees of the irreducible factors) in tests/unit/test_numberfield.py.
- The field Q(a) is represented by a primitive element, so several generators cost one field of the product degree; fields of degree above 12 get slow.

## Examples

### Basic examples

```python
factor_over(parse('x^4 + 1'), parse('sqrt(2)'))
```
```text
= (x^2 - sqrt(2) * x + 1) * (x^2 + sqrt(2) * x + 1)
```

```python
factor_over(parse('x^4 + 1'), parse('I'))
```
```text
= (x^2 - I) * (x^2 + I)
```

```python
factor(parse('x^4 + 1'), extension=parse('sqrt(-2)'))
```
```text
= (x^2 - I * sqrt(2) * x - 1) * (x^2 + I * sqrt(2) * x - 1)
```

```ws
factor(x^4 + 1, extension -> sqrt(2))
```
```text
(x^2 - sqrt(2) * x + 1) * (x^2 + sqrt(2) * x + 1)
```

### Options

variables: the polynomial variables; field: an existing NumberField instead of extension:


```python
factor_over(parse('x^2 - 2*y^2'), parse('sqrt(2)'), variables=[parse('x'), parse('y')])
```
```text
= (x - sqrt(2) * y) * (sqrt(2) * y + x)
```

```python
factor_over(parse('x^4 + 1'), field=number_field(parse('sqrt(2)')))
```
```text
= (x^2 - sqrt(2) * x + 1) * (x^2 + sqrt(2) * x + 1)
```

### Several generators and cube roots

```python
factor_over(parse('x^4 - 10*x^2 + 1'), [parse('sqrt(2)'), parse('sqrt(3)')])
```
```text
= (x - sqrt(2) - sqrt(3)) * (x - sqrt(2) + sqrt(3)) * (x + sqrt(2) - sqrt(3)) * (x + sqrt(2) + sqrt(3))
```

```python
factor_over(parse('x^3 - 2'), parse('2^(1/3)'))
```
```text
= (x^2 + 2^(1/3) * x + 2^(2/3)) * (x - 2^(1/3))
```

```python
factor_over(parse('x^6 - 2'), [parse('2^(1/3)'), parse('sqrt(-3)')])
```
```text
= (x^2 - 2^(1/3)) * (2 * x^2 - I * 2^(1/3) * sqrt(3) + 2^(1/3)) * (2 * x^2 + I * 2^(1/3) * sqrt(3) + 2^(1/3)) / 4
```

### Several variables

```python
factor_over(parse('x^2 - 2*y^2'), parse('sqrt(2)'))
```
```text
= (x - sqrt(2) * y) * (sqrt(2) * y + x)
```

```python
factor_over(parse('x^4 + y^4'), [parse('sqrt(2)'), parse('I')])
```
```text
= ((-1/2 - 1/2 * I) * sqrt(2) * y + x) * ((-1/2 + 1/2 * I) * sqrt(2) * y + x) * ((1/2 - 1/2 * I) * sqrt(2) * y + x) * ((1/2 + 1/2 * I) * sqrt(2) * y + x)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `extension` |  | `None` |  |
| `variables` |  | `None` | the variables (None: the free symbols) |
| `field` | NumberField \| None | `None` |  |

## Returns

expression

## Algorithms and credits

- Factorisation: B. M. Trager, *Algebraic factoring and rational function integration*, Proc. SYMSAC 1976 (square-free
  shift, norm by a resultant, factorisation over Q, gcd over K). The gcd in K[x] and the element arithmetic run on FLINT's
  `nf_elem` (the former Antic library). Multivariate polynomials use the same shift on the first variable with a
  recursive primitive-remainder gcd over K.
- Primitive element: R. Loos, *Computing in algebraic extensions*, in Computer Algebra (Springer, 1983): theta = a + c b with
  a small integer c, accepted when gcd(m_a(theta - c y), m_b(y)) over Q(theta) is linear. Every result is checked with
  FLINT `qqbar`.
- Not used (follow-ups): modular gcd over number fields, A. Encarnacion, *Computing GCDs of polynomials over algebraic
  number fields*, J. Symbolic Comput. 20 (1995), and the relative van Hoeij factorisation, K. Belabas, *A relative van
  Hoeij algorithm over number fields*, J. Symbolic Comput. 37 (2004). No code from PARI, Singular or Sage was used.

## Related functions

[`factor`](factor.md) · [`primitive_element`](primitive_element.md) · [`minimal_polynomial`](minimal_polynomial.md)

## Guides

[Number fields and factoring over extensions](guide-number-fields.md)
