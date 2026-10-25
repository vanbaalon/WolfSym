# PolynomialRing

> `PolynomialRing(names)`  
> the typed domain Q[names]: calling it on a value gives a `PolyElement`.
>
> `PolynomialRing(names, coefficients="QQ", order="grevlex", context=None)`  
> with explicit options.

*Module:* `wolfsymb`

## Details

- Attributes: `symbols` (the generator symbols), `gens` (the generators as elements), `coefficients`, `order`, `context`.
- `R(value)` expands the value and checks that it is a polynomial in the generators with rational coefficients; otherwise `UnsupportedDomainError`.
- Only `coefficients="QQ"` is accepted. `order` is stored but does not change the printed or stored order: elements are kept in WolfSymb's canonical (graded) term order.
- Mathematica has no typed ring; the closest is working with `PolynomialQ`-checked expressions.

## Examples

### Basic examples

```python
R = PolynomialRing(['u', 'v'])
u, v = R.gens
R(u.to_expr()**2 - 1)
```
```text
= u^2 - 1
```

### Scope

```python
R = PolynomialRing(['u', 'v'])
R.symbols, R.order
```
```text
= ((u, v), 'grevlex')
```

### Options

```python
PolynomialRing(['u', 'v'], order='lex').order
```
```text
= lex
```

```python
PolynomialRing(['u', 'v'], coefficients='QQ', order='grevlex').order
```
```text
= grevlex
```

### Possible issues

```python
# raises: only rational coefficients
PolynomialRing(['u'], coefficients='ZZ')
```
```text
! UnsupportedDomainError: only coefficients='QQ' is supported
```

```python
# raises: not a polynomial
R = PolynomialRing(['u'])
R(1/R.symbols[0])
```
```text
! UnsupportedDomainError: polynomial ring: negative power of a generator
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `coefficients` | str | `'QQ'` | Coefficient domain of the ring; only 'QQ' (the rationals, default) is supported and any other string raises UnsupportedDomainError. |
| `order` | str | `'grevlex'` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |
| `context` | Context \| None | `None` | the Context to build in (None: the default context) |

## Related functions

[`polynomial_ring`](polynomial_ring.md) · [`PolyElement`](PolyElement.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
