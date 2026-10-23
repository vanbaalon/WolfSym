# NCElement.to_expr

> `e.to_expr()`  
> e as an expression: a sum of coefficient * ncmul(generators...).
>
> `e.to_text(dialect="surface")`  
> e as text in FacetIR (`"surface"`) or Mathematica (`"mathematica"`) syntax.

*Module:* `wolfsymb`

## Details

- `ncmul` is the reserved noncommutative product head (Mathematica `NonCommutativeMultiply`); its L0 rules only flatten and move numbers out. `A(expr)` reads such an expression back.
- A commutative product of two generators in the input is ambiguous and is rejected.

## Examples

### Basic examples

```python
(a * ad).to_expr()
```
```text
= ncmul(ad, a) + 1
```

```python
to_mathematica((a**2 * ad).to_expr())
```
```text
= 2*a + ad**a**a
```

```python
(a * ad).to_text('mathematica')
```
```text
= ad**a + 1
```

### Properties and relations

```python
W((a**2 * ad).to_expr()) == a**2 * ad
```
```text
= True
```

### Possible issues

```python
# raises: a*ad as a commutative product is ambiguous
W(symbol('a') * symbol('ad'))
```
```text
! UnsupportedDomainError: algebra: a commutative product of generators is ambiguous; use ncmul or the algebra's multiplication
```

```python
W(parse('ncmul(a, ad)'))
```
```text
= ad**a + 1
```

## Related functions

[`NCElement`](NCElement.md) · [`Algebra.parse`](Algebra.parse.md) · [`to_mathematica`](to_mathematica.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
