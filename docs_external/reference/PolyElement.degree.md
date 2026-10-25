# PolyElement.degree

> `p.degree(g)`  
> the degree of p in the generator g (an element or a symbol); −1 for 0.
>
> `p.degree()`  
> the total degree; −1 for 0.

*Module:* `wolfsymb`

## Details

- Same as `degree(p.to_expr(), g)`, read from the native polynomial.

## Examples

### Basic examples

```python
((u + v)**3 * v).degree(u), ((u + v)**3 * v).degree(v), ((u + v)**3 * v).degree()
```
```text
= (3, 4, 4)
```

### Options

```python
R = PolynomialRing(['u', 'v'])
u, v = R.gens
((u + v)**3 * v).degree(var=u)
```
```text
= 3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `var` |  | `None` | the variable |

## Related functions

[`degree`](degree.md) · [`PolyElement`](PolyElement.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
