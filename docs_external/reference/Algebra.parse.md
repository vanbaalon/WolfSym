# Algebra.parse

> `A.parse(text)`  
> the element written in text, in normal form (also `A(text)`).
>
> `A.parse(text, dialect="mathematica")`  
> reads Mathematica input, with `**` for the ordered product.

*Module:* `wolfsymb`

## Details

- In FacetIR text `*` between generators is the ordered product and `^` a power; parameters are coefficients.
- The default dialect follows the active syntax (`set_syntax`).

## Examples

### Basic examples

```python
W = weyl_algebra()
W.parse('a^2*ad')
```
```text
= ad**a^2 + 2*a
```

```python
W.parse('a**ad - ad**a', dialect='mathematica')
```
```text
= 1
```

```python
W('h*a*ad')
```
```text
= h*ad**a + h
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dialect` | str \| None | `None` | the input syntax: "native" (FacetIR) or "mathematica" |

## Related functions

[`algebra`](algebra.md) · [`NCElement.to_expr`](NCElement.to_expr.md) · [`parse`](parse.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
