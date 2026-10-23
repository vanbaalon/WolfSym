# leaf_count

> `leaf_count(e)`  
> Mathematica's LeafCount of `e`.

*Module:* `wolfsymb`

## Details

- Counts atoms and heads of the Mathematica FullForm: `Rational[p, q]` and `Complex[a, b]` are decomposed, `exp(x)` counts as `Power[E, x]`. It agrees with Mathematica's `LeafCount`, which makes it a comparable size measure (it is the default measure of `simplify`).

## Examples

### Basic examples

```python
leaf_count(x**2 + sin(x))
```
```text
= 6
```

```python
leaf_count(rational(1, 2)), leaf_count(1 + I), leaf_count(exp(x))
```
```text
= (3, 3, 3)
```

### Properties and relations

```python
to_mathematica(x**2 + sin(x), full_form=True)
```
```text
= Plus[Power[x, 2], Sin[x]]
```

## Related functions

[`stats`](stats.md) · [`describe`](describe.md) · [`simplify`](simplify.md) · [`measure`](measure.md) · [`term_count`](term_count.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
