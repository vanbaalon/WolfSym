# terms

> `terms(e)`  
> the first 50 top-level terms of a sum, in canonical order.
>
> `terms(e, offset, limit)`  
> the terms with indices offset … offset + limit − 1.

*Module:* `wolfsymb`

## Details

- For a non-sum, `[e]` (sliced the same way). The terms are those of `e.args`: the numeric constant first (if nonzero), then each term with its coefficient.
- Use it to page through very large sums without printing them; `term_count` gives the total in O(1).
- Mathematica: `Take[List @@ e, {offset + 1, offset + limit}]`.

## Examples

### Basic examples

```python
terms(x**3 + 2*x**2 + x + 1)
```
```text
= [1, x^3, 2 * x^2, x]
```

```python
e = expand((x + y + 1)**8)
terms(e, offset=10, limit=3)
```
```text
= [8 * x^7, 56 * x^6 * y, 168 * x^5 * y^2]
```

### Scope

```python
terms(sin(x)), terms(x + 1, offset=5)
```
```text
= ([sin(x)], [])
```

## Related functions

[`term_count`](term_count.md) · [`Expr.args`](Expr.args.md) · [`describe`](describe.md) · [`add`](add.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
