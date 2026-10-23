# subexpr

> `subexpr(e, path)`  
> the subexpression of `e` at `path`, a sequence of indices into `Expr.args`.

*Module:* `wolfsymb`

## Details

- `subexpr(e, [])` is `e`; `subexpr(e, [i, j])` is `e.args[i].args[j]`. Indices follow the canonical order of `args` (the numeric coefficient or constant first). An index out of range raises `UnsupportedDomainError`.
- Paths are those used by `replace_at` and by the actions of `simplify`.
- Mathematica: `Part[e, i, j]` (`e[[i, j]]`), with 1-based indices and Mathematica's own order.

## Examples

### Basic examples

```python
e = sin(x) + 3*cos(y)
e.args
```
```text
= [3 * cos(y), sin(x)]
```

```python
subexpr(e, [0, 1]), subexpr(e, [0, 1, 0])
```
```text
= (cos(y), y)
```

### Possible issues

```python
# raises
subexpr(e, [5])
```
```text
! UnsupportedDomainError: path index out of range
```

## Related functions

[`replace_at`](replace_at.md) · [`Expr.args`](Expr.args.md) · [`rebuild`](rebuild.md) · [`replace`](replace.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
