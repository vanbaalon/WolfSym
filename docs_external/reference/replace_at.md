# replace_at

> `replace_at(e, path, value)`  
> replaces only the subexpression at `path` by `value`.

*Module:* `wolfsymb`

## Details

- `path` is a sequence of indices into `Expr.args` (see `subexpr`); `replace_at(e, [], v)` is `v`. The spine above the path is rebuilt through L0, so the result is canonical (terms may merge).
- Unlike `replace`, other occurrences of the same subtree are untouched.
- Mathematica: `ReplacePart[e, {i, j} -> value]`.

## Examples

### Basic examples

```python
e = sin(x) + sin(y)
replace_at(e, [0, 0], z)
```
```text
= sin(y) + sin(z)
```

### Scope

```python
(x*y + x).args
```
```text
= [x * y, x]
```

```python
replace_at(x*y + x, [0, 1], 2)
```
```text
= 3 * x
```

### Properties and relations

```python
replace(sin(x)*f(sin(x)), sin(x), y), replace_at(sin(x)*f(sin(x)), [1], y)
```
```text
= (y * f(y), y * f(sin(x)))
```

## Related functions

[`subexpr`](subexpr.md) · [`replace`](replace.md) · [`rebuild`](rebuild.md) · [`Expr.args`](Expr.args.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
