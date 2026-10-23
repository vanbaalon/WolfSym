# Expr.args

> `e.args`  
> the list of direct subexpressions of `e`, in canonical order.
>
> `e.children`  
> the non-numeric operands only (without the coefficient of a product or the constant of a sum).

*Module:* `wolfsymb`

## Details

- `add`: the numeric constant first (if nonzero), then each term with its coefficient. `mul`: the numeric coefficient first (if not 1), then the factors. `pow`: `[base, exponent]`. `call`: the arguments. Atoms: `[]`.
- Paths for `subexpr` and `replace_at` index into `args`.
- `rebuild(e, e.args) == e` for every `e`.
- The constant of a sum comes first in `args` although printers show it last.
- Mathematica: `List @@ e` (Mathematica orders the terms differently).

## Examples

### Basic examples

```python
(x**2 + 2*x*y + 3).args
```
```text
= [3, x^2, 2 * x * y]
```

```python
(3*x*y).args, (3*x*y).children
```
```text
= ([3, x, y], [x, y])
```

### Scope

```python
(x**y).args, sin(x).args, x.args
```
```text
= ([x, y], [x], [])
```

### Properties and relations

```python
e = x**2 + 2*x*y + 3
rebuild(e, e.args) == e
```
```text
= True
```

## Related functions

[`Expr`](Expr.md) · [`subexpr`](subexpr.md) · [`rebuild`](rebuild.md) · [`terms`](terms.md) · [`replace_at`](replace_at.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
