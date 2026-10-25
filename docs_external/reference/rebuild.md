# rebuild

> `rebuild(like, args)`  
> a node of the same kind (and head) as `like` built from a new argument list.

*Module:* `wolfsymb`

## Details

- Rebuilds through L0: `rebuild(x + y, [x, x])` is `2*x`. `rebuild(e, e.args) == e` for every non-atom.
- Atoms have no arguments: `rebuild` on a symbol or number raises `ArityError`.
- Mathematica: `Apply[Head[like], args]`.

## Examples

### Basic examples

```python
rebuild(x + y, [x, x]), rebuild(sin(x), [y]), rebuild(x**2, [y, 3])
```
```text
= (2 * x, sin(y), y^3)
```

### Applications

A bottom-up map, here applying expand to every argument:


```python
def bottom_up(e, fn):
    if not e.args:
        return e
    return fn(rebuild(e, [bottom_up(a, fn) for a in e.args]))
bottom_up(sin((x + 1)**2) + f((y - 1)**2), lambda t: expand(t) if t.kind == 'pow' else t)
```
```text
= f(y^2 - 2 * y + 1) + sin(x^2 + 2 * x + 1)
```

### Possible issues

```python
# raises
rebuild(x, [y])
```
```text
! ArityError: atoms have no arguments
  hint: forms: rebuild(like, args)
```

## Related functions

[`Expr.args`](Expr.args.md) · [`replace_at`](replace_at.md) · [`subexpr`](subexpr.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
