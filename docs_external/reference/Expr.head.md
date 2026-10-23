# Expr.head

> `e.head`  
> the `FunctionHead` of a call.
>
> `e.name`  
> the name of a symbol, or the head name of a call.

*Module:* `wolfsymb`

## Details

- `head` raises `TypeError` for non-calls; `name` raises `TypeError` for anything but symbols and calls.
- Derivatives keep the name of the underived function and carry the orders in `head.orders`.
- Mathematica: `Head[f[x]]`, `SymbolName[x]`.

## Examples

### Basic examples

```python
sin(x).head, sin(x).name, x.name
```
```text
= (<wolfsymb.FunctionHead sin/1>, 'sin', 'x')
```

### Scope

```python
diff(f(x), x).head.orders
```
```text
= [1]
```

```python
zeta(3, 5).name
```
```text
= mzv
```

### Possible issues

```python
# raises
(x + 1).head
```
```text
! TypeError: only calls have a head
```

## Related functions

[`FunctionHead`](FunctionHead.md) · [`function`](function.md) · [`Expr.kind`](Expr.kind.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
