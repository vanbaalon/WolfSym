# Expr.kind

> `e.kind`  
> the node kind of `e`: "number", "constant", "symbol", "call", "pow", "mul" or "add".

*Module:* `wolfsymb`

## Details

- The kind of the root node after L0. A negative term such as `-x` is a `mul` (coefficient −1).
- `e.is_number()` and `e.is_symbol()` test the two atomic kinds most often needed.
- Mathematica: `Head[e]` (with `Plus`, `Times`, `Power`, `Integer`, `Rational`, `Complex`, `Symbol`).

## Examples

### Basic examples

```python
[t.kind for t in (number(3), I, pi, x, sin(x), x**2, 2*x, x + 1)]
```
```text
= ['number', 'number', 'constant', 'symbol', 'call', 'pow', 'mul', 'add']
```

### Scope

```python
(-x).kind, E.kind
```
```text
= ('mul', 'call')
```

```python
(1 + I).is_number(), x.is_symbol()
```
```text
= (True, True)
```

## Related functions

[`Expr`](Expr.md) · [`Expr.args`](Expr.args.md) · [`Expr.head`](Expr.head.md) · [`describe`](describe.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
