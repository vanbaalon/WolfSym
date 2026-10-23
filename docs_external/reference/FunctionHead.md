# FunctionHead

> `FunctionHead`  
> the class of function heads returned by `function`; calling one builds a call.
>
> `h(a1, ..., an)`  
> the expression h(a1, …, an) (arity checked, L0 applied).

*Module:* `wolfsymb`

## Details

- Attributes: `name` (str), `arity` (int; −1 for the variadic heads `mzv`, `eta`, `hpl`, `mpl`, `ncmul`), `is_builtin` (bool) and `orders` (the derivative orders, an empty list for an underived head).
- Heads are not constructed directly: use `function(name, arity)`, or read `e.head` of a call.
- Heads are compared by identity; re-declaring returns the same object.
- The context of the result is that of the first `Expr` argument (the default context if there is none).

## Examples

### Basic examples

```python
f
```
```text
= <wolfsymb.FunctionHead f/1>
```

```python
f(x).head is f
```
```text
= True
```

### Scope

```python
d = diff(f(x), x).head
d.name, d.orders
```
```text
= ('f', [1])
```

```python
sin(x).head.is_builtin
```
```text
= True
```

```python
zeta(3, 5).head.arity
```
```text
= -1
```

## Related functions

[`function`](function.md) · [`Expr.head`](Expr.head.md) · [`diff`](diff.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
