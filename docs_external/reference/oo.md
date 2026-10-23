# oo

> `oo`  
> positive infinity, as a limit value and as an expansion point.
>
> `-oo`  
> negative infinity.

*Module:* `wolfsymb`

## Details

- `oo` is not an `Expr`: it is a marker returned by `limit` and accepted as the point of `series`, `asymptotic` and `limit` (the strings `"oo"`, `"inf"`, `"Infinity"` are accepted as points too).
- Arithmetic with expressions is not defined (`x + oo` raises `TypeError`); `bool(oo)` raises.
- `-oo` is the negative marker (`-(-oo) is oo`). Expansions at `-oo` are not supported: substitute x → −x.
- Prints `oo` / `-oo`, or `Infinity` / `-Infinity` under Mathematica syntax. Pickling keeps identity.
- Mathematica: `Infinity`; SymPy: `oo`.

## Examples

### Basic examples

```python
limit(exp(x), x, oo), limit(-x, x, oo)
```
```text
= (oo, -oo)
```

```python
series(1/(x + 1), x, oo, 3)
```
```text
= 1 / x - 1 / x^2 + 1 / x^3 + O(1 / x^4)
```

### Scope

```python
limit(1/x, x, 0, '+'), limit(1/x, x, 0, '-')
```
```text
= (oo, -oo)
```

```python
with syntax('mathematica'):
    s = repr(oo)
s
```
```text
= Infinity
```

### Possible issues

```python
# raises
x + oo
```
```text
! TypeError: unsupported operand type(s) for +: 'wolfsymb._core.Expr' and '_Special'
```

```python
# raises
series(exp(x), x, -oo, 3)
```
```text
! UnsupportedDomainError: expansions at -oo: substitute x -> -x and expand at oo
```

## Related functions

[`zoo`](zoo.md) · [`Indeterminate`](Indeterminate.md) · [`DirectedInfinity`](DirectedInfinity.md) · [`limit`](limit.md) · [`series`](series.md) · [`asymptotic`](asymptotic.md) · [`Unknown`](Unknown.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
