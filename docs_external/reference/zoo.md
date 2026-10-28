# zoo

> `zoo`  
> complex infinity: |f| → ∞ with no known direction (a limit value).

*Module:* `wolfsymb`

## Details

- Returned by `limit` when the modulus diverges but the direction cannot be determined; when the direction is known, the result is `DirectedInfinity(z)` instead.
- Not an `Expr`; `-zoo is zoo`; `bool(zoo)` raises.
- Mathematica: `ComplexInfinity`; SymPy: `zoo`.

## Examples

### Basic examples

```python
limit(exp(I)/x**2, x, 0)
```
```text
= DirectedInfinity(cos(1) + I * sin(1))
```

```python
limit(I/x**2, x, 0)
```
```text
= DirectedInfinity(I)
```

### Scope

```python
with syntax('mathematica'):
    s = repr(zoo)
s
```
```text
= ComplexInfinity
```

## Related functions

[`oo`](oo.md) · [`Indeterminate`](Indeterminate.md) · [`DirectedInfinity`](DirectedInfinity.md) · [`limit`](limit.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
