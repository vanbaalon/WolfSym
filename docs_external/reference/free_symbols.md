# free_symbols

> `free_symbols(e)`  
> the set of symbols occurring in `e`.

*Module:* `wolfsymb`

## Details

- Constants (`pi`, `EulerGamma`, `I`) are not symbols. Symbols inside function arguments and derivatives are included; there are no bound variables in v0.1.
- Symbols with the same name but different assumptions are different elements.
- Mathematica: `Variables[e]` (which returns non-polynomial atoms too); SymPy: `e.free_symbols`.

## Examples

### Basic examples

```python
sorted(free_symbols(x*y + sin(z) + pi), key=str)
```
```text
= [x, y, z]
```

### Scope

```python
free_symbols(diff(f(x), x)), free_symbols(number(3))
```
```text
= ({x}, set())
```

```python
len(free_symbols(x + symbol('x', real=True)))
```
```text
= 2
```

## Related functions

[`symbol`](symbol.md) · [`substitute`](substitute.md) · [`describe`](describe.md) · [`stats`](stats.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
