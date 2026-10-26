# Series.to_text

> `s.to_text(projection="surface")`  
> the series as text: "surface" (default), "mathematica" (`SeriesData[...]`) or "latex".

*Module:* `wolfsymb`

## Details

- `repr(s)` and `str(s)` follow the current syntax (`set_syntax`, `syntax(...)`); to_text chooses the projection explicitly.

## Examples

### Basic examples

```python
series(sin(x), x, 0, 5).to_text('mathematica')
```
```text
= SeriesData[x, 0, {1, 0, -1/6, 0, 1/120}, 1, 6, 1]
```

```python
series(exp(x), x, 0, 3).to_text('latex')
```
```text
= 1 + x + \frac{x^{2}}{2} + \frac{x^{3}}{6} + O\left(x^{4}\right)
```

### Scope

```python
with syntax('mathematica'):
    out = repr(series(cos(x), x, 0, 4))
out
```
```text
= SeriesData[x, 0, {1, 0, -1/2, 0, 1/24}, 0, 5, 1]
```

## Related functions

[`Series`](Series-class.md) · [`to_mathematica`](to_mathematica.md) · [`latex`](latex.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
