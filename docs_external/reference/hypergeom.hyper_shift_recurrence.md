# hypergeom.hyper_shift_recurrence

> `hypergeom.hyper_shift_recurrence(F, direction)`  
> the three-term recurrence A(n) y(n+1) + B(n) y(n) + C(n) y(n−1) = 0 of y(n) = F(params + n·direction).

*Module:* `wolfsymb.hypergeom`

## Details

- `n`: the index symbol (default n).

## Examples

### Basic examples

```python
hyper_shift_recurrence(F, (1, 0, 0))
```
```text
= ThreeTermRecurrence((a - a * z - n * z + n) y(n+1) + (a * z - b * z + n * z - 2 * a + c - 2 * n) y(n) + (a - c + n) y(n-1) = 0)
```

### Options

```python
hyper_shift_recurrence(F, (0, 0, 1), n=symbols('k')[0])
```
```text
= ThreeTermRecurrence((a * c * z - a * b * z + a * k * z + b * c * z + b * k * z - c^2 * z - 2 * c * k * z - k^2 * z) y(n+1) + (2 * c^2 * z - a * c * z - a * k * z - b * c * z - b * k * z + 4 * c * k * z + 2 * k^2 * z - c^2 - 2 * c * k - c * z - k^2 - k * z + c + k) y(n) + (c^2 - c^2 * z - 2 * c * k * z - k^2 * z + 2 * c * k + c * z + k^2 + k * z - c - k) y(n-1) = 0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `n` |  | `None` | the index symbol of the recurrence (default: the symbol n) |

## Related functions

[`hypergeom.propagate_recurrence`](hypergeom.propagate_recurrence.md) · [`hypergeom.analyse_recurrence`](hypergeom.analyse_recurrence.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
