# chebyshev_t

> `chebyshev_t(n,x)`  
> Exact Chebyshev polynomial T_n(x).

*Module:* `wolfsymb`

## Details

- Degree must be an integer 0..256. Uses the terminating three-term recurrence. Noninteger degrees raise a typed error.

## Examples

### Basic examples

```ws
chebyshevT(4,x)
```
```text
8 * x^4 - 8 * x^2 + 1
```

```python
chebyshev_t(4,x)
```
```text
= 8 * x^4 - 8 * x^2 + 1
```

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
