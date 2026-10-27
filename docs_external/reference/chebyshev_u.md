# chebyshev_u

> `chebyshev_u(n,x)`  
> Exact Chebyshev polynomial U_n(x).

*Module:* `wolfsymb`

## Details

- Degree must be an integer 0..256; U_0=1 and U_1=2*x.

## Examples

### Basic examples

```ws
chebyshevU(4,x)
```
```text
16 * x^4 - 12 * x^2 + 1
```

```python
chebyshev_u(4,x)
```
```text
= 16 * x^4 - 12 * x^2 + 1
```

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
