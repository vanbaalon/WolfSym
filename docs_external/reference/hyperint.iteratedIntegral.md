# hyperint.iteratedIntegral

> `hyperint.iteratedIntegral(f, [(x1, lo1, hi1), (x2, lo2, hi2), ...])`  
> the multiple integral, innermost variable first (each range a pair of numbers or oo).

*Module:* `wolfsymb.hyperint`

## Details

- Inner integrals are taken with the outer variables as parameters inside their ranges, by `integrate` (hyperlogarithms for the parametric steps); Feynman-parameter-type integrals give MZVs: ∫∫∫ dx dy dz/(1 − xyz) = ζ(3).

## Examples

### Basic examples

```python
iteratedIntegral(1/(1 - x*y*z), [(z, 0, 1), (y, 0, 1), (x, 0, 1)])
```
```text
= zeta(3)
```

### Options

```python
iteratedIntegral(1/(1 - x*y), [(y, 0, 1), (x, 0, 1)], simplify_steps=False)
```
```text
= pi^2 / 6
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `simplify_steps` | bool | `True` | True (default): each intermediate integral is simplified before the next integration (smaller expressions); False: the raw hyperlogarithm results are passed on |

## Related functions

[`hyperint.hyperlogIntegrate`](hyperint.hyperlogIntegrate.md) · [`integrate`](integrate.md) · [`zeta`](zeta.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
