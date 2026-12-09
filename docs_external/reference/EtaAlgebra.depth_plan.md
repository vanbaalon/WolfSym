# EtaAlgebra.depth_plan

> `E.depth_plan(f, n)`  
> how deep each eta(u + I m, w) in f must be expanded for the coefficient of u^n of f, without computing.
>
> `E.depth_plan(f, n, max_weight=c)`  
> lowers the depth of η_w(u + i) to c − |w|.

*Module:* `wolfsymb`

## Details

- For a product each factor is needed through n minus the valuations of its co-factors; for an integer power k, through n − (k − 1) v. η_w(u + i m) has valuation −max{|s_j| : k − j ≤ −m} for m ≤ 0.
- "exact" is False when a negative power of a sum containing η was planned with an estimated valuation.

## Examples

### Basic examples

```python
E.depth_plan(eta(u, 2) * eta(u + I, 3), 2)
```
```text
= {'entries': [{'word': (2,), 'shift': 0, 'order': 2, 'valuation': -2, 'weight': 4, 'weight_capped': False}, {'word': (3,), 'shift': 1, 'order': 4, 'valuation': 0, 'weight': 7, 'weight_capped': False}], 'exact': True, 'max_weight_needed': 7}
```

### Options

```python
E.depth_plan(eta(u, 2) * eta(u + I, 3), 2, max_weight=5)['entries']
```
```text
= [{'word': (2,), 'shift': 0, 'order': 2, 'valuation': -2, 'weight': 4, 'weight_capped': False}, {'word': (3,), 'shift': 1, 'order': 2, 'valuation': 0, 'weight': 5, 'weight_capped': True}]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_weight` | int \| None | `None` |  |

## Related functions

[`EtaAlgebra.laurent`](EtaAlgebra.laurent.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
