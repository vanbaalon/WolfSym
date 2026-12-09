# intersection.twisted_dlog

> `twisted_dlog(u, z)`  
> ω = ∂_z log u for a twist u = Π P_i^γ_i.

*Module:* `wolfsymb.intersection`

## Examples

### Basic examples

```python
twisted_dlog(z**a * (z - 1)**b * (z - x)**c, z)
```
```text
= a / z + b / (z - 1) + c / (z - x)
```

## Related functions

[`intersection.intersection_number`](intersection.intersection_number.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
