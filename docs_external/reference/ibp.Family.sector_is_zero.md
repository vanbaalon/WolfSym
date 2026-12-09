# ibp.Family.sector_is_zero

> `family.sector_is_zero(sector)`  
> whether a sector (an index tuple, or a bit mask with bit b set when a_b > 0) is scaleless.

*Module:* `wolfsymb.ibp`

## Details

- Lee–Pomeransky: the sector is zero when Σ c_b x_b ∂_b(U + F) = U + F has a solution c on the sector's Feynman parameters.

## Examples

### Basic examples

```python
(bubble.sector_is_zero((1, 1)), bubble.sector_is_zero((0, 1)))
```
```text
= (False, True)
```

## Related functions

[`ibp.Family.symanzik`](ibp.Family.symanzik.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
