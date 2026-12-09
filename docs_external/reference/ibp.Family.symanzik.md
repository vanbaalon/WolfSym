# ibp.Family.symanzik

> `family.symanzik()`  
> (U, F), the Symanzik polynomials in the Feynman parameters x1, …, xN.
>
> `family.symanzik(x)`  
> in the given symbols.

*Module:* `wolfsymb.ibp`

## Details

- Σ x_b D_b = k^T A k + 2 B·k + C: U = det A, F = Σ adj(A)_{ll'} B_l·B_l' − C U (the sign convention of the propagators as given).

## Examples

### Basic examples

```python
bubble.symanzik()
```
```text
= (x1 + x2, -3 * x1 * x2)
```

## Related functions

[`ibp.Family.sector_is_zero`](ibp.Family.sector_is_zero.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
