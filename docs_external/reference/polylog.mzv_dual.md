# polylog.mzv_dual

> `polylog.mzv_dual(s)`  
> the dual word: ζ(s) = ζ(dual s) (positive indices).

*Module:* `wolfsymb.polylog`

## Details

- Duality ζ(s) = ζ(dual s) holds for positive indices with s1 ≥ 2: the 0/1 word of s is reversed and 0 ↔ 1 exchanged.
- Useful for checks and for choosing the cheaper of the two words.

## Examples

### Basic examples

```python
polylog.mzv_dual((3, 1))
```
```text
= (3, 1)
```

```python
polylog.mzv_dual((2, 1))
```
```text
= (3,)
```

## Related functions

[`polylog.mzv_letters`](polylog.mzv_letters.md) · [`zeta_reduce`](zeta_reduce.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
