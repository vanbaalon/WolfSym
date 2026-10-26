# polylog.mzv_letters

> `polylog.mzv_letters(s)`  
> the G-word of an MZV / Euler sum: ζ(s) = (−1)ᵏ G(a; 1), letters 0, ±1.

*Module:* `wolfsymb.polylog`

## Details

- The iterated-integral form: ζ(s1, …, sk) = (−1)ᵏ G(a; 1) with letters 0 and ±1 (signs of alternating indices become letters −1).
- Pair it with `polylog.shuffle` to multiply MZVs as iterated integrals.

## Examples

### Basic examples

```python
polylog.mzv_letters((3, 1))
```
```text
= [0, 0, 1, 1]
```

```python
polylog.mzv_letters((2, -1))
```
```text
= [0, 1, -1]
```

## Related functions

[`polylog.mzv_dual`](polylog.mzv_dual.md) · [`polylog.shuffle`](polylog.shuffle.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
