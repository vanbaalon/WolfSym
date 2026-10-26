# polylog.stuffle

> `polylog.stuffle(a, b)`  
> the quasi-shuffle product of two signed words.

*Module:* `wolfsymb.polylog`

## Details

- Returns {word: multiplicity}: ζ(a) ζ(b) = Σ n ζ(w). Merged letters add their indices and multiply their signs (signed words as in `mzv`).
- The same product as the η-word product of `eta.stuffle`.

## Examples

### Basic examples

```python
polylog.stuffle((2,), (3,))
```
```text
= {(2, 3): 1, (3, 2): 1, (5,): 1}
```

## Related functions

[`eta.stuffle`](eta.stuffle.md) · [`polylog.shuffle`](polylog.shuffle.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
