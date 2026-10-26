# polylog.shuffle

> `polylog.shuffle(a, b)`  
> the shuffle product of two letter words (G(a) G(b) = Σ n G(w)).

*Module:* `wolfsymb.polylog`

## Details

- Returns {word: multiplicity}: G(a; y) G(b; y) = Σ n G(w; y) over the shuffles of the two letter words.
- Together with `polylog.stuffle` it gives the double-shuffle relations between MZVs.

## Examples

### Basic examples

```python
polylog.shuffle((0, 1), (1,))
```
```text
= {(0, 1, 1): 2, (1, 0, 1): 1}
```

## Related functions

[`polylog.stuffle`](polylog.stuffle.md) · [`polylog.mzv_letters`](polylog.mzv_letters.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
