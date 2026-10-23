# eta.stuffle

> `stuffle(a, b)`  
> the quasi-shuffle (stuffle) product of two words, as {word: multiplicity}.

*Module:* `wolfsymb.eta`

## Details

- Same product for η-words and for multiple zeta values; negative letters are twisted and multiply when letters merge.

## Definition

$(a\,w) * (b\,v) = a\,(w * b v) + b\,(a w * v) + (a \oplus b)\,(w * v)$, with $(s,z)\oplus(t,y) = (s+t, zy)$.

## Examples

### Basic examples

```python
stuffle([2], [3])
```
```text
= {(2, 3): 1, (3, 2): 1, (5,): 1}
```

```python
stuffle([2, 1], [-2])
```
```text
= {(-4, 1): 1, (-2, 2, 1): 1, (2, -3): 1, (2, -2, 1): 1, (2, 1, -2): 1}
```

## Algorithms and credits

M. E. Hoffman, *Quasi-shuffle products* (2000), [arXiv:math/9907173](https://arxiv.org/abs/math/9907173).

## Related functions

[`EtaAlgebra.product`](EtaAlgebra.product.md) · [`polylog.stuffle`](polylog.stuffle.md) · [`polylog.shuffle`](polylog.shuffle.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
