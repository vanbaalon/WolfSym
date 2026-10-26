# EtaAlgebra.product

> `E.product(f, g)`  
> the canonical form of f·g (quasi-shuffle within each shift class).

*Module:* `wolfsymb`

## Details

- Words in the same shift class (shifts differing by a multiple of i) are multiplied by the quasi-shuffle (stuffle) product; words from different classes stay as a product.
- The result is in the canonical form of `E.canonical`, so equal products print identically.

## Examples

### Basic examples

```python
E.product(eta(u, 2), eta(u, 3))
```
```text
= eta(u, 2, 3) + eta(u, 3, 2) + eta(u, 5)
```

```python
E.product(eta(u, -1), eta(u, -1))
```
```text
= 2 * eta(u, -1, -1) + eta(u, 2)
```

## Algorithms and credits

Memoised quasi-shuffle on word pairs (Hoffman 2000); indices add and twists multiply when letters merge.

## Related functions

[`eta.stuffle`](eta.stuffle.md) · [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
