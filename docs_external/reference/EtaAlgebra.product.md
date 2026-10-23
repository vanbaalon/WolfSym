# EtaAlgebra.product

> `E.product(f, g)`  
> the canonical form of f·g (quasi-shuffle within each shift class).

*Module:* `wolfsymb`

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
