# elliptic.to_carlson

> `elliptic.to_carlson(e)`  
> e with K, E, Π and F, E, Π written in R_F, R_D, R_J.

*Module:* `wolfsymb.elliptic`

## Details

- F(φ|m) = sin φ R_F(cos²φ, 1 − m sin²φ, 1) and the like (DLMF 19.25). A numerical amplitude is first reduced to |Re φ| ≤ π/2 by quasi-periodicity; for a symbolic amplitude a piecewise keeps the original outside that range.

## Examples

### Basic examples

```python
to_carlson(ellipticK(m))
```
```text
= carlsonRF(0, 1 - m, 1)
```

```python
to_carlson(ellipticE(5, Fraction(1, 3)))
```
```text
= carlsonRD(cos(2 * pi - 5)^2, 1 - sin(2 * pi - 5)^2 / 3, 1) * sin(2 * pi - 5)^3 / 9 - carlsonRF(cos(2 * pi - 5)^2, 1 - sin(2 * pi - 5)^2 / 3, 1) * sin(2 * pi - 5) - 4 * carlsonRD(0, 2/3, 1) / 9 + 4 * carlsonRF(0, 2/3, 1)
```

## Related functions

[`carlsonRF`](carlsonRF.md) · [`ellipticF`](ellipticF.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
