# definite.dirichletBeta

> `definite.dirichletBeta(n)`  
> Dirichlet's β(n) = Σ_{k≥0} (−1)^k/(2k + 1)ⁿ for an integer n ≥ 1, exactly.

*Module:* `wolfsymb.definite`

## Details

- β(2m + 1) = (−1)^m E_{2m} π^(2m+1)/(4^(m+1) (2m)!) (Euler numbers); β(2) = `Catalan`; other even n through polygamma(n − 1, 1/4). Constants of this kind appear in hyperlogarithm integrals with the letter −1 and i.

## Examples

### Basic examples

```python
[dirichletBeta(j) for j in (1, 2, 3)]
```
```text
= [pi / 4, Catalan, pi^3 / 32]
```

```python
dirichletBeta(4)
```
```text
= (polygamma(3, 1/4) / 3 - 8 * pi^4 / 3) / 256
```

## Related functions

[`Catalan`](Catalan.md) · [`polygamma`](polygamma.md) · [`zeta`](zeta.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
