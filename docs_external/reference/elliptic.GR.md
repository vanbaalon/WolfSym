# elliptic.GR

> `elliptic.GR.F(phi, k), GR.E(phi, k), GR.Pi(phi, n, k), GR.K(k), GR.Ec(k), GR.D(phi, k)`  
> Gradshteyn-Ryzhik's elliptic integrals (modulus k) as WolfSymb expressions (parameter k²).

*Module:* `wolfsymb.elliptic`

## Details

- G&R 8.111: Π(φ, n, k) has 1 − n sin²α in the denominator (the same sign as Mathematica); D(φ, k) = (F − E)/k²; `Ec` is the complete E(k).

## Examples

### Basic examples

```python
GR.F(phi, k)
```
```text
= ellipticF(phi, k^2)
```

```python
GR.Pi(phi, n, k)
```
```text
= ellipticPi(n, phi, k^2)
```

```python
GR.D(phi, k)
```
```text
= (ellipticF(phi, k^2) - ellipticE(phi, k^2)) / k^2
```

## Related functions

[`ellipticF`](ellipticF.md) · [`ellipticPi`](ellipticPi.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
