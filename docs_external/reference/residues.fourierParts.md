# residues.fourierParts

> `residues.fourierParts(f, x)`  
> {k: R_k} with f = Σ R_k(x) e^{ikx} (R_k rational in x, k free of x), or None.

*Module:* `wolfsymb.residues`

## Details

- cos(kx) and sin(kx) are written through e^{±ikx}; each part is closed in the half plane where its exponential decays (Jordan's lemma) by `residues.residueIntegral`.

## Examples

### Basic examples

```python
fourierParts(cos(x)/(1 + x**2), x)
```
```text
= {-1: 1 / (2 * (x^2 + 1)), 1: 1 / (2 * (x^2 + 1))}
```

```python
fourierParts(x*sin(2*x)/(x**2 + 4), x)
```
```text
= {-2: 1/2 * I * x / (x^2 + 4), 2: -1/2 * I * x / (x^2 + 4)}
```

## Related functions

[`residues.residueIntegral`](residues.residueIntegral.md) · [`trig_to_exp`](trig_to_exp.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
