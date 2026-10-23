# EtaAlgebra.shift

> `E.shift(f, d)`  
> F(u + d) in canonical form, for a Gaussian rational d.

*Module:* `wolfsymb`

## Details

- Equivalent to substituting u → u + d and taking the canonical form, but works directly on the representation.

## Examples

### Basic examples

```python
E.shift(eta(u, 2), I)
```
```text
= eta(u, 2) - 1 / u^2
```

```python
E.shift(eta(u, 2, 1), -I)
```
```text
= eta(u, 2, 1) + eta(u, 2) / (u - I)
```

### Properties and relations

```python
E.shift(E.shift(eta(u, 3, 1) * u, 2*I), -2*I) == E.canonical(eta(u, 3, 1) * u)
```
```text
= True
```

## Related functions

[`EtaAlgebra.canonical`](EtaAlgebra.canonical.md) · [`EtaAlgebra.Sigma`](EtaAlgebra.Sigma.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
