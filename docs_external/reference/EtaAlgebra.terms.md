# EtaAlgebra.terms

> `E.terms(f)`  
> the canonical form as a list of (coefficient, [(shift, word), …]).

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
E.terms(eta(u, 2) * eta(u + I/2, 3) + u)
```
```text
= [(u, []), (1, [(0, (2,)), (1/2 * I, (3,))])]
```

## Related functions

[`EtaAlgebra.summary`](EtaAlgebra.summary.md) · [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
