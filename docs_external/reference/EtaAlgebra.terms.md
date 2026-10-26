# EtaAlgebra.terms

> `E.terms(f)`  
> the canonical form as a list of (coefficient, [(shift, word), …]).

*Module:* `wolfsymb`

## Details

- The data view of the canonical form: each term is (coefficient, [(shift, word), …]) with the word as a tuple of signed indices; the empty list stands for the rational part.
- Use it to iterate over a large result instead of printing it.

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
