# EtaAlgebra.diff

> `E.diff(f)`  
> the derivative dF/du in canonical form.

*Module:* `wolfsymb`

## Details

- Differentiates term by term: rational coefficients by the ordinary rule, each η-word by raising one index at a time (d/du η_s(u) = −s η_{s+1}(u) for depth 1), so the result stays in the algebra.
- The result is canonical (`E.canonical`).

## Examples

### Basic examples

```python
E.diff(eta(u, 2, 1))
```
```text
= -eta(u, 2, 2) - 2 * eta(u, 3, 1)
```

```python
E.diff(u**2 * eta(u, -2))
```
```text
= 2 * u * eta(u, -2) - 2 * u^2 * eta(u, -3)
```

## Related functions

[`eta`](eta.md) · [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
