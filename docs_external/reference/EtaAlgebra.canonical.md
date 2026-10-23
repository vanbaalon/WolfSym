# EtaAlgebra.canonical

> `E.canonical(f)`  
> the canonical form of an expression built from rational functions of u and η-functions.

*Module:* `wolfsymb`

## Details

- Integer shifts are removed, products in one shift class are linearised (quasi-shuffle), coefficients are put in partial fractions.
- Two expressions are equal as functions exactly when their canonical forms are identical (assuming the η-words are linearly independent over rational functions).

## Examples

### Basic examples

```python
E.canonical(eta(u, 2) * eta(u, 3))
```
```text
= eta(u, 2, 3) + eta(u, 3, 2) + eta(u, 5)
```

```python
E.canonical(eta(u + I, 2, 1))
```
```text
= eta(u, 2, 1) - eta(u, 2) / u + 1 / u^3
```

### Scope

```python
E.canonical((eta(u, -2) + 1/u)**2)
```
```text
= 2 * eta(u, -2, -2) + eta(u, 4) + 2 * eta(u, -2) / u + 1 / u^2
```

```python
E.canonical(eta(u + I/2, 2) / (u + I/2 + 2*I))
```
```text
= eta(u + 1/2 * I, 2) / (u + 5/2 * I)
```

## Related functions

[`EtaAlgebra`](EtaAlgebra.md) · [`EtaAlgebra.shift`](EtaAlgebra.shift.md) · [`EtaAlgebra.product`](EtaAlgebra.product.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
