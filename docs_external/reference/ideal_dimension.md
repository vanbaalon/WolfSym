# ideal_dimension

> `ideal_dimension(polys, gens)`  
> (dimension, independent generators): the dimension of the solution set and a maximal independent set.

*Module:* `wolfsymb`

## Details

- Mathematica: `Dimension` from the `GroebnerBasis` package; Singular `dim`, `indepSet`.
- The dimension is 0 for finitely many solutions, −1 for none (the unit ideal). The independent generators are a largest set U such that no leading monomial of the degrevlex basis involves only variables of U (Kredel–Weispfenning); along the solution set they can be chosen freely, generically.
- Rational coefficients; at most 24 generators.

## Examples

### Basic examples

```python
ideal_dimension([x*y - 1, y*z], [x, y, z])
```
```text
= (1, [x])
```

```python
ideal_dimension([x**2 + y**2 + z**2 - 1], [x, y, z])
```
```text
= (2, [y, z])
```

### Scope

```python
ideal_dimension([x - 1, y - 2], [x, y]), ideal_dimension([x, x - 1], [x, y])
```
```text
= ((0, []), (-1, []))
```

## Algorithms and credits

- H. Kredel and V. Weispfenning, *Computing dimension and independent sets for polynomial ideals*, J. Symbolic Comput. 6 (1988). The degrevlex basis by F4 (see `groebner_basis`).

## Related functions

[`groebner_basis`](groebner_basis.md) · [`solve`](solve.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
