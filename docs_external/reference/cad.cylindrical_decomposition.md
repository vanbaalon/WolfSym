# cad.cylindrical_decomposition

> `cad.cylindrical_decomposition(formula, vars)`  
> an equivalent formula in cylindrical form: x1 in intervals, then x2 between bounds that depend on x1, and so on.

*Module:* `wolfsymb.cad`

## Details

- Mathematica: `CylindricalDecomposition[f, {x1, ..., xn}]`.
- Bounds of degree 1 and 2 are written in radicals, constant bounds as `root` objects, and other bounds as `indexedRoot(p, xk, j)`, the j-th real root of p in xk (Mathematica `Root[p &, j]`).
- Adjacent cells with the same bounds are merged into one interval; equations in a conjunction are used as equational constraints (smaller projection).

## Examples

### Basic examples

```python
cad.cylindrical_decomposition(parse('x^2 + y^2 < 1'), [x, y])
```
```text
= -1 < x && x < 1 && y < sqrt(1 - x^2) && -sqrt(1 - x^2) < y
```

```ws
cylindricalDecomposition({x^2 + y^2 = 1, x > 0}, {x, y})
```
```text
eq(1, x) && eq(y, -sqrt(1 - x^2)) || eq(y, sqrt(1 - x^2)) && 0 < x && x < 1 || eq(y, -sqrt(1 - x^2)) && 0 < x && x < 1
```

### Scope

```python
cad.cylindrical_decomposition(parse('x*y > 1 && x + y < 4'), [x, y])
```
```text
= x < 0 && y < 1 / x || x < sqrt(3) + 2 && y < 4 - x && 1 / x < y && 2 - sqrt(3) < x
```

```python
cad.cylindrical_decomposition(parse('y^3 - x*y + 1 > 0'), [x, y])
```
```text
= root(4*z^3 - 27, 1) <= x && y < indexedRoot(x * y - y^3 - 1, y, 2) && indexedRoot(x * y - y^3 - 1, y, 1) < y || root(4*z^3 - 27, 1) <= x && indexedRoot(x * y - y^3 - 1, y, 3) < y || x < root(4*z^3 - 27, 1) && indexedRoot(x * y - y^3 - 1, y, 1) < y
```

## Returns

Expr: true, false, or a disjunction of cylindrical conjunctions

## Algorithms and credits

- Projection: S. McCallum, *An improved projection operation for cylindrical algebraic decomposition*, 1988 and 1998,
  with the coefficient chains of C. W. Brown, *Improved projection for cylindrical algebraic decomposition*,
  J. Symbolic Comput. 32 (2001); equational constraints: S. McCallum, *On projection in CAD-based quantifier
  elimination with equational constraints*, ISSAC 1999.
- Lifting with exact sample points: rationals and FLINT `qqbar` algebraic numbers (F. Johansson, *Calcium*, ISSAC 2021);
  over algebraic points the norm Res_t(h(t), g(t, u)) (B. M. Trager, ISSAC 1976) gives the candidate roots, decided by
  ball arithmetic over the conjugates of the primitive element with an exact fallback.
- Quantifier elimination: G. E. Collins, *Quantifier elimination for real closed fields by cylindrical algebraic
  decomposition*, LNCS 33, 1975; G. E. Collins and H. Hong, *Partial cylindrical algebraic decomposition for
  quantifier elimination*, J. Symbolic Comput. 12 (1991).
- Reimplemented from the papers; no QEPCAD, Redlog or SyNRAC code is used.

## Related functions

[`cad.reduce_real`](cad.reduce_real.md) · [`cad.resolve_real`](cad.resolve_real.md) · [`cad.decompose`](cad.decompose.md) · [`root_intervals`](root_intervals.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
