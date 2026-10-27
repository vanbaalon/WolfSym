# cad.cylindrical_decomposition

> `cad.cylindrical_decomposition(formula, vars)`  
> an equivalent formula in cylindrical form: x1 in intervals, then x2 between bounds that depend on x1, and so on.

*Module:* `wolfsymb.cad`

## Details

- Mathematica: `CylindricalDecomposition[f, {x1, ..., xn}]`.
- Bounds of degree 1 and 2 are written in radicals, constant bounds as `root` objects (radicals for binomials), and other bounds as `indexedRoot(p, xk, j)`, the j-th real root of p in xk (Mathematica `Root[p &, j]`).
- Cells are grouped by the outer condition (`0 < x < 1 && (y == f || y == g)`); a section over a point is written as its value (`x == 1 && y == 0`) and rational section values are substituted into the inner bounds.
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
eq(0, y) && eq(1, x) || 0 < x && x < 1 && (eq(y, sqrt(1 - x^2)) || eq(y, -sqrt(1 - x^2)))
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
= 3 * 2^(1/3) / 2 <= x && (y < indexedRoot(x * y - y^3 - 1, y, 2) && indexedRoot(x * y - y^3 - 1, y, 1) < y || indexedRoot(x * y - y^3 - 1, y, 3) < y) || x < 3 * 2^(1/3) / 2 && indexedRoot(x * y - y^3 - 1, y, 1) < y
```

```python
cad.cylindrical_decomposition(parse('eq(y^2, x^3 - x)'), [x, y])
```
```text
= eq(-1, x) && eq(0, y) || eq(0, x) && eq(0, y) || eq(0, y) && eq(1, x) || -1 < x && x < 0 && (eq(y, sqrt(x^3 - x)) || eq(y, -sqrt(x^3 - x))) || 1 < x && (eq(y, sqrt(x^3 - x)) || eq(y, -sqrt(x^3 - x)))
```

```python
z, w = symbols('z w')
cad.cylindrical_decomposition(parse('x^2 + y^2 + z^2 + w^2 < 1'), [x, y, z, w])
```
```text
= -1 < x && w < sqrt(1 - x^2 - y^2 - z^2) && x < 1 && y < sqrt(1 - x^2) && z < sqrt(1 - x^2 - y^2) && -sqrt(1 - x^2) < y && -sqrt(1 - x^2 - y^2) < z && -sqrt(1 - x^2 - y^2 - z^2) < w
```

## Returns

Expr: true, false, or a disjunction of cylindrical conjunctions

## Algorithms and credits

- Projection (C++ on FLINT `fmpz_mpoly`): S. McCallum, *An improved projection operation for cylindrical algebraic
  decomposition*, 1988 and 1998, with the coefficient chains of C. W. Brown, *Improved projection for cylindrical
  algebraic decomposition*, J. Symbolic Comput. 32 (2001); equational constraints: S. McCallum, *On projection in
  CAD-based quantifier elimination with equational constraints*, ISSAC 1999. Inputs that are not well oriented fall
  back to the projection of G. E. Collins with H. Hong's improvement, *An improvement of the projection operator in
  cylindrical algebraic decomposition*, ISSAC 1990.
- Lifting with validated numerics: A. Strzebonski, *Cylindrical algebraic decomposition using validated numerics*,
  J. Symbolic Comput. 41 (2006). Sample coordinates are rationals, exact FLINT `qqbar` numbers (F. Johansson,
  *Calcium*, ISSAC 2021) or Arb balls refined on demand; real roots of stack polynomials are isolated in ball
  arithmetic (Arb `acb_poly_find_roots`, Newton inclusion discs, a conjugate test for reality), and the facts numerics
  cannot prove (a multiple or common root) come from the projection: a factor vanishes at a sample exactly when it is
  recorded there; a unique double or common root is located by the first subresultant. Other degenerate stacks are
  computed exactly over Q(alpha) or Q(alpha)[beta]/(phi): Euclid, Yun's squarefree decomposition (D. Y. Y. Yun, 1976)
  and a coprime basis, with dynamic evaluation (J. Della Dora, C. Dicrescenzo, D. Duval, *About a new method for
  computing in algebraic number fields*, EUROCAL 1985) when phi factors; deeper towers use the norm
  Res_t(h(t), g(t, u)) (B. M. Trager, ISSAC 1976).
- Rational sample points in sectors (simplest rational between the isolating balls), so that full-dimensional cells
  and find_instance witnesses avoid algebraic arithmetic (A. Strzebonski, *Solving systems of strict polynomial
  inequalities*, J. Symbolic Comput. 29 (2000)).
- Quantifier elimination: G. E. Collins, *Quantifier elimination for real closed fields by cylindrical algebraic
  decomposition*, LNCS 33, 1975; G. E. Collins and H. Hong, *Partial cylindrical algebraic decomposition for
  quantifier elimination*, J. Symbolic Comput. 12 (1991).
- Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski, cvc5 or libpoly code is used.

## Related functions

[`cad.reduce_real`](cad.reduce_real.md) · [`cad.resolve_real`](cad.resolve_real.md) · [`cad.decompose`](cad.decompose.md) · [`root_intervals`](root_intervals.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
