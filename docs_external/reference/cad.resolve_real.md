# cad.resolve_real

> `cad.resolve_real(formula, prefix, free=None)`  
> eliminate the quantifier prefix [("exists" or "forAll", variables), ...] (outermost first) over the reals.

*Module:* `wolfsymb.cad`

## Details

- Mathematica: `Resolve[ForAll[x, Exists[y, f]], Reals]`. Partial CAD: quantified levels are lifted lazily and a stack stops at the first witness (exists) or counterexample (forAll).
- The answer is in Reduce style: symmetric bounds as `abs(a) <= c`, two open pieces around one excluded point as `a != c`.

## Examples

### Basic examples

```python
cad.resolve_real(parse('a*x^2 + b*x + c > 0'), [('forAll', [x])], free=[a, b, c])
```
```text
= eq(0, a) && eq(0, b) && 0 < c || 0 < a && b^2 / (4 * a) < c
```

```python
cad.resolve_real(parse('eq(x^2 + a*x + 1, 0)'), exists=[x], free=[a])
```
```text
= 2 <= a || a <= -2
```

```python
cad.resolve_real(parse('x^2 + a*x + b >= 0'), forall=[x], free=[a, b])
```
```text
= a^2 / 4 <= b
```

```python
cad.resolve_real(parse('x*y^2 >= 0'), [('exists', [x]), ('forAll', [y])])
```
```text
= true
```

```python
cad.resolve_real(parse('eq(x^2 + y^2, 1) && eq(x + y, a)'), exists=[x, y], free=[a])
```
```text
= abs(a) <= sqrt(2)
```

```ws
resolve(x^2 + a*x + 1 = 0, {{"exists", {x}}})
```
```text
2 <= a || a <= -2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `exists` |  | `'()'` | alternative to prefix: variables bound by exists |
| `forall` |  | `'()'` | variables bound by forAll |
| `free` |  | `None` | free variables of the answer, outermost first (default: sorted) |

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

[`cad.reduce_real`](cad.reduce_real.md) · [`cad.find_instance_real`](cad.find_instance_real.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
