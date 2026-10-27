# cad.solve_always

> `cad.solve_always(equations, vars, params=None)`  
> the parameter values for which the equations hold identically in vars (all coefficients vanish).

*Module:* `wolfsymb.cad`

## Examples

### Basic examples

```python
cad.solve_always([parse('a*x + b - 2*x - 3')], [x])
```
```text
= [{a: 2, b: 3}]
```

```python
cad.solve_always([parse('a*x^2 + b*x + c')], [x], params=[a, b, c])
```
```text
= [{a: 0, b: 0, c: 0}]
```

```ws
solveAlways(a*x + b = 2*x + 3, {x})
```
```text
{{a: 2, b: 3}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `params` |  | `None` | the parameters to solve for (default: the other symbols) |

## Returns

list of dicts parameter -> value (over the complexes, as Mathematica)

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

[`solve`](solve.md) · [`coefficients`](coefficients.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
