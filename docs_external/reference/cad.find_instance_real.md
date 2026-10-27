# cad.find_instance_real

> `cad.find_instance_real(formula, vars, n=1)`  
> up to n exact real points satisfying the formula; [] proves there is none.

*Module:* `wolfsymb.cad`

## Details

- Full-dimensional cells are tried first, so rational witnesses are preferred.

## Examples

### Basic examples

```python
cad.find_instance_real(parse('eq(x^2 + y^2, 1) && x*y > 1/4'), [x, y])
```
```text
= [{x: -1/2, y: -sqrt(3) / 2}]
```

```python
cad.find_instance_real(parse('x^2 + y^2 < 0'), [x, y])
```
```text
= []
```

```python
cad.find_instance_real(parse('x^2 + y^2 < 1'), [x, y], n=3)
```
```text
= [{x: 0, y: 0}, {x: 0, y: 1/2}, {x: 0, y: 2/3}]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `n` |  | `1` | Up to ``n`` witnesses ``{var: exact value}`` of the formula over the reals (lazy search; sector cells, hence rational coordinates, are tried first). |

## Returns

list of dicts {var: exact value} (rationals, radicals or root objects)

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

[`cad.reduce_real`](cad.reduce_real.md) · [`find_instance`](find_instance.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
