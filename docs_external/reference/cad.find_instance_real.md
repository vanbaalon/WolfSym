# cad.find_instance_real

> `cad.find_instance_real(formula, vars, n=1)`  
> up to n exact real points satisfying the formula; [] proves there is none.

*Module:* `wolfsymb.cad`

## Details

- Full-dimensional cells are tried first, so rational witnesses are preferred.
- With n=1 a cylindrical algebraic covering searches for the witness (no full projection); an empty answer is a proof that the covering intervals cover the whole space.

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
z, w = symbols('z w')
cad.find_instance_real(parse('x*y + z*w > 1 && x^3 + y^3 + z^3 + w^3 < 1'), [x, y, z, w])
```
```text
= [{x: 0, y: 0, z: -1, w: -2}]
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

- Projection (C++ on FLINT `fmpz_mpoly`): D. Lazard, *An improved projection for cylindrical algebraic
  decomposition*, 1994, valid for every input (S. McCallum, A. Parusinski, L. Paunescu, *Validity proof of Lazard's
  method for CAD construction*, J. Symbolic Comput. 92 (2019)): leading and trailing coefficients, discriminants,
  resultants; the trailing coefficient only for polynomials that can vanish identically (C. W. Brown, S. McCallum,
  *Enhancements to Lazard's method for cylindrical algebraic decomposition*, CASC 2020). Lazard lifting: a polynomial
  that vanishes identically over a sample is replaced by its Lazard residue (lex-least valuation: S. McCallum,
  H. Hong, *On Lazard's valuation and CAD construction*, arXiv 1501.06563). Equational constraints: S. McCallum,
  ISSAC 1999; J. H. Davenport, A. S. Nair, G. K. Sankaran, A. K. Uncu, *Lazard-style CAD and equational
  constraints*, ISSAC 2023. Up to wave 6: McCallum's projection with C. W. Brown's coefficient chains (J. Symbolic
  Comput. 32 (2001)) and H. Hong's improvement of Collins' projection (ISSAC 1990) as a fallback.
- Decisions and single witnesses: cylindrical algebraic coverings, E. Abraham, J. H. Davenport, M. England,
  G. Kremer, *Deciding the consistency of non-linear real arithmetic constraints with a conflict driven search using
  cylindrical algebraic coverings*, J. Log. Algebr. Methods Program. 119 (2021); quantifiers and Boolean structure:
  J. Nalbach, G. Kremer, *Extensions of the cylindrical algebraic covering method for quantifiers*, arXiv 2411.03070.
  Projection factors that vanish identically over a sample hand the problem to the Lazard CAD.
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
- Linear equations with a constant coefficient in an existential block are substituted first (V. Weispfenning,
  *The complexity of linear problems in fields*, J. Symbolic Comput. 5 (1988)).
- Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski, cvc5 or libpoly code is used.

## Related functions

[`cad.reduce_real`](cad.reduce_real.md) · [`find_instance`](find_instance.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
