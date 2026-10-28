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
- Virtual substitution for existential blocks in which every atom has degree <= 2 in the eliminated variable
  (V. Weispfenning, *Quantifier elimination for real algebra - the quadratic case and beyond*, AAECC 8 (1997);
  R. Loos, V. Weispfenning, *Applying linear quantifier elimination*, Comput. J. 36 (1993); test points, Gauss
  elimination and the substitution of square-root and infinitesimal terms as in M. Kosta, *New concepts for real
  quantifier elimination by virtual substitution*, PhD thesis, Saarland University, 2016), with the answer simplified
  as in A. Dolzmann, T. Sturm, *Simplification of quantifier-free formulae over ordered fields*, J. Symbolic Comput.
  24 (1997): atoms on irreducible factors, sign sets of one polynomial merged, context simplification, equations
  substituted, absorption. It is used for two existential variables under a parametric equation (the decomposition
  over the free variables is then large) and for one existential variable when the answer is short.
- Time limits inside the projection: FLINT's resultants cannot be interrupted, so larger resultants and
  discriminants use the modular method (G. E. Collins, *The calculation of multivariate polynomial resultants*,
  J. ACM 18 (1971); dense evaluation and interpolation modulo word primes, combined up to the Goldstein-Graham bound,
  A. J. Goldstein, R. L. Graham, SIAM Rev. 16 (1974)) or the subresultant chain (H. Cohen, *A Course in
  Computational Algebraic Number Theory*, Algorithm 3.3.7), both checking the deadline between steps; a
  factorisation whose estimated time exceeds the time left fails at once with E_BUDGET_TIME, and projection
  polynomials above 400000 terms with E_BUDGET_EXPANSION.
- Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski, cvc5 or libpoly code is used.

## Related functions

[`solve`](solve.md) · [`coefficients`](coefficients.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
