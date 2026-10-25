# QuotientRing

> `QuotientRing(generators, relations, order="lex", base=None, backend="auto")`  
> a commutative quotient ring over ℚ(i)(parameters); usually built with `quotient_ring`.

*Module:* `wolfsymb`

## Details

- Attributes: `gens` (generators), `base`, `backend`, and the read-only properties `basis`, `relations`, `order`, `trivial` (the relations generate the whole ring) and `dimension`.
- Methods: `reduce` (also `R(e)`), `is_zero`, `equal`, `inverse`, `minimal_polynomial`, `standard_monomials`, `branch`, `series`.
- Elements are ordinary expressions; every method takes an expression or a string and returns an expression (or a series).
- A quotient ring can serve as the coefficient ring of a noncommutative algebra: `algebra(..., coefficients=R)`.

## Definition

For generators $x_1,\ldots,x_n$ and relations $f_1,\ldots,f_k$,

$$R = K[x_1,\ldots,x_n]\,/\,(f_1,\ldots,f_k),\qquad K = \mathbb{Q}(i)(p_1,\ldots,p_m),$$

where the parameters $p_j$ are all the other symbols that occur. With a reduced Gröbner basis
$G$ of the ideal, every element has a unique normal form $\operatorname{NF}_G(f)$, a $K$-linear
combination of standard monomials (monomials not divisible by any leading monomial of $G$), and
$f = h$ in $R$ exactly when $\operatorname{NF}_G(f) = \operatorname{NF}_G(h)$. The Zhukovsky variable of
integrability, $x + 1/x = u/g$, is the quotient $K[x]/(g x^2 - u x + g)$.

## Examples

### Basic examples

```python
R
```
```text
= QuotientRing([xp, xm], [2 * xp^2 * g - 2 * xp * u + 2 * g - I * xp, 2 * xm^2 * g - 2 * xm * u + 2 * g + I * xm], order='lex')
```

```python
R.gens
```
```text
= (xp, xm)
```

```python
R.backend, R.order, R.trivial
```
```text
= ('buchberger', 'lex', False)
```

### Scope

The zero ring: 1 lies in the ideal


```python
T = quotient_ring([x, y], [x*y - 1, x])
T.trivial, T.basis, T.reduce(x + 5)
```
```text
= (True, [1], 0)
```

### Options

```python
T = QuotientRing([x], [x**2 - a], base=[a])
T.reduce(x**3)
```
```text
= x * a
```

```python
Q1 = QuotientRing([x, y], [x**2 - y, y**2 - 1], order='degrevlex', backend='native')
Q1.order, Q1.backend
```
```text
= ('degrevlex', 'buchberger')
```

```python
Q2 = QuotientRing([x, y], [x**2 - y, y**2 - 1], order='lex', backend='buchberger')
Q2.basis
```
```text
= [x^2 - y, y^2 - 1]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` | str | `'lex'` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |
| `base` |  | `None` | Optional list of parameter symbols (default None, meaning no restriction); when given, every relation may involve only the generators and these symbols, otherwise ValueError is raised, and all of them remain coefficients in Q(i)(parameters). |
| `backend` | str | `'auto'` | how the result is computed (see the forms above) |

## Algorithms and credits

- Gröbner bases and Buchberger's algorithm: B. Buchberger, *Ein Algorithmus zum Auffinden der
  Basiselemente des Restklassenringes nach einem nulldimensionalen Polynomideal*, PhD thesis,
  Innsbruck (1965); English translation in J. Symbolic Comput. 41 (2006) 475–511,
  [doi:10.1016/j.jsc.2005.09.007](https://doi.org/10.1016/j.jsc.2005.09.007).
- Criteria used to skip S-pairs: the product criterion (coprime leading monomials) and the chain
  criterion, B. Buchberger, *A criterion for detecting unnecessary reductions in the construction of
  Gröbner bases*, EUROSAM 1979, LNCS 72, [doi:10.1007/3-540-09519-5_52](https://doi.org/10.1007/3-540-09519-5_52).
  Pairs are taken in the normal selection strategy (smallest lcm first), B. Buchberger, *Gröbner bases:
  an algorithmic method in polynomial ideal theory*, in N. K. Bose (ed.), Multidimensional Systems
  Theory, Reidel (1985).
- Coefficients in K = ℚ(i)(parameters) are handled fraction-free: the S-polynomials and reductions use
  pseudo-division (multiplying by leading coefficients in ℚ[parameters, i], never dividing), the
  polynomials are kept primitive with real leading coefficients, and the polynomial arithmetic is
  FLINT's `fmpq_mpoly` ([flintlib.org](https://flintlib.org)).
- Background (normal forms, standard monomials, finiteness theorem): D. Cox, J. Little, D. O'Shea,
  *Ideals, Varieties, and Algorithms*, Springer, 4th ed. (2015),
  [doi:10.1007/978-3-319-16721-3](https://doi.org/10.1007/978-3-319-16721-3).

## Related functions

[`quotient_ring`](quotient_ring.md) · [`QuotientRing.reduce`](QuotientRing.reduce.md) · [`QuotientRing.basis`](QuotientRing.basis.md) · [`QuotientRing.inverse`](QuotientRing.inverse.md) · [`QuotientRing.branch`](QuotientRing.branch.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
