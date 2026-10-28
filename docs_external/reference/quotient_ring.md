# quotient_ring

> `quotient_ring(generators, relations)`  
> the commutative quotient ring K[generators]/(relations) over K = ℚ(i)(parameters).
>
> `quotient_ring(generators, relations, order="lex", base=None, backend="auto")`  
> chooses the monomial order, restricts the allowed parameters, or picks the Gröbner engine.

*Module:* `wolfsymb`

## Details

- Every symbol in the relations that is not a generator is a parameter, an element of the coefficient field; dividing by g or by u + I/2 is allowed. An atom that contains a generator (such as `sin(x)`) is rejected.
- Relations are expressions equal to zero (or strings, parsed with the generators and `base` as symbols). They must be polynomial in the generators; parameters may appear in denominators.
- `order`: "lex" (default; the first generator is the most significant), "deglex" or "degrevlex".
- `base=[a, b, ...]` declares the parameters; a relation using any other symbol raises ValueError.
- `backend`: "buchberger" (built in), "msolve" (rational coefficients, no parameters, degrevlex) or "singular" (parameters allowed, any order, real coefficients). "auto" uses the built-in engine below five generators, else msolve or Singular when the binary is installed and the system qualifies. The engine used is `R.backend`.
- Returns a `QuotientRing`. Calling the ring, `R(e)`, is `R.reduce(e)`.
- Mathematica: `GroebnerBasis[rels, gens, CoefficientDomain -> RationalFunctions]` for the basis and `PolynomialReduce[e, basis, gens]` for the remainder (the basis agrees up to factors in K).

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

Two Zhukovsky variables x± with x± + 1/x± = (u ± I/2)/g:


```python
R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
R.reduce(xp + 1/xp)
```
```text
= (u + 1/2 * I) / g
```

```python
R.reduce(xp**2)
```
```text
= (u * xp - g + 1/2 * I * xp) / g
```

```python
Q = quotient_ring([x], [x**2 - 2])
Q.reduce((1 + x)**5)
```
```text
= 29 * x + 41
```

### Scope

Relations can be strings:


```python
quotient_ring(['x'], ['x^2 - 3']).reduce('x^3')
```
```text
= 3 * x
```

A positive-dimensional quotient (the circle):


```python
C = quotient_ring([x, y], [x**2 + y**2 - 1])
C.reduce(x**4)
```
```text
= y^4 - 2 * y^2 + 1
```

Parameters in the relations and in denominators:


```python
quotient_ring([x, y], [x*y - a, y**2 - 2]).reduce(1/x)
```
```text
= y / a
```

### Options

The basis depends on the monomial order:


```python
quotient_ring([x, y], [x**2 - y, y**2 - x], order='lex').basis
```
```text
= [x - y^2, y^4 - y]
```

```python
quotient_ring([x, y], [x**2 - y, y**2 - x], order='degrevlex').basis
```
```text
= [x^2 - y, y^2 - x]
```

base declares the allowed parameters:


```python
b = symbol('b')
quotient_ring([x, y], ['x^2 - a', 'y - x*b'], base=[a, b]).basis
```
```text
= [b * x - y, y^2 - a * b^2]
```

An external engine (here Singular, if installed):


```python
quotient_ring([x, y], [x**2 - y, y**2 - x], backend='singular').basis
```
```text
= [x - y^2, y^4 - y]
```

### Applications

x+ / x- expanded at large u on the physical branch x ~ u/g:


```python
R.series(xp/xm, u, oo, order=3, branches={xp: u/g, xm: u/g})
```
```text
= 1 + I / u - 1 / (2 * u^2) + (2 * I * g^2 - 1/4 * I) / u^3 + O(1 / u^4)
```

### Properties and relations

Normal forms are canonical, so equality is decidable:


```python
R.reduce(xp**2 - (u + I/2)/g*xp) == R.reduce(-1)
```
```text
= True
```

```python
R.is_zero(g*xp**2 - (u + I/2)*xp + g)
```
```text
= True
```

### Possible issues

```python
# raises: relations must be polynomial in the generators (clear denominators first)
quotient_ring([x], [x + 1/x - u/g])
```
```text
! UnsupportedDomainError: quotient ring: relations must be polynomial in the generators
```

```python
# raises: msolve needs degrevlex, rational coefficients and no parameters
quotient_ring([x, y], [x**2 - y, y**2 - x], backend='msolve')
```
```text
! ValueError: msolve needs rational coefficients, no parameters, degrevlex order and the msolve binary
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `None` | Optional list of parameter symbols (default None, meaning no restriction); when given, every relation may involve only the generators and these symbols, otherwise ValueError is raised, and all of them remain coefficients in Q(i)(parameters). |
| `order` | str | `'lex'` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |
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

- msolve (F4 algorithm, rational coefficients, degrevlex): J. Berthomieu, C. Eder, M. Safey El Din,
  *msolve: a library for solving polynomial systems*, ISSAC 2021,
  [doi:10.1145/3452143.3465545](https://doi.org/10.1145/3452143.3465545), [arXiv:2104.03572](https://arxiv.org/abs/2104.03572);
  F4: J.-C. Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*, J. Pure Appl.
  Algebra 139 (1999) 61–88, [doi:10.1016/S0022-4049(99)00005-5](https://doi.org/10.1016/S0022-4049(99)00005-5).
- Singular (`std` with `option(redSB)`, coefficient field ℚ(parameters)): W. Decker, G.-M. Greuel,
  G. Pfister, H. Schönemann, *Singular — a computer algebra system for polynomial computations*,
  [singular.uni-kl.de](https://www.singular.uni-kl.de).
- An external basis is trusted to generate no more than the relations; WolfSymb interreduces it and
  checks that every relation reduces to zero modulo it.

## Related functions

[`QuotientRing`](QuotientRing.md) · [`QuotientRing.reduce`](QuotientRing.reduce.md) · [`QuotientRing.basis`](QuotientRing.basis.md) · [`QuotientRing.series`](QuotientRing.series.md) · [`algebra`](algebra.md) · [`solve_linear`](solve_linear.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
