# groebner_basis

> `groebner_basis(polys, gens)`  
> the reduced Gröbner basis in degrevlex, sorted by decreasing leading monomial.
>
> `groebner_basis(polys, gens, order)`  
> with order `"lex"`, `"deglex"` or `"degrevlex"`; the first generator is the largest.
>
> `groebner_basis(polys, gens, modulus=p)`  
> over F_p (p < 2³¹, rational coefficients).
>
> `groebner_basis(polys, gens, modulus=p, probabilistic=False)`  
> over F_p with exact linear algebra.

*Module:* `wolfsymb`

## Details

- Mathematica: `GroebnerBasis[polys, gens, MonomialOrder -> DegreeReverseLexicographic]`.
- Coefficients in Q(i) use F4: multi-modular over Q, with the trace of the first prime replayed for the others. Every element has leading coefficient 1.
- Other symbols are parameters and the basis is computed over Q(i)(parameters); every element is then primitive over Q[parameters]. One real parameter uses evaluation and interpolation (F4 replays at many values of the parameter, rational reconstruction in it; katsura-5 with a parameter: 0.26 s, Mathematica 3.8 s); two or more parameters: the first prime learns which monomials occur, one parameter at a time (Zippel), later primes interpolate sparsely in the outer parameters, and the numerators over a common denominator are lifted (katsura-4 with two: 0.29 s, Mathematica 12.9 s; katsura-5 with two: 8.5 s, Mathematica over 20 minutes; katsura-4 with four: 5.5 s, Buchberger 235 s); when the interpolation has no plan (coefficients with thousands of terms) the generic Buchberger engine is used.
- Over F_p the F4 linear algebra is Monte-Carlo by default: blocks of rows are replaced by random combinations, reduced until several in a row vanish (a premature stop has probability below 1e-12 per block); `probabilistic=False` reduces every row. Over Q the trace is learned exactly and the result is checked at an independent prime.
- Lex on a zero-dimensional ideal is computed as grevlex followed by FGLM, per prime (F4 directly in lex lets intermediate degrees run away: katsura-4 in lex takes 2 ms this way).
- The result over Q is accepted when a further prime reproduces the reconstruction (probabilistic, as msolve and Singular's `modStd`).
- `quotient_ring` uses the same engine; its `basis` is this basis.

## Examples

### Basic examples

```python
groebner_basis([x**2 + y**2 - 1, x - y], [x, y], 'lex')
```
```text
= [x - y, y^2 - 1/2]
```

```python
groebner_basis([x**2 + y**2 - 1, x - y], [x, y])
```
```text
= [y^2 - 1/2, x - y]
```

### Scope

Over F_7:


```python
groebner_basis([x**2 + y**2 - 1, x - y], [x, y], modulus=7)
```
```text
= [y^2 + 3, x + 6 * y]
```

Gaussian coefficients:


```python
groebner_basis([x**3 - I, y**2 - x - I], [x, y], 'lex')
```
```text
= [x - y^2 + I, y^6 - 3 * I * y^4 - 3 * y^2]
```

The unit ideal:


```python
groebner_basis([x*y - 1, x], [x, y])
```
```text
= [1]
```

Parameters:


```python
groebner_basis([x**2 + a*y**2 - 1, x - y], [x, y])
```
```text
= [a * y^2 + y^2 - 1, x - y]
```

### Options

```python
groebner_basis([x**2 + y, x*y - 1], [x, y], modulus=7, probabilistic=False)
```
```text
= [x^2 + y, x * y + 6, y^2 + x]
```

### Applications

Cyclic-5 (20 elements):


```python
len(groebner_basis([x+y+z+t+b, x*y+y*z+z*t+t*b+b*x, x*y*z+y*z*t+z*t*b+t*b*x+b*x*y, x*y*z*t+y*z*t*b+z*t*b*x+t*b*x*y+b*x*y*z, x*y*z*t*b-1], [x, y, z, t, b]))
```
```text
= 20
```

### Scripts

```ws
groebnerBasis({x^2 + y, x y - 1}, {x, y})
```
```text
{x^2 + y, x * y - 1, y^2 + x}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | Rational coefficients use F4 (multi-modular over Q with a trace learned on the first prime; over F_p with ``modulus=p``, p < 2^31). |
| `probabilistic` | bool | `True` | Over F_p the linear algebra is Monte-Carlo by default (random combinations of row blocks, a block ending after several combinations in a row vanish: failure probability below 1e-12 per block); ``probabilistic=False`` reduces every row exactly. >>> x, y = symbols("x y") >>> groebner_basis([x**2 + y**2 - 1, x - y], [x, y], order="lex") [x - y, y^2 - 1/2] |

## Algorithms and credits

- **Lex order on zero-dimensional ideals:** F4 in grevlex, then FGLM modulo each prime (J.-C. Faugère, P. Gianni,
  D. Lazard and T. Mora, *Efficient computation of zero-dimensional Gröbner bases by change of ordering*,
  J. Symbolic Comput. 16 (1993), [doi:10.1006/jsco.1993.1051](https://doi.org/10.1006/jsco.1993.1051)); F4 runs
  directly in lex only for positive-dimensional ideals.
- **F4** (J.-C. Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*, J. Pure Appl. Algebra 139
  (1999), [doi:10.1016/S0022-4049(99)00005-5](https://doi.org/10.1016/S0022-4049(99)00005-5)): pairs of lowest
  lcm degree, symbolic preprocessing, and the reduction of the S-pair rows by the reducer rows modulo a 31-bit
  prime with 64-bit accumulators and delayed reduction, in parallel; the leftover rows are echelonized per
  chunk and merged (the column split of J.-C. Faugère and S. Lachartre, *Parallel Gaussian elimination for
  Gröbner bases computations in finite fields*, PASCO 2010).
- **Pair criteria:** the Gebauer–Möller update (R. Gebauer and H. M. Möller, *On an installation of Buchberger's
  algorithm*, J. Symbolic Comput. 6 (1988)), as UPDATE in T. Becker and V. Weispfenning, *Gröbner Bases*
  (Springer, 1993).
- **Over Q:** the multi-modular method with majority vote on the leading monomials, Chinese remaindering and
  rational reconstruction (E. A. Arnold, *Modular algorithms for computing Gröbner bases*, J. Symbolic Comput.
  35 (2003)); the trace of the first prime is replayed for the others, skipping pair handling, reducer search
  and zero reductions (C. Traverso, *Gröbner trace algorithms*, ISSAC 1988). The result is accepted when a
  further prime reproduces it (probabilistic, as Singular's `modStd` without its final test and msolve).
- **Gaussian coefficients:** primes p ≡ 1 (mod 4) and both embeddings i → ±√−1.
- **Tiny inputs:** a basis with small coefficients is reconstructed from two primes after a learning run of under
  0.3 ms (one prime at a time instead of parallel batches) and checked at two further primes. Lex bases of systems
  with Bézout number ≤ 8 and few terms, and small systems with parameters, are first computed by Buchberger's
  algorithm with the product and chain criteria (B. Buchberger, *Ein Algorithmus zum Auffinden der Basiselemente
  des Restklassenringes nach einem nulldimensionalen Polynomideal*, PhD thesis, Innsbruck 1965) over Q, resp.
  fraction-free over Q(parameters), under a fixed work budget (tens of microseconds); past the budget the methods
  above take over.
- **One parameter:** evaluation and interpolation — the trace is learned at a random value of the parameter and
  replayed at many values and primes; univariate rational reconstruction per coefficient (FireFly/FiniteFlow style:
  J. Klappert and F. Lange, *Reconstructing rational functions with FireFly*, Comput. Phys. Commun. 247 (2020);
  T. Peraro, *FiniteFlow*, JHEP 07 (2019) 031), then CRT and rational reconstruction over Q and an independent check.
  Two or three parameters: the same, recursively (the coefficients of the numerator and of the monic denominator in
  the first parameter reconstructed as rational functions of the next). More parameters use the generic Buchberger
  engine over Q(i)(parameters) (`engine="f4"` runs F4 on the block order generators ≫ parameters, which can be
  much larger).
- " + FLINT + " for the arithmetic modulo p, the primes and the rational reconstruction.

## Related functions

[`solve`](solve.md) · [`quotient_ring`](quotient_ring.md) · [`factor`](factor.md) · [`solve_linear`](solve_linear.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
