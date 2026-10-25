# algebra

> `algebra(generators, relations)`  
> a noncommutative algebra given by generators and relations; elements multiply with `*`.
>
> `algebra(generators, relations, ore={...}, coefficients=R, characteristic=p)`  
> adds Ore generators acting on coefficients, coefficients in a quotient ring, or works over 𝔽_p.
>
> `algebra(generators, relations, complete=True, max_degree=6, label_range=3, max_new_rules=50)`  
> runs a bounded Knuth–Bendix completion.
>
> `Algebra(generators, relations=(), ...)`  
> the class of the result (same arguments); the built-in families also return an `Algebra`.

*Module:* `wolfsymb`

## Details

- This page also documents the class `Algebra` (a separate page would collide with this one on case-insensitive file systems).
- `generators` lists names in order; earlier generators come first in normal-ordered words. An indexed family is written `"L(m)"` (one integer label) or `"J(a, m)"` (two); family members are ordered by labels ascending.
- Exchange relations: `"comm(X, Y) = R"`, `"anticomm(X, Y) = R"` and `"X*Y = q*Y*X + R"`, also with pattern labels, `"comm(L(m), L(n)) = (m - n)*L(m + n) + c/12*(m^3 - m)*delta(m + n)"`, where `delta(k)` is 1 for k = 0 and 0 otherwise. An out-of-order pair X > Y rewrites to q·Y X + R; an equal pair with q ≠ 1 rewrites to R/(1 − q), so `anticomm(g, g) = 2` gives g g → 1.
- Any other `"lhs = rhs"` or `"expr"` (= 0) on concrete generators becomes a word rule, oriented by its leading word (degree-lexicographic) and made monic.
- In relation text `*` is the ordered product. With `dialect="mathematica"` (or the Mathematica syntax active) write `a**b` and `==`.
- `ore={"S": ("u", I)}` makes S a shift, S·f(u) = f(u + I)·S; `ore={"D": ("x", "derivation")}` gives D·f(x) = f(x)·D + f′(x). Ore generators need characteristic 0.
- `coefficients=R` reduces coefficients in the quotient ring R (for example Zhukovsky variables as coefficients of shift operators). A generator whose relations involve the Ore variable is an algebraic function of it: an Ore operator cannot move past it (UnsupportedDomainError), while coefficients that reduce to expressions without such generators (y + 1/y = u/g) shift normally.
- Coefficients sit on the left: exact numbers in ℚ(i) (or 𝔽_p) or canonical rational functions of parameters (normalised with `together`).
- `complete=True` stores the completion report in `A.completion`.
- The result `A`: unlabelled generators are attributes (`A.x`) and a family is a function of its labels (`A.L(-2)`); `A.gens` lists the unlabelled generators and `A.families` all of them as (name, number of labels). Calling the algebra converts: `A("x*y")` parses text, `A(expr)` reads a sum of `coefficient * ncmul(...)`, `A(2)` is a scalar; `A.one()`, `A.zero()`. Other members: `gen`, `parse`, `check_confluence`, `rules`, `characteristic`, `completion`.
- Elements of different algebras cannot be combined, even when the algebras are built identically.
- Mathematica: products are `NonCommutativeMultiply` (`a ** b`); algebras with relations are `NonCommutativeAlgebra` with `NonCommutativeGroebnerBasis`, or the NCAlgebra package (J. W. Helton, M. C. de Oliveira et al., [github.com/NCAlgebra/NC](https://github.com/NCAlgebra/NC)).

## Definition

An algebra with generators $X_1,\ldots,X_n$ (and indexed families $L_m$) over
$K = \mathbb{Q}(i)(\text{parameters})$ or $\mathbb{F}_p$ is the free algebra modulo the two-sided ideal of
the relations. Elements are finite sums $\sum_w c_w\,w$ of words with coefficients on the left. Each
relation is oriented as a rewrite rule $w \to r$ with $r$ smaller than $w$ in the degree-lexicographic
word order (generators ordered by declaration, then by labels), and the normal form is the irreducible
representative. Ore generators $X$ act on coefficients by $X\,c = \sigma(c)\,X + \delta(c)$ with
$\sigma$ a shift $v \mapsto v + h$ or the identity and $\delta$ zero or $d/dv$.

## Examples

### Basic examples

```python
A = algebra(['x', 'y'], ['comm(y, x) = x'])
A.y * A.x
```
```text
= x**y + x
```

```python
A.y**2 * A.x
```
```text
= x**y^2 + 2*x**y + x
```

An indexed family with a pattern relation (affine u(1) currents):


```python
KM = algebra(['J(a, m)'], ['comm(J(a, m), J(b, n)) = k*m*delta(a - b)*delta(m + n)'])
KM.J(1, 1) * KM.J(1, -1)
```
```text
= J(1, -1)**J(1, 1) + k
```

### Scope

Word rules on concrete generators:


```python
B = algebra(['a', 'b'], ['a*a = b', 'b*a = a*b'])
B.a**3
```
```text
= a**b
```

A relation written as an expression equal to zero:


```python
(lambda A: A.y * A.x)(algebra(['x', 'y'], ['x*y - y*x - 1']))
```
```text
= x**y - 1
```

The algebra object:


```python
KM.families, B.gens, B('a*b*a')
```
```text
= ((('J', 2),), (a, b), b^2)
```

### Options

Ore generators: a shift and a derivation


```python
O = algebra(['D', 'S'], ore={'D': ('x', 'derivation'), 'S': ('u', 1)})
O.D * x * u
```
```text
= u * x*D + u
```

```python
O.S * x * u
```
```text
= (u * x + x)*S
```

Coefficients in a quotient ring (Zhukovsky variable):


```python
Z = quotient_ring([symbol('y')], [g*symbol('y')**2 - u*symbol('y') + g])
A = algebra(['S'], ore={'S': (u, I)}, coefficients=Z)
A.S * (symbol('y') + 1/symbol('y'))
```
```text
= ((u + I) / g)*S
```

Characteristic 3: the binomial coefficients vanish


```python
W3 = algebra(['ad', 'a'], ['comm(a, ad) = 1'], characteristic=3)
W3.a**3 * W3.ad**3
```
```text
= ad^3**a^3
```

Mathematica dialect:


```python
M = algebra(['x', 'y'], ['y**x == x**y + 1'], dialect='mathematica')
M.y * M.x
```
```text
= x**y + 1
```

Bounded Knuth-Bendix completion adds the missing rules:


```python
C = algebra(['x', 'y'], ['x*y = y', 'y*x = x'], complete=True)
C.completion['added']
```
```text
= [([x, x], x), ([y, y], y)]
```

### Possible issues

```python
# raises: two separately built algebras are different
weyl_algebra().a * weyl_algebra().ad
```
```text
! UnsupportedDomainError: elements of different algebras
```

```python
# raises: y depends on u through its relation, so S cannot move past it
A.S * symbol('y')
```
```text
! UnsupportedDomainError: algebra: the Ore operator in 'u' does not act on the coefficient-ring generator 'y', whose relations depend on 'u'; keep it to the left of the operator or write the coefficient without it
```

```python
# raises: Ore generators need characteristic 0
algebra(['D'], ore={'D': ('x', 'derivation')}, characteristic=5)
```
```text
! UnsupportedDomainError: algebra: Ore generators need characteristic 0
```

```python
# raises: in the Mathematica dialect = is assignment; use ==
algebra(['x', 'y'], ['y**x = x**y + 1'], dialect='mathematica')
```
```text
! ParseError: Mathematica input: unsupported character '=' at offset 4
```

### Scripts

```ws
osc := algebra({a, ad}, {comm(a, ad) = 1})
osc
```
```text
Algebra(a, ad)
```

## Algorithms and credits

- Word rules are matched with an Aho–Corasick automaton: A. V. Aho, M. J. Corasick, *Efficient string
  matching: an aid to bibliographic search*, Comm. ACM 18 (1975) 333–340,
  [doi:10.1145/360825.360855](https://doi.org/10.1145/360825.360855).
- Uniqueness of normal forms when every critical overlap resolves (the criterion `check_confluence`
  tests): G. M. Bergman, *The diamond lemma for ring theory*, Adv. Math. 29 (1978) 178–218,
  [doi:10.1016/0001-8708(78)90010-5](https://doi.org/10.1016/0001-8708(78)90010-5).
- Completion (`complete=True`): D. E. Knuth, P. B. Bendix, *Simple word problems in universal
  algebras*, in J. Leech (ed.), Computational Problems in Abstract Algebra, Pergamon (1970) 263–297.
  WolfSymb's completion is bounded by a word degree and a number of new rules.
- Ore extensions (shift and derivation generators): O. Ore, *Theory of non-commutative polynomials*,
  Ann. Math. 34 (1933) 480–508, [doi:10.2307/1968173](https://doi.org/10.2307/1968173).

## Related functions

[`NCElement`](NCElement.md) · [`Algebra.gen`](Algebra.gen.md) · [`Algebra.check_confluence`](Algebra.check_confluence.md) · [`commutator`](commutator.md) · [`weyl_algebra`](weyl_algebra.md) · [`shift_algebra`](shift_algebra.md) · [`quotient_ring`](quotient_ring.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
