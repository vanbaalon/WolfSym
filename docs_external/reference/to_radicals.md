# to_radicals

> `to_radicals(expr, budget=4000, unity="power")`  
> replace each root object by an exact expression in radicals when one is found.

*Module:* `wolfsymb.toradicals`

## Details

- Degree 1 and 2 give rationals and square roots; roots of unity and binomials `x^n - a` give `(-1)^(j/n)` times a real root; degrees 3 and 4 give Cardano and Ferrari radicals, with real cube roots when the cubic has one real root and square roots only for abelian quartics. Polynomials of the form g(x^k) and palindromic polynomials reduce to smaller degrees, and elements of cyclotomic fields (`2 cos(2 pi/p)` for every prime p, which Mathematica 15 keeps as `Root`) are written through roots of unity.
- Quintics with a solvable Galois group (C5, D5, F20) are solved by Lagrange resolvents along the cyclic order fixed by Dummit's resolvent sextic; Mathematica 15 leaves them as `Root`. Unsolvable quintics (S5, A5) and higher degrees without structure stay `root` objects.
- Solvable polynomials of degree 6 to 10 with a block system of blocks of size <= 4 (every solvable sextic and every solvable octic except AGL(1, 8) and AGammaL(1, 8)) are solved through the subfield of a block: beta (degree <= 5) in radicals, then the root as a root of a polynomial of degree <= 4 over Q(beta). Mathematica 15 solves 4 of the 29 such corpus rows (only the ones of the form g(x^2)); WolfSymb solves all 29 (tests/differential/toradicals).
- A square root of an exactly negative number is written `I sqrt(-A)`, so every result can be evaluated in ball arithmetic. `Root` objects nested in larger expressions are replaced one by one.

## Examples

### Basic examples

```python
to_radicals(root(x**3 - 2, 1))
```
```text
= 2^(1/3)
```

```python
to_radicals(root(x**3 + x + 1, 1))
```
```text
= (sqrt(93) / 18 - 1/2)^(1/3) - (sqrt(93) / 18 + 1/2)^(1/3)
```

```python
to_radicals(root(x**4 - 10*x**2 + 1, 2))
```
```text
= sqrt(2) - sqrt(3)
```

```ws
toRadicals(root(x^3 - 3*x + 1, 1))
```
```text
(1/2 * I * sqrt(3) - 1/2)^(4/3) + (-1/2 * I * sqrt(3) - 1/2) / (1/2 * I * sqrt(3) - 1/2)^(1/3)
```

### Options

budget bounds the distinct subexpressions: too small, the root stays


```python
c19 = x**9 + x**8 - 8*x**7 - 7*x**6 + 21*x**5 + 15*x**4 - 20*x**3 - 10*x**2 + 5*x + 1
to_radicals(root(c19, 9), budget=30, unity="radicals")
```
```text
= root(x^9 + x^8 - 8*x^7 - 7*x^6 + 21*x^5 + 15*x^4 - 20*x^3 - 10*x^2 + 5*x + 1, 9)
```

```ws
toRadicals(root(x^5 + 15*x + 12, 1), budget -> 100)
```
```text
((1800 * sqrt(10) + 5625)^(1/5) - (1875 - 525 * sqrt(10))^(1/5) - (525 * sqrt(10) + 1875)^(1/5) - (1800 * sqrt(10) - 5625)^(1/5)) / 5
```

### Solvable quintics

```python
to_radicals(root(x**5 + 15*x + 12, 1))
```
```text
= ((1800 * sqrt(10) + 5625)^(1/5) - (1875 - 525 * sqrt(10))^(1/5) - (525 * sqrt(10) + 1875)^(1/5) - (1800 * sqrt(10) - 5625)^(1/5)) / 5
```

```python
to_radicals(root(x**5 - 5*x + 12, 1))
```
```text
= ((1250 * sqrt(5) + 375 * sqrt(125 - 55 * sqrt(5)) - 3125)^(1/5) - (375 * sqrt(125 - 55 * sqrt(5)) - 1250 * sqrt(5) + 3125)^(1/5) - (1250 * sqrt(5) - 375 * sqrt(55 * sqrt(5) + 125) + 3125)^(1/5) - (1250 * sqrt(5) + 375 * sqrt(55 * sqrt(5) + 125) + 3125)^(1/5)) / 5
```

```ws
toRadicals(root(x^5 - 2, 3))
```
```text
(-1)^(4/5) * 2^(1/5)
```

### Roots of unity and cyclotomic numbers

```python
to_radicals(root(x**4 + x**3 + x**2 + x + 1, 2))
```
```text
= (-1)^(4/5)
```

```python
to_radicals(root(x**4 + x**3 + x**2 + x + 1, 2), unity="radicals")
```
```text
= (1/4 * I * sqrt(5) - 1/4 * I) * sqrt(sqrt(5) / 2 + 5/2) - sqrt(5) / 4 - 1/4
```

2 cos(2 pi/23), the largest root of its minimal polynomial of degree 11


```python
c23 = x**11 + x**10 - 10*x**9 - 9*x**8 + 36*x**7 + 28*x**6 - 56*x**5 - 35*x**4 + 35*x**3 + 15*x**2 - 6*x - 1
to_radicals(root(c23, 11))
```
```text
= (-1)^(2/23) + 1 / (-1)^(2/23)
```

```python
e = to_radicals(root(c23, 11), unity="radicals")
leaf_count(e), dag_size(e)
```
```text
= (11682, 1001)
```

```ws
toRadicals(root(x^6 + x^5 + x^4 + x^3 + x^2 + x + 1, 6), unity -> "radicals")
```
```text
(sqrt(7) * (3 * sqrt(3) - I) / 2 + 7)^(2/3) * (sqrt(7) * (3 * sqrt(3) + I) / 42 - 1/3) + 1/6 * I * sqrt(7) + (sqrt(7) * (3 * sqrt(3) - I) / 2 + 7)^(1/3) / 3 - 1/6
```

### Solvable sextics and octics

beta + sqrt(beta) with beta^3 = beta + 1: Galois group S4 (6T7), no functional decomposition


```python
to_radicals(root(x**6 - 2*x**4 - 6*x**3 - 9*x**2 - 4*x + 1, 1))
```
```text
= ((4 - 4 * sqrt(69) / 9)^(1/3) - sqrt(2 * (4 - 4 * sqrt(69) / 9)^(1/3) + 2 * (4 * sqrt(69) / 9 + 4)^(1/3)) + (4 * sqrt(69) / 9 + 4)^(1/3)) / 2
```

a cubic over Q(sqrt(2)): S3 wr C2


```python
to_radicals(root(x**6 - 2*x**3 - 2*x**2 + 1, 1))
```
```text
= (sqrt(2 * sqrt(2) / 27 + 1/4) + 1/2)^(1/3) - sqrt(2) / (3 * (sqrt(2 * sqrt(2) / 27 + 1/4) + 1/2)^(1/3))
```

sqrt(2) + sqrt(3) + sqrt(5): the subfield tower is shorter than the decomposition g(x^2)


```python
to_radicals(root(x**8 - 40*x**6 + 352*x**4 - 960*x**2 + 576, 1))
```
```text
= -sqrt(2) - sqrt(3) - sqrt(5)
```

```python
e = to_radicals(root(x**8 - 2*x**5 - 11*x**4 - 22*x**3 - 20*x**2 - 6*x + 1, 1))
leaf_count(e), dag_size(e)
```
```text
= (264, 37)
```

```ws
toRadicals(root(x^6 - 2*x^3 - 2*x^2 + 1, 1))
```
```text
(sqrt(2 * sqrt(2) / 27 + 1/4) + 1/2)^(1/3) - sqrt(2) / (3 * (sqrt(2 * sqrt(2) / 27 + 1/4) + 1/2)^(1/3))
```

### Not solvable in radicals

```python
to_radicals(root(x**5 - x + 1, 1))
```
```text
= root(x^5 - x + 1, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `budget` | int | `4000` | the largest result accepted, counted as distinct subexpressions (dag_size; the tree that leaf_count measures can be much larger for nested cyclotomic radicals) |
| `unity` | str | `'power'` | "power" (default) writes roots of unity and cyclotomic numbers as powers (-1)^(a/b), as Mathematica does; "radicals" writes them in nested radicals of rational numbers (Gauss periods, Gauss and Jacobi sums) |

## Returns

expression; root objects without a verified radical form (or with more than budget distinct subexpressions) are left unchanged

## Errors

- `E_UNSUPPORTED_DOMAIN`: unity other than "power" or "radicals"

## Algorithms and credits

- Cubic and quartic roots: Cardano and Ferrari (G. Cardano, *Ars Magna*, 1545), in the real-radical form for one
  real root and the complex form otherwise (casus irreducibilis), as Mathematica prints them; for quartics a rational
  root of the resolvent cubic is used when there is one (square roots only). Every candidate is compared with the
  indexed `root` by exact FLINT `qqbar` equality (F. Johansson, *Calcium: computing in exact real and complex
  fields*, ISSAC 2021).
- Roots of unity and cyclotomic fields: Lagrange resolvents (J.-L. Lagrange, *Réflexions sur la résolution
  algébrique des équations*, 1771) and Gauss periods (C. F. Gauss, *Disquisitiones Arithmeticae*, 1801, section VII);
  Gauss and Jacobi sums, tau(chi)^n = chi(-1) p J(chi, chi) ... J(chi, chi^(n-2)) (C. G. J. Jacobi, 1837;
  B. C. Berndt, R. J. Evans, K. S. Williams, *Gauss and Jacobi Sums*, Wiley 1998; K. Ireland, M. Rosen, *A Classical
  Introduction to Modern Number Theory*, ch. 8); the radical tower for roots of unity (H. Weber, *Lehrbuch der
  Algebra*, 1895; the Jacobi-sum formulation as in Weber's improved Gauss algorithm, Maple Application 7067, 2008,
  reimplemented from the mathematics). Elements of Q(zeta_n) (Kronecker-Weber) are found by integer-relation search
  (H. R. P. Ferguson, D. H. Bailey, *A polynomial time, numerically stable integer relation algorithm*, 1992; PSLQ via
  mpmath) and verified exactly.
- Solvable quintics: D. S. Dummit, *Solving solvable quintics*, Math. Comp. 57 (1991) 387-401 (the F20 resolvent
  sextic and the Lagrange-resolvent structure; the quantities are computed and certified here instead of using the
  closed forms); Galois groups by relative resolvents (R. P. Stauduhar, *The determination of Galois groups*,
  Math. Comp. 27 (1973); L. Soicher, J. McKay, J. Number Theory 20 (1985)); the exact certificate uses a primitive
  element (R. Loos, *Computing in algebraic extensions*, 1983). Reimplemented from the papers; no GPL code.
- Solvable imprimitive polynomials of degree 6 to 10 (sextics, octics, nonics, ...): the subfield tower of a block
  system of the Galois group (Galois correspondence; block systems by M. D. Atkinson, *An algorithm for finding the
  blocks of a permutation group*, Math. Comp. 29 (1975)), the relative polynomial of a block written over the
  subfield by interpolation over the conjugate blocks and checked by exact division in Q[t]/(m_beta), and the
  quadratic, Cardano or Ferrari formula over the subfield (Lagrange resolvents of the block action); Galois groups
  and the root labelling from `galois_group` (Stauduhar; C. Fieker, J. Klüners, LMS J. Comput. Math. 17 (2014)).

## Related functions

[`root`](root.md) · [`roots`](roots.md) · [`root_reduce`](root_reduce.md) · [`denest_radicals`](denest_radicals.md) · [`galois_group`](galois_group.md) · [`zeta_expr`](zeta_expr.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
