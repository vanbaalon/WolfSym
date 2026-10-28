# zeta_expr

> `zeta_expr(n)`  
> exp(2 pi i/n) in nested radicals of rational numbers.

*Module:* `wolfsymb.toradicals`

## Details

- Built prime by prime with Lagrange resolvents of Gauss periods (Kummer steps of degree 2 and 3) and Gauss sums (degree 5 and up); zeta_p for p <= 31 takes under a second. `zeta_power_expr(n, j)` gives exp(2 pi i j/n) and `cyclotomic_element_expr(n, {k: c}, unity)` any element sum c zeta_n^k.

## Examples

### Basic examples

```python
zeta_expr(5)
```
```text
= sqrt(5) / 4 + 1/2 * I * sqrt(sqrt(5) / 2 + 5/2) - 1/4
```

```python
zeta_expr(7)
```
```text
= (sqrt(7) * (3 * sqrt(3) - I) / 2 + 7)^(2/3) * (sqrt(7) * (3 * sqrt(3) + I) / 42 - 1/3) + 1/6 * I * sqrt(7) + (sqrt(7) * (3 * sqrt(3) - I) / 2 + 7)^(1/3) / 3 - 1/6
```

```python
z = zeta_expr(17)
leaf_count(z), dag_size(z)
```
```text
= (213, 37)
```

```python
cyclotomic_element_expr(11, {1: 1, 10: 1}, "power")
```
```text
= (-1)^(2/11) + 1 / (-1)^(2/11)
```

```python
leaf_count(cyclotomic_element_expr(11, {1: 1, 10: 1}, "radicals"))
```
```text
= 356
```

## Returns

expression, or None when a prime factor of n exceeds 61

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

[`to_radicals`](to_radicals.md)

## Guides

[Algebraic numbers and root objects](guide-algebraic-numbers.md)
