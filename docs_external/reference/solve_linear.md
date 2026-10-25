# solve_linear

> `solve_linear(equations, unknowns)`  
> the exact solution of a linear system with coefficients in Q(i)(parameters).
>
> `solve_linear(equations, unknowns, method=m)`  
> chooses the algorithm: `"auto"`, `"modular"`, `"dixon"`, `"interpolation"` or `"elimination"`.
>
> `solve_linear(equations, unknowns, modulus=p)`  
> solves over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `Solve[eqs, vars]` for linear systems, `LinearSolve`, `RowReduce`; `Solve[..., Modulus -> p]`.
- Equations are expressions equal to zero, `(lhs, rhs)` tuples, or strings (parsed). Coefficients may contain parameters, I and atoms (`sin(a)`, `sqrt(2)`); a nonlinear term in the unknowns raises `UnsupportedDomainError`.
- Returns a `LinearSolution`: a dict `{unknown: value}` for the pivot unknowns, whose values may contain the free unknowns, with attributes `free` (undetermined unknowns), `rank`, `consistent` and `method`. An inconsistent system gives an empty mapping with `consistent == False`.
- `"auto"`: square numeric real systems with n ≥ 30 use p-adic (Dixon) lifting (dense or sparse); other numeric systems the modular method; one parameter and more than 8 equations interpolation; otherwise elimination.
- `modulus=p`: numeric coefficients only (parameters raise), values in 0 … p−1.
- Every solution is checked exactly before it is returned.
- Sums of number × unknown terms are read directly without polynomial conversion; build large equations with `add`.

## Examples

### Basic examples

```python
solve_linear([x + y - 3, x - y - 1], [x, y])
```
```text
= LinearSolution({x: 2, y: 1}, free=[])
```

```python
solve_linear([a*x + y - 1, x - a*y], [x, y])
```
```text
= LinearSolution({x: a / (a^2 + 1), y: 1 / (a^2 + 1)}, free=[])
```

### Scope

Underdetermined: values in terms of the free unknowns:


```python
s = solve_linear([x + y + 1], [x, y])
s, s.free, s.rank
```
```text
= (LinearSolution({x: -y - 1}, free=[y]), [y], 1)
```

Inconsistent:


```python
s = solve_linear([x + y - 3, x + y - 4], [x, y])
s.consistent, dict(s)
```
```text
= (False, {})
```

Gaussian coefficients and (lhs, rhs) pairs:


```python
solve_linear([(x + I*y, 1), (x - I*y, 2)], [x, y])
```
```text
= LinearSolution({x: 3/2, y: 1/2 * I}, free=[])
```

Atoms in coefficients, strings as equations:


```python
solve_linear([sin(a)*x - 1], [x])
```
```text
= LinearSolution({x: 1 / sin(a)}, free=[])
```

```python
solve_linear(['x + 2*y - 1', '3*x + 4*y'], [x, y])
```
```text
= LinearSolution({x: -2, y: 3/2}, free=[])
```

### Options

```python
solve_linear([x + t*y - 1, t*x + y], [x, y], method='interpolation')
```
```text
= LinearSolution({x: -1 / (t^2 - 1), y: t / (t^2 - 1)}, free=[])
```

```python
solve_linear([x + y/2 - 3, x - y - 1], [x, y], modulus=7)
```
```text
= LinearSolution({x: 0, y: 6}, free=[])
```

```python
xs = symbols(' '.join(f'u{i}' for i in range(30)))
eqs = [add(*[((7*i + 3*j) % 11 - 5)*xs[j] for j in range(30)]) + xs[i] - (i + 1) for i in range(30)]
s = solve_linear(eqs, xs)
s.method, s.rank, s[xs[0]]
```
```text
= ('dixon', 30, 64367948261911/23435457513553)
```

### Applications

One parameter, 10 equations: modular evaluation and rational interpolation:


```python
ys = symbols(' '.join(f'y{i}' for i in range(10)))
s = solve_linear([(t + i)*ys[i] - ys[(i + 1) % 10] - 1 for i in range(10)], ys)
s.method, denominator(s[ys[0]])
```
```text
= ('interpolation', t^10 + 45 * t^9 + 870 * t^8 + 9450 * t^7 + 63273 * t^6 + 269325 * t^5 + 723680 * t^4 + 1172700 * t^3 + 1026576 * t^2 + 362880 * t - 1)
```

### Properties and relations

Substituting back gives zero:


```python
eqs = [a*x + b*y - 1, x - y + a]
s = solve_linear(eqs, [x, y])
[together(substitute(e, s)) for e in eqs]
```
```text
= [0, 0]
```

### Possible issues

```python
# raises: modular needs numeric coefficients
solve_linear([x + t*y - 1, t*x + y], [x, y], method='modular')
```
```text
! UnsupportedDomainError: solve_linear: modular method needs numeric coefficients
```

```python
# raises: not linear in the unknowns
solve_linear([x*y - 1], [x, y])
```
```text
! UnsupportedDomainError: solve_linear: the equations are not linear in the unknowns
```

```python
# raises: parameters are not supported modulo p
solve_linear([x + a*y - 3, x - y - 1], [x, y], modulus=7)
```
```text
! UnsupportedDomainError: solve_linear: parameters are not supported modulo p
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `method` | str | `'auto'` | ``method``: ``"auto"``, ``"modular"`` (numeric coefficients: elimination modulo primes, CRT and rational reconstruction), ``"interpolation"`` (one parameter: modular evaluation and rational interpolation) or ``"elimination"`` (exact Gauss-Jordan elimination with canonical rational entries), ``"dixon"`` (p-adic lifting, square numeric systems). |
| `modulus` | int \| None | `None` | ``modulus=p`` solves over F_p. |

## Algorithms and credits

- **Dense square real systems** (numeric, n ≥ 30, at least 20% filled): FLINT's p-adic solver
  `fmpq_mat_solve_fmpz_mat_dixon`. J. D. Dixon, *Exact solution of linear equations using p-adic
  expansions*, Numer. Math. 40 (1982), [doi:10.1007/BF01459082](https://doi.org/10.1007/BF01459082).
- **Sparse square real systems:** WolfSymb's sparse LU modulo a prime (multipliers recorded in elimination
  order) with Dixon's p-adic lifting x = Σ pᵏ xₖ, run until pᵏ exceeds a Hadamard-type bound, then
  rational reconstruction with a common denominator.
- **Other numeric systems** (rectangular, singular, Gaussian): sparse Gauss–Jordan elimination modulo
  primes p ≡ 1 (mod 4) below 2⁶²; when i occurs both embeddings i → ±√−1 are used and the Gaussian parts
  recovered. Pivot sets must agree across primes (a larger rank wins, unlucky primes are discarded);
  values are combined by CRT and rational reconstruction. An inconsistency verdict needs two primes of
  maximal rank that agree.
- **One parameter** (more than 8 equations): evaluation of the parameter at points modulo primes,
  univariate rational function reconstruction (Lagrange interpolation with FLINT's
  `nmod_poly_interpolate_nmod_vec`, then the extended Euclidean algorithm on the interpolation polynomial
  and ∏(t − tⱼ), stopped at half degree), then CRT and rational number reconstruction of the
  coefficients. See J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed. (2013),
  chapter 5 (rational function reconstruction).
- **Several parameters:** Gauss–Jordan elimination over Q(i)(parameters) with every entry kept in the
  canonical rational form (gcd-reduced, see `together`); the pivot is the shortest remaining row
  (Markowitz-like).

- Rational number reconstruction: P. S. Wang, *A p-adic algorithm for univariate partial fractions*,
  SYMSAC 1981, [doi:10.1145/800206.806398](https://doi.org/10.1145/800206.806398); P. S. Wang,
  M. J. T. Guy, J. H. Davenport, *P-adic reconstruction of rational numbers*, ACM SIGSAM Bull. 16
  (1982), [doi:10.1145/1089292.1089293](https://doi.org/10.1145/1089292.1089293). FLINT's
  `fmpq_reconstruct_fmpz` uses the symmetric bounds |n|, d ≤ √(m/2).

- **Certification:** every solution is checked exactly before it is returned (integer dot products for real
  numeric systems, exact rational-function arithmetic otherwise).
- Mathematica analogues: `Solve`, `LinearSolve`, `RowReduce`; `Solve[..., Modulus -> p]`.

## Related functions

[`together`](together.md) · [`substitute`](substitute.md) · [`add`](add.md) · [`evaluate_mod`](evaluate_mod.md) · [`quotient_ring`](quotient_ring.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
