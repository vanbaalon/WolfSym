# solve

> `solve(equations, unknowns)`  
> the solutions of a zero-dimensional polynomial system with rational coefficients, as a `Solutions` object.
>
> `solve(equations, unknowns, assumptions=conditions, report=True)`  
> filtered exact candidates and retained domain conditions; see AssumedSolutions.
>
> `solve(equations, unknowns)`  
> with parameters (symbols that are not unknowns) or infinitely many solutions: the generic solutions as `ParametricSolutions`.

*Module:* `wolfsymb`

## Details

- Mathematica: `Solve[eqs, vars]` (exact, `Root` objects) and `NSolve[eqs, vars]` (numerical).
- Equations are expressions equal to zero, `(lhs, rhs)` pairs, or strings with `==`.
- The result holds a rational univariate representation: t a linear form of the unknowns, m(t) = 0 squarefree, each unknown = g(t)/m'(t). `len` is the number of distinct solutions, `dimension` the number with multiplicity.
- `exact()`: rationals, square roots (quadratic factors of m), otherwise `AlgebraicNumber`; `numeric(digits)` and `real(digits)`: certified balls.
- Gaussian coefficients work as well (both embeddings of i modulo primes p ≡ 1 mod 4); their `real()` solutions are real to the requested accuracy and marked `certified=False`.
- Parameters and positive dimension: the independent unknowns (`ideal_dimension` at random parameter values) join the parameters, and the solutions over Q(parameters) come from a lex basis with a separating element T (an unknown, in the given order, or a linear form) in shape position: each unknown = −r(T)/c, T a root of an irreducible factor of m(T) over Q[parameters]. Factors of degree 1 and 2 give rational functions and square roots, higher degrees `AlgebraicFunction`. The solutions are generic, with sufficient `conditions`, `cases()` for the special parameter values and `multiplicities()` (see `ParametricSolutions`).

## Examples

### Basic examples

```python
solve([x*x], [x], assumptions='x>=0', report=True)['value'].exact()
```
```text
= [{x: 0}]
```

```python
S = solve([x**2 + y**2 - 5, x*y - 2], [x, y])
len(S), S.exact()
```
```text
= (4, [{x: 1, y: 2}, {x: -1, y: -2}, {x: 2, y: 1}, {x: -2, y: -1}])
```

```python
solve([x**2 - 2*x - 1, y - x + 1], [x, y]).exact()
```
```text
= [{x: 1 - sqrt(2), y: -sqrt(2)}, {x: sqrt(2) + 1, y: sqrt(2)}]
```

### Scope

Multiple solutions: dimension counts multiplicities:


```python
S = solve([x**2 + y + z - 1, x + y**2 + z - 1, x + y + z**2 - 1], [x, y, z])
len(S), S.dimension, S.multiplicities()
```
```text
= (5, 8, [2, 2, 2, 1, 1])
```

Complex solutions only:


```python
S = solve([x**2 + 1, y - x], [x, y])
S.exact(), S.real()
```
```text
= ([{x: -I, y: -I}, {x: I, y: I}], [])
```

Strings and pairs:


```python
len(solve(['x^2 == 2', (y, x + 1)], ['x', 'y']))
```
```text
= 2
```

Gaussian coefficients (a Bethe-type equation):


```python
solve([(t + I/2)**3 - (t - I/2)**3], [t]).exact()
```
```text
= [{t: -sqrt(3) / 6}, {t: sqrt(3) / 6}]
```

### Applications

Katsura-6: 64 solutions, 32 real:


```python
u = symbols('u0 u1 u2 u3 u4 u5 u6')
eqs = [u[0]**2 + 2*sum(v**2 for v in u[1:]) - u[0]] + [sum(u[abs(l)]*u[abs(m - l)] for l in range(-6, 7) if abs(m - l) <= 6) - u[m] for m in range(1, 6)] + [u[0] + 2*sum(u[1:]) - 1]
S = solve(eqs, list(u))
len(S), len(S.real())
```
```text
= (64, 32)
```

### Generalizations & extensions

Parameters:


```python
solve([x**2 + y**2 - a, x - y - b], [x, y]).exact()
```
```text
= [{x: b / 2 - sqrt(2 * a - b^2) / 2, y: -b / 2 - sqrt(2 * a - b^2) / 2}, {x: b / 2 + sqrt(2 * a - b^2) / 2, y: sqrt(2 * a - b^2) / 2 - b / 2}]
```

Infinitely many solutions: x is free:


```python
solve([x*y - 1], [x, y]).exact()
```
```text
= [{x: x, y: 1 / x}]
```

```python
S = solve([x**3 - a*x + b, y - x**2], [x, y])
S, S[0][y]
```
```text
= (ParametricSolutions(3 generic, parameters a, b), AlgebraicFunction(theta^2, theta = root 0 of theta^3 - a * theta + b))
```

### Scripts

```ws
solve(x^2 - 3 x + 2, x)
```
```text
{{x -> 2}, {x -> 1}}
```

## Algorithms and credits

- **Rational univariate representation:** F. Rouillier, *Solving zero-dimensional systems through the rational
  univariate representation*, AAECC 9 (1999),
  [doi:10.1007/s002000050114](https://doi.org/10.1007/s002000050114). Coordinates as g(t)/m'(t).
- **Computation modulo primes**, as in msolve (J. Berthomieu, C. Eder and M. Safey El Din, *msolve: a library for
  solving polynomial systems*, ISSAC 2021, [arXiv:2104.03572](https://arxiv.org/abs/2104.03572)): the
  multiplication matrix of the last variable on the standard monomials of the grevlex basis (normal forms by
  F4 matrices), a random projection of the sequence tᵏ (transposed iteration), the minimal polynomial by
  Berlekamp–Massey and the coordinates from the numerators of the generating series (J.-C. Faugère and C. Mou,
  *Sparse FGLM algorithms*, J. Symbolic Comput. 80 (2017); A. Bostan, B. Salvy and É. Schost, *Fast algorithms
  for zero-dimensional polynomial systems using duality*, AAECC 14 (2003)). If the last variable does not
  generate the quotient algebra, a random linear form is adjoined as a new last variable.
- **Exact and numerical solutions:** factorisation over Q with FLINT `fmpz_poly_factor`; certified complex roots
  with `arb_fmpz_poly_complex_roots` and ball evaluation of the coordinates. " + FLINT + "

## Related functions

[`Solutions`](Solutions.md) · [`ParametricSolutions`](ParametricSolutions.md) · [`AlgebraicNumber`](AlgebraicNumber.md) · [`groebner_basis`](groebner_basis.md) · [`solve_linear`](solve_linear.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
