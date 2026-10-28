# rsolve

> `rsolve(eqs, f(n), n, partial=False)`  
> the closed form of f(n) for a recurrence and optional initial values f(k) = v (Mathematica's RSolve).

*Module:* `wolfsymb`

## Details

- `eqs` is one equation or a list holding one recurrence and initial values. An equation is an `Equation` (script `a = b`), a pair `(lhs, rhs)` or an expression equal to zero. The unknown is given as `f(n)` or as `f` with the variable `n`; the recurrence relates f(n + k) for integer shifts k.
- Linear, constant coefficients: the characteristic polynomial is factored over Q and solved with `roots` (radicals, or `root` objects for higher irreducible factors). A root of multiplicity m contributes n^k r^n, k < m. Complex-conjugate roots with an argument that is a rational multiple of pi give rho^n cos(theta n) and rho^n sin(theta n); other complex roots stay as exponentials. A right-hand side that is a sum of polynomial * exponential * sin/cos terms in n is solved by undetermined coefficients (also at resonance); any other right-hand side by variation of constants, with the sum evaluated by `sum` closed forms. A zero characteristic root is not supported.
- Linear, polynomial coefficients: hypergeometric solutions by Petkovsek's Hyper; when they do not span the solution space the order is reduced and the sums of the lower-order solutions are evaluated in closed form (d'Alembertian solutions: derangement numbers are n! times a partial sum of exp(-1)). Rational and hypergeometric right-hand sides use Abramov's algorithm, others variation of constants. First order: f(n + 1) = a(n) f(n) + b(n) is a product and a sum, with symbolic constants allowed.
- Nonlinear: f(n + 1) = c f(n)^k (k rational, k not 0 or 1) and f(n + 1) = (a f(n) + b)/(c f(n) + d) with constant coefficients (Riccati, linearised). The power-law constant is taken positive when f(0) is not given.
- A general solution is returned only when the solutions found span the solution space. Otherwise `rsolve` raises E_UNSUPPORTED_DOMAIN naming what was found; with `partial=True` it returns a `PartialSolution` (`solutions`, `particular`, `order`, `complete = False`), never presented as the general solution. Contradictory initial values raise E_UNDEFINED. Every solution is substituted into the recurrence and compared at n = 0..29 with exact values before it is returned (a basis term n^k r^n of constant coefficients is instead proved exactly: r is a root of the characteristic polynomial and of its first k derivatives); with fewer initial values than the order the remaining constants are C1, C2, ... (names already present are skipped).

## Examples

### Basic examples

```python
rsolve([f(n + 2) - f(n + 1) - f(n), f(0), f(1) - 1], f(n), n)
```
```text
= -sqrt(5) * ((-(sqrt(5) - 1) / 2)^n - ((sqrt(5) + 1) / 2)^n) / 5
```

```python
rsolve((f(n + 2), f(n + 1) + f(n)), f(n), n)
```
```text
= C1 * (-(sqrt(5) - 1) / 2)^n + C2 * ((sqrt(5) + 1) / 2)^n
```

```python
rsolve([(f(n + 1), (n + 1) * f(n)), (f(0), 1)], f(n), n)
```
```text
= factorial(n)
```

```ws
rsolve({f(n+2) = f(n+1) + f(n), f(0) = 0, f(1) = 1}, f(n), n)
```
```text
-sqrt(5) * ((-(sqrt(5) - 1) / 2)^n - ((sqrt(5) + 1) / 2)^n) / 5
```

### Scope

```python
# Double roots give n r^n, complex roots trigonometric forms.
rsolve([(f(n + 2), 4*f(n + 1) - 4*f(n)), (f(0), 0), (f(1), 2)], f(n), n)
```
```text
= 2^n * n
```

```python
rsolve([(f(n + 2), f(n + 1) - f(n)), (f(0), 0), (f(1), 1)], f(n), n)
```
```text
= 2 * sqrt(3) * sin(pi * n / 3) / 3
```

```python
# Inhomogeneous terms 2^n, n^2 and trigonometric terms.
rsolve([(f(n + 1), 3*f(n) + 2**n), (f(0), 1)], f(n), n)
```
```text
= 2 * 3^n - 2^n
```

```python
rsolve([(f(n + 1), f(n) + n**2), (f(0), 0)], f(n), n)
```
```text
= n * (n - 1) * (2 * n - 1) / 6
```

```python
# Catalan numbers: a hypergeometric solution.
rsolve([(f(n + 1), 2*(2*n + 1)/(n + 2) * f(n)), (f(0), 1)], f(n), n)
```
```text
= 2^(2 * n) * pochhammer(1/2, n) / factorial(n + 1)
```

```python
# Derangements: d'Alembertian (n! and a sum).
rsolve([(f(n + 2), (n + 1)*(f(n + 1) + f(n))), (f(0), 1), (f(1), 0)], f(n), n)
```
```text
= factorial(n) * ((-1)^n * hypergeometric1F1(1, n + 2, -1) / factorial(n + 1) + exp(-1))
```

```python
rsolve([(f(n + 3), 2*f(n + 2) + 2*f(n + 1) - 4*f(n)), (f(0), 1), (f(1), 0), (f(2), 3)], f(n), n)
```
```text
= -(2^(n / 2) * (sqrt(2) - 1) - (-sqrt(2))^n * (sqrt(2) + 1) - 2 * 2^n) / 4
```

```python
rsolve([(f(n + 1), f(n)**2), (f(0), 3)], f(n), n)
```
```text
= 3^2^n
```

```python
rsolve([(f(n + 1) * (f(n) + 1), 2*f(n) + 1), (f(0), 1)], f(n), n)
```
```text
= ((3/2 - sqrt(5) / 2)^(n + 1) * (sqrt(5) - 1) / 2 - (3/2 - sqrt(5) / 2)^n * (sqrt(5) - 1) / 2 + (sqrt(5) / 2 + 3/2)^(n + 1) * (sqrt(5) + 1) / 2 - (sqrt(5) / 2 + 3/2)^n * (sqrt(5) + 1) / 2) / ((3/2 - sqrt(5) / 2)^n * (sqrt(5) - 1) / 2 + (sqrt(5) / 2 + 3/2)^n * (sqrt(5) + 1) / 2)
```

### Possible issues

```python
# No hypergeometric or d'Alembertian solution: a coded error, or the partial result.
rsolve((f(n + 2), n*f(n + 1) + f(n)), f(n), n, partial=True)
```
```text
= PartialSolution(order 2, 0 independent solution(s) found: [], particular=None; no hypergeometric solution found)
```

## Returns

expression in n (with constants C1, C2, ... when initial values are missing), or a PartialSolution with partial=True

## Errors

- `E_UNSUPPORTED_DOMAIN`: the recurrence is outside the supported classes, or the solutions found do not span the solution space
- `E_UNDEFINED`: the initial values contradict the recurrence
- `E_USAGE`: the arguments are not a recurrence for the given function

## Related functions

[`generating_function`](generating_function.md) · [`series_coefficient`](series_coefficient.md) · [`dsolve`](dsolve.md)

## Guides

[Recurrences and generating functions](guide-recurrences.md)
