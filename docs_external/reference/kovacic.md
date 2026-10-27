# kovacic

> `kovacic(a, b, x)`  
> Liouvillian solutions of y'' + a y' + b y = 0, a and b rational functions of x over Q.
>
> `kovacic(a, b, x, max_degree=150, cases=(1, 2, 3), budget=20.0)`  
> caps on the degree of the polynomial P, the cases tried and the time in seconds.

*Module:* `wolfsymb.kovacic`

## Details

- The equation is reduced to u'' = r u with r = a²/4 + a'/2 − b. Case 1 gives solutions P ∏(x − c)^α exp(∫ rational); case 2 gives sqrt(U) exp(± (K/2) ∫ dx/U) with U algebraic (a real pair cos, sin when K² < 0); case 3 reports the group (n = 4, 6, 12) and the degree of the polynomial for y'/y, the solutions themselves are algebraic functions of degree n and are not written out. Case 4 proves that no solution in terms of exponentials, integrals and algebraic functions exists (Airy, Weber, Bessel of non-half-integer order).
- Solutions may contain `integral(f, x)`, the unevaluated indefinite integral of reduction of order, when the integrator has no closed form.
- `dsolve` calls it for the second-order linear equations that its other solvers (constant coefficients, Euler, Bessel and Airy, polynomial and hypergeometric solutions) do not recognise, and uses it in place of Bessel functions of half-integer order, which are elementary.

## Examples

### Basic examples

```python
kovacic(0, -1, x).basis
```
```text
= [exp(x), exp(-x)]
```

```python
# Hermite's equation y'' - 2 x y' + 4 y = 0: the polynomial and a second solution with an integral
kovacic(-2*x, 4, x).basis
```
```text
= [x^2 - 1/2, (x^2 - 1/2) * (sqrt(pi) * erfi(x) - 2 * x * exp(x^2) / (2 * x^2 - 1))]
```

```python
# Bessel of order 1/2
kovacic(1/x, 1 - Fraction(1, 4)/x**2, x).basis
```
```text
= [cos(x) / sqrt(x), sin(x) / sqrt(x)]
```

### Scope

```python
# poles at ±i are handled over Q(i); the basis is real
kovacic(0, -2/(x**2 + 1), x).basis
```
```text
= [x^2 + 1, (x^2 + 1) * (atan(x) / 2 + x / (2 * (x^2 + 1)))]
```

```python
# Airy and Weber have no Liouvillian solutions (case 4)
[kovacic(0, -x, x).case, kovacic(0, -x**2, x).case]
```
```text
= [4, 4]
```

```python
# Schwarz's list: the tetrahedral equation (exponent differences 1/2, 1/3, 1/3) is case 3
r = kovacic(0, 3/(16*x**2) + 2/(9*(x - 1)**2) - 3/(16*x*(x - 1)), x)
(r.case, r.group, r.n)
```
```text
= (3, 'tetrahedral', 4)
```

### Options

```python
kovacic(0, -(1 + 2/x**2), x, cases=(1,)).basis
```
```text
= [exp(x) * (x - 1) / x, exp(-x) * (1 / x + 1)]
```

## Returns

a KovacicResult: case (1, 2, 3 or 4), basis (two expressions), group, and for case 3 the polynomial (n and omega_polynomial) satisfied by y'/y

## Errors

- `E_UNSUPPORTED_DOMAIN`: no Liouvillian solution (case 4, a proof), algebraic solutions of case 3, poles that are roots of irreducible polynomials of degree > 1 over Q (or > 2 over Q(i)), irrational exponents, or a search cut off by its caps

## Algorithms and credits

- Cases 1 (a solution exp of the integral of a rational function), 2 (a quadratic extension: dihedral group) and 3
  (finite primitive group: tetrahedral, octahedral, icosahedral), the sets of exponents E_c and the recursions for
  the polynomial P: J. J. Kovacic, *An algorithm for solving second order linear homogeneous differential equations*,
  J. Symbolic Comput. 2 (1986) 3-43, [doi:10.1016/S0747-7171(86)80010-4](https://doi.org/10.1016/S0747-7171(86)80010-4).
- The construction of the solutions of case 2 from U = exp(integral of phi) and a constant, and the bounds on the
  degree of P: F. Ulmer, J.-A. Weil, *Note on Kovacic's algorithm*, J. Symbolic Comput. 22 (1996) 179-200,
  [doi:10.1006/jsco.1996.0048](https://doi.org/10.1006/jsco.1996.0048). The case structure by the possible differential
  Galois groups: M. van Hoeij, J.-A. Weil, *An algorithm for computing invariants of differential Galois groups*,
  J. Pure Appl. Algebra 117-118 (1997) 353-379,
  [doi:10.1016/S0022-4049(97)00018-5](https://doi.org/10.1016/S0022-4049(97)00018-5). The necessary conditions on the pole
  orders and the organisation of the search follow J. A. Smith, *A discussion and implementation of Kovacic's
  algorithm for ordinary differential equations*, thesis (2015).
- Implementation: exact arithmetic over Q (over Q(i) when i is needed) with own dense polynomials; the families of
  exponents are combined by a dynamic programme over the sums d (families with equal sums are merged), only d ∈ Z≥0 up to a cap
  are tried, every linear system for P is first decided modulo p = 2^61 - 1 and only passing candidates are solved over
  Q. A cut-off search (degree cap, time budget, irrational exponents) is reported as such and never as "no solution".
- The second solution after case 1 is y1 times the integral of exp(-integral of a) / y1^2 (reduction of order), kept
  as `integral(f, x)` when the integrator does not close it. Each solution is checked by the chain rule (the integral
  is a symbol W with W' = f) with the exact zero test.

## Related functions

[`dsolve`](dsolve.md) · [`riccati`](riccati.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
