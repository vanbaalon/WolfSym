# kovacic

> `kovacic(a, b, x)`  
> Liouvillian solutions of y'' + a y' + b y = 0, a and b rational functions of x over Q (poles anywhere in the algebraic closure).
>
> `kovacic(a, b, x, max_degree=150, cases=(1, 2, 3), budget=20.0)`  
> caps on the degree of the polynomial P, the cases tried and the time in seconds.

*Module:* `wolfsymb.kovacic`

## Details

- The equation is reduced to u'' = r u with r = a²/4 + a'/2 − b. Case 1 gives solutions P ∏(x − c)^α exp(∫ rational); case 2 gives sqrt(U) exp(± (K/2) ∫ dx/U) with U algebraic (a real pair cos, sin when K² < 0); case 3 (group tetrahedral, octahedral or icosahedral: n = 4, 6, 12, the polynomial for y'/y in `omega_polynomial`) writes the solutions out as 2F1 of Klein's rational pullback z = f(x) of the standard hypergeometric equation of the group (exponent differences 1/2, 1/3 and 1/3, 1/4 or 1/5), when the poles lie in Q or Q(i): far smaller than the algebraic function of degree n (Mathematica's DSolve answers with exp(∫ Root[...])). Case 4 proves that no solution in terms of exponentials, integrals and algebraic functions exists (Airy, Weber, Bessel of non-half-integer order).
- Poles at irrational algebraic numbers (roots of x² − 2, x² + x + 1, x³ − 2, ...) are handled over their splitting field; the solutions print with sqrt(…), 2^(1/3) or root(…), conjugate poles grouped (q(x)^e, or exp of the integral of the conjugate logarithmic part, which gives real atan forms).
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
# poles at ±sqrt(2) with irrational exponents: computed over Q(sqrt(2))
kovacic(0, (2*x - 1)/(x**2 - 2)**2, x).basis
```
```text
= [(x - sqrt(2))^(sqrt(2) / 4) * (x + sqrt(2))^(-sqrt(2) / 4), -hypergeometric2F1(sqrt(2) / 2, sqrt(2) / 2 + 1, sqrt(2) / 2 + 2, (sqrt(2) * x + 2) / 4) * (1/2 - sqrt(2) * x / 4)^(sqrt(2) / 2) * (x - sqrt(2))^(-sqrt(2) / 4) * (x + sqrt(2))^(sqrt(2) / 4 + 1) * (sqrt(2) - 2)]
```

```python
# poles at the roots of x^2 + x + 1: a real atan form
kovacic(0, 2*x/(x**2 + x + 1)**2, x).basis[0]
```
```text
= exp(2 * sqrt(3) * atan(sqrt(3) * (2 * x + 1) / 3) / 3)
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

```python
# case 3 written out: the octahedral equation pulled back by 4 x (1 - x); Klein's pullback found back
q = (Fraction(3, 4)*x**4 - Fraction(3, 2)*x**3 + Fraction(223, 144)*x**2 - Fraction(115, 144)*x + Fraction(3, 16))/(x**2*(2*x - 1)**2*(x - 1)**2)
r = kovacic(0, q, x)
(r.group, r.detail)
```
```text
= ('octahedral', "octahedral Galois group: Klein pullback z = 4 * x^2 - 4 * x + 1 of Gauss's equation")
```

```python
dsolve(diff(y(x), x, 2) + q*y(x), y(x))
```
```text
= (C2 * hypergeometric2F1(13/24, 7/24, 4/3, (2 * x - 1)^2) * ((2 * x - 1)^2)^(2/3) + C1 * hypergeometric2F1(5/24, -1/24, 2/3, (2 * x - 1)^2) * ((2 * x - 1)^2)^(1/3)) * (4 * x - 4 * x^2)^(1/4) / sqrt(8 * x - 4)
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

- `E_UNSUPPORTED_DOMAIN`: no Liouvillian solution (case 4, a proof), case 3 without a rational Klein pullback, a number field of the poles of degree > 16, irrational exponents, or a search cut off by its caps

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
- Case 3 written out (W7-3): Klein's theorem, every equation with a finite primitive group is a pullback of the
  standard hypergeometric equation of its group; the pullback is computed from one semi-invariant S of degree n
  (Kovacic's case-3 polynomial) and its Hessian S^2 h, h = n(n-1)(L' + L^2 - n r) - (n-1)^2 L^2 (L = S'/S, a basis of
  Wronskian 1), as f = lam (S h)^-3 (tetrahedral), lam S^2 h^3 (octahedral), lam (S h^3)^-1 (icosahedral), with lam
  from one sample point and the identity r = -Q(f) f'^2 - {f, x}/2 checked exactly: M. van Hoeij, J.-A. Weil,
  *Solving second order linear differential equations with Klein's theorem*, ISSAC 2005,
  [doi:10.1145/1073884.1073920](https://doi.org/10.1145/1073884.1073920); F. Klein, *Vorlesungen über das Ikosaeder*
  (1884) for the invariants. The solutions are (f')^(-1/2) times Riemann's P-functions in 2F1 of the standard equation.
- Number fields (W9-4): the algorithm works over any field of constants that contains the poles and the square roots it
  takes (Kovacic 1986; Ulmer-Weil 1996 above). Poles at roots of irreducible factors of degree > 1 over Q are handled
  over their splitting field K = Q(theta) (primitive element and splitting field from `numberfield`: B. M. Trager,
  *Algebraic factoring and rational function integration*, SYMSAC 1976; R. Loos, *Computing in algebraic extensions*,
  1983), extended by sqrt of a non-square leading coefficient of [sqrt r] when needed; field degree at most 16. Over K
  each solution is verified exactly in K(x) from the returned expression (its logarithmic derivative in the Riccati
  equation).
- Implementation: exact arithmetic over Q (over Q(i) when i is needed, over a number field K for algebraic poles) with own dense polynomials; the families of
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
