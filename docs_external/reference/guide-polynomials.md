# Polynomials, rational functions, linear systems and code generation

Exact algebra on polynomials and rational functions with coefficients in Q(i): expansion, the canonical
rational form, factorisation and gcd over Q, over the Gaussian rationals Q(i) and modulo a prime,
partial fractions and collection, structural inspection, a typed polynomial ring, a best-first
simplification search with a pluggable strategy, fast modular evaluation, exact linear systems with
rational-function coefficients, and compiled batch evaluation (C and CUDA). Non-rational atoms
(function calls, radicals, symbolic powers) are treated as independent indeterminates throughout.

## Expansion and canonical forms

- [`expand`](expand.md) — distributes products and positive integer powers of sums (over Q(i)).
- [`together`](together.md) — the canonical rational form: one fraction, numerator and denominator coprime over Q(i).
- [`cancel`](cancel.md) — the same canonical rational form as `together(e)`.
- [`numerator`](numerator.md) — the numerator of the canonical rational form, with integer coefficients.
- [`denominator`](denominator.md) — the denominator of the canonical rational form: real, integer coefficients, positive leading coefficient.
- [`fraction`](fraction.md) — the pair (numerator, denominator) of the canonical rational form, both with integer coefficients.

## Factorisation and gcd (over Q, Q(i) and modulo p)

- [`factor`](factor.md) — factorisation over Q (over Q(i) when a coefficient is non-real); rational functions factor numerator and denominator.
- [`factor_terms`](factor_terms.md) — pulls the rational content and the common monomial out of a sum: 6x² + 4x → 2x(3x + 2).
- [`gcd_poly`](gcd_poly.md) — the monic greatest common divisor of two polynomials over Q, or over Q(i) when a coefficient is non-real.
- [`resultant`](resultant.md) — the resultant of two polynomials with respect to x.
- [`discriminant`](discriminant.md) — the discriminant of a polynomial with respect to x.

## Partial fractions and collection

- [`apart`](apart.md) — the partial-fraction decomposition of e in the variable v over Q; other symbols are coefficients.
- [`collect`](collect.md) — groups the expanded expression by powers of v, like Mathematica's `Collect[e, v]`.

## Inspecting structure

- [`coeff`](coeff.md) — the coefficient of the monomial m (coefficient 1) in the expanded form of e.
- [`coefficients`](coefficients.md) — {n: coefficient of v^n} of a Laurent polynomial in v.
- [`degree`](degree.md) — the degree of e in the symbol v (−1 for 0).
- [`poly_info`](poly_info.md) — degree per variable, total degree, term count, coefficient height and content of a polynomial.
- [`is_expanded`](is_expanded.md) — True when `expand(e)` is e.
- [`is_together`](is_together.md) — True when e is in canonical rational form.
- [`is_factored`](is_factored.md) — True when `factor(e)` is e.
- [`is_apart`](is_apart.md) — True when `apart(e, v)` is e.
- [`is_collected`](is_collected.md) — True when `collect(e, vars)` is e.

## Polynomial rings

- [`polynomial_ring`](polynomial_ring.md) — a polynomial ring over Q with named generators, and its generators.
- [`PolynomialRing`](PolynomialRing.md) — the typed domain Q[names]: calling it on a value gives a `PolyElement`.
- [`PolyElement`](PolyElement.md) — an element of a `PolynomialRing`: an expanded polynomial with ring-checked arithmetic.
- [`PolyElement.degree`](PolyElement.degree.md) — the degree of p in the generator g (an element or a symbol); −1 for 0.
- [`PolyElement.to_expr`](PolyElement.to_expr.md) — the underlying expression (expanded), for use with every other WolfSymb function.

## Simplification and search tools (see also docs_external/search_tools.md)

- [`simplify`](simplify.md) — the simplest equal form found by a deterministic best-first search over exact moves at any subexpression.
- [`measure`](measure.md) — a complexity measure of e: `"leaf_count"` (default), `"tree_size"`, `"dag_size"`, `"term_count"` or `"depth"`.
- [`default_actions`](default_actions.md) — the kernel's default candidate moves for e, breadth-first from the root.
- [`apply_action`](apply_action.md) — applies one move (a dict as returned by `default_actions`) with exactly the semantics of `simplify`.
- [`apply_op`](apply_op.md) — applies a named operation: `expand`, `together`, `cancel`, `factor`, `factor_terms`, `numerator`, `denominator`.
- [`merge_terms`](merge_terms.md) — applies `op` to the sum of the chosen terms (indices into `e.args`) of a sum and rebuilds the sum.

## Modular arithmetic

- [`evaluate_mod`](evaluate_mod.md) — the values of a rational expression at many integer points modulo a prime p < 2⁶²; `None` where a denominator vanishes.

## Linear systems

- [`solve_linear`](solve_linear.md) — the exact solution of a linear system with coefficients in Q(i)(parameters).

## Polynomial systems

- [`groebner_basis`](groebner_basis.md) — the reduced Gröbner basis in degrevlex, sorted by decreasing leading monomial.
- [`solve`](solve.md) — the solutions of a zero-dimensional polynomial system with rational coefficients, as a `Solutions` object.
- [`Solutions`](Solutions.md) — the solutions as dicts unknown → value (rational, radical or AlgebraicNumber), grouped by the factors of m.
- [`ParametricSolutions`](ParametricSolutions.md) — the generic solutions as dicts unknown → value (free unknowns map to themselves).
- [`AlgebraicNumber`](AlgebraicNumber.md) — a certified ball for the value.
- [`AlgebraicFunction`](AlgebraicFunction.md) — the deg f values at {parameter: number}: exact expressions or AlgebraicNumber.
- [`ideal_dimension`](ideal_dimension.md) — (dimension, independent generators): the dimension of the solution set and a maximal independent set.

## Code generation

- [`generate_code`](generate_code.md) — C source of a batch evaluator `void ws_eval(const double* in, double* out, long n)`.
- [`compile_expressions`](compile_expressions.md) — compiles expressions with the system C compiler into a `CompiledFunction` for fast batch evaluation in double precision.
- [`codegen.compile`](codegen.compile.md) — the compiler behind `compile_expressions`: C code generation, system compiler, cached shared library.
- [`CompiledFunction`](CompiledFunction.md) — evaluates a compiled function on an array of shape (n, nin) (or one point); returns shape (n, nout), plus the (n, nout, nin) Jacobian when compiled with `jacobian=True`.

## Kernel entry point

- [`run`](run.md) — evaluates text containing operations (series, limits, expand, factor, N, ...) in FacetIR surface syntax.

## Tutorial

```python
from wolfsymb import *
x, y, a = symbols("x y a")
expand((x + y)**3)                       # x^3 + 3*x^2*y + 3*x*y^2 + y^3
together(1/x + 1/(x + I))                # canonical form over Q(i): real denominator
factor(x**4 - 1)                         # over Q: (x^2 + 1)*(x - 1)*(x + 1)
factor(x**4 - 1, gaussian=True)          # over Q(i), Mathematica's GaussianIntegers -> True
factor(x**2 + 1, modulus=5)              # over F_5, Mathematica's Modulus -> 5
gcd_poly(x**2 + 1, x**2 + 2*I*x - 1)     # x + I (modular gcd over Q(i))
apart(1/(x**2 - a**2), x)                # partial fractions, a is a coefficient
collect(a*x**2 + x**2 + a*x, x)          # x^2*(a + 1) + a*x
solve_linear([a*x + y - 1, x - a*y], [x, y])     # exact, coefficients in Q(i)(a)
simplify(x/(x + 1) + 1/(x + 1))["value"]          # 1, with a replayable trace
f = compile_expressions([x**2*y + sin(x)], [x, y])  # compiled C, batch evaluation
f([[1.0, 2.0], [0.5, 0.25]])
```
