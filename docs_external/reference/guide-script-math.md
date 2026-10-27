# Scripts: mathematics, matrices and geometry

The numerical, polynomial, matrix, metric and string verbs of the `.ws` script language. Integers are exact
(`binomial`, `gcd`, `mod`); polynomials are inspected with `coefficient`, `coefficientList`, `exponent` and
`variables`; series are read with `seriesCoefficient` and `taylorCoefficient`. Matrices are lists of rows
(`{{1, 2}, {3, 4}}`) and the usual verbs (`det`, `inverse`, `dot`, `trace`, `transpose`, `matrixExp`) act on them.
A metric is built with `metric(components, coordinates)`; `christoffel`, `riemann`, `ricci`, `ricciScalar`,
`einstein`, `kretschmann`, `laplacian` and `geodesics` follow the conventions of Misner, Thorne and Wheeler (the
unit sphere has R = +2), with index positions upstairs-first: `riemann(g)[a][b][c][d]` is R^a_bcd.
Everything is exact: no floating-point numbers appear unless `N` is asked for them.

## Numbers and number theory

- [`N`](N.md) — e as a certified numerical enclosure with 20 digits (symbolic parts stay exact).
- [`binomial`](binomial.md) — the binomial coefficient n choose k (n any expression; k an integer, or symbolic and left unevaluated).
- [`factorial`](factorial.md) — n! for a non-negative integer n; Gamma(n + 1) for a rational n.
- [`pochhammer`](pochhammer.md) — the rising factorial a (a + 1) ... (a + n - 1); for a negative integer n, 1/((a - |n|) ... (a - 1)).
- [`gcd`](gcd.md) — the greatest common divisor of integers or rationals.
- [`lcm`](lcm.md) — the least common multiple of integers or rationals.
- [`mod`](mod.md) — a modulo b for integers or rationals, with the sign of b (floor convention).
- [`quotient`](quotient.md) — the floor of a/b for integers or rationals.
- [`evenQ`](evenQ.md) — true if n is an even integer; false for any non-number.
- [`oddQ`](oddQ.md) — true if n is an odd integer; false for any non-number.
- [`integerQ`](integerQ.md) — true when e is an exact integer.
- [`numberQ`](numberQ.md) — true when e is an exact number or a numerical enclosure.
- [`signature`](signature.md) — the sign (+1, -1 or 0) of a list of integers read as a permutation.
- [`chop`](chop.md) — x with numerically tiny real and imaginary parts replaced by 0.
- [`clamp`](clamp.md) — x limited to the interval [lo, hi]: min(hi, max(lo, x)).
- [`clip`](clip.md) — x limited to the interval [lo, hi] (Mathematica's argument layout).
- [`rationalize`](rationalize.md) — a rational p/q with |x - p/q| < 10^-4/q^2 if one exists, else x unchanged.

## Polynomials and series

- [`coefficient`](coefficient.md) — the coefficient of x^n in the expanded e (a polynomial in x).
- [`coefficientList`](coefficientList.md) — the list {c0, c1, ..., cn} of coefficients of x^0 ... x^n in e.
- [`exponent`](exponent.md) — the highest power of x in the expanded polynomial e (0 for e = 0 or free of x).
- [`variables`](variables.md) — the list of free symbols of e, sorted by name.
- [`expandNumerator`](expandNumerator.md) — e with the numerator of each rational part expanded, denominator kept as is.
- [`normal`](normal.md) — materializes packed matrices and sparse arrays, or removes a series O term.
- [`seriesCoefficient`](seriesCoefficient.md) — the coefficient of (x - a)^n in the Taylor expansion of e about x = a.
- [`taylorCoefficient`](taylorCoefficient.md) — the coefficient of (x - a)^n in the Taylor series of e at x = a.
- [`solveFor`](solveFor.md) — the solution of the equation eq for u: a single value, or a list of values if there are several.
- [`zeroForm`](zeroForm.md) — the expression lhs - rhs of an equation (an expression is returned as is).
- [`frobenius`](frobenius.md) — the Frobenius series solutions of a linear ODE about x = 0, up to order n (default 6).

## Operators

- [`comm`](comm.md) — the commutator a b - b a of algebra elements or operators; a symbolic comm(a, b) for plain expressions.
- [`anticomm`](anticomm.md) — the anticommutator a b + b a of algebra elements or operators; symbolic for plain expressions.
- [`partial`](partial.md) — the partial derivative of e with respect to any subexpression node (a symbol or a derivative).

## Matrices

- [`matrix`](matrix.md) — a matrix from rows given as separate list arguments.
- [`diag`](diag.md) — the diagonal matrix with the given entries.
- [`diagonalMatrix`](diagonalMatrix.md) — the diagonal matrix whose diagonal is the given list.
- [`det`](det.md) — the determinant of a square matrix (a list of rows) or of a metric.
- [`inverse`](inverse.md) — the inverse of a square matrix of expressions (a list of rows).
- [`dot`](dot.md) — the matrix, matrix-vector or vector (inner) product of lists, applied left to right.
- [`trace`](trace.md) — the sum of the diagonal entries of a square matrix.
- [`transpose`](transpose.md) — the transposed matrix; rows of a rectangular matrix become columns.
- [`matrixExp`](matrixExp.md) — the exact matrix exponential of a square matrix whose characteristic polynomial factors into linear and quadratic factors.
- [`epsilon`](epsilon.md) — the Levi-Civita symbol: +1, -1 or 0 for integer indices (counted from 0 or from 1, any distinct integers).
- [`delta`](delta.md) — the Kronecker delta of two integers: 1 if equal, else 0.

## Metrics and curvature

- [`metricTensor`](metricTensor.md) — the metric tensor head g of an index space L (for abstract-index computations).
- [`components`](components.md) — the matrix of components g_ab of a metric (a list of rows).
- [`sqrtDet`](sqrtDet.md) — sqrt(|det g|), the volume element of the metric g, with the perfect squares taken out.
- [`christoffel`](christoffel.md) — the Christoffel symbols as a nested list G[a][b][c] = Gamma^a_bc.
- [`riemann`](riemann.md) — the Riemann tensor as a nested list R[a][b][c][d] = R^a_bcd (first index up).
- [`ricci`](ricci.md) — the Ricci tensor R_bd = R^a_bad as a matrix.
- [`ricciScalar`](ricciScalar.md) — the scalar curvature R = g^ab R_ab.
- [`einstein`](einstein.md) — the Einstein tensor G_ab = R_ab - R g_ab / 2 as a matrix.
- [`kretschmann`](kretschmann.md) — the Kretschmann scalar R_abcd R^abcd.
- [`laplacian`](laplacian.md) — the Laplace-Beltrami operator of g applied to the scalar function f.
- [`geodesics`](geodesics.md) — the geodesic equations as a list of expressions, each equal to zero.
- [`raise`](raise.md) — T with all its indices raised with g^ab.
- [`lower`](lower.md) — T with all its indices lowered with g_ab.
- [`mixed`](mixed.md) — T^a_b from T_ab: the first index raised.
- [`changeCoordinates`](changeCoordinates.md) — the metric g in new coordinates y, given the old coordinates as functions of the new.

## Strings

- [`stringJoin`](stringJoin.md) — the concatenation of its arguments written as text.
- [`stringReplace`](stringReplace.md) — s with every occurrence of the text a replaced by b.
- [`stringRiffle`](stringRiffle.md) — the elements of list joined with a space.
- [`toString`](toString.md) — the text of an expression or list, as printed in a script.
