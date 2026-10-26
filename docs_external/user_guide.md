# WolfSymb user guide

WolfSymb is an exact symbolic kernel for theoretical physics: C++20 on FLINT, used from Python (and from Mathematica through LibraryLink). This guide shows each capability with a short working example; the [function reference](reference/index.md) has one page per function (usage, details, definition, executed examples, algorithms and credits), the precise contract is in [semantics.md](semantics.md) and the measurements in [benchmarks.md](benchmarks.md).

## Installation

```sh
brew install flint            # or build FLINT 3.6 with tools/build_flint.sh
uv venv && uv pip install -e ".[test]"
```

## Expressions

```python
from wolfsymb import *
x, y, u, g = symbols("x y u g")
e = (x + y)**3 / (x - y)          # immutable, hash-consed; == is structural identity
expand((x + y)**3)                # x^3 + 3*x^2*y + 3*x*y^2 + y^3
together(1/(x + I) + 1/(x - I))   # 2*x/(x^2 + 1)   canonical over Q(i)
factor(x**4 - 1)                  # (x - 1)*(x + 1)*(x^2 + 1)
factor(x**2 + 1, gaussian=True)   # (x - I)*(x + I)
factor(x**60 - 1, modulus=101)    # over F_101 (Mathematica's Modulus -> 101)
add(*terms), mul(*factors)        # build large sums and products in one step
```

Numbers are exact (integers, rationals, Gaussian rationals); floats are rejected. The text syntax is [FacetIR](https://github.com/vanbaalon/facet-ir); Mathematica syntax works everywhere: `from_mathematica("D[x^3 Sin[x], x]")`, `to_mathematica(e)`, `set_syntax("mathematica")`.

## Calculus

```python
diff(sin(x)*exp(x**2), x, 10)     # Leibniz and ODE recurrences: compact
gradient(f, [x1, ..., xn])        # reverse mode: cost independent of n
jacobian(fs, vars), hessian(f, vars)
series(exp(sin(x)), x, 0, 1000)   # lazy series; FLINT fast path at high order
series((1 + I/(2*u))**alpha, u, oo, 40)        # asymptotic, symbolic exponent
series(gamma(u + a)/gamma(u), u, oo, 3)        # Stirling: u^a*(1 + ...)
series(zeta(1 + eps), eps, 0, 3)               # Stieltjes constants
series(exp(1/x) + x**alpha + sin(x), x, 0, 3)  # SeriesSum: one part per prefactor
inverse_series(series(x*exp(x), x, 0, 50))     # Lambert W
series_weighted(f, {g: Fraction(1, 2), u: 1}, 8, points={u: oo})   # g^2 counts like 1/u
limit((sin(tan(x)) - tan(sin(x)))/x**7, x, 0)  # -1/30
limit(I/x**2, x, 0)                             # DirectedInfinity(I)
```

## Trigonometric identities

```python
trig_expand(cos(3*x))                       # 4 * cos(x)^3 - 3 * cos(x)    (TrigExpand)
trig_reduce(sin(x)**4)                      # cos(4 * x) / 8 - cos(2 * x) / 2 + 3/8    (TrigReduce)
trig_to_exp(sin(x)), exp_to_trig(exp(I*x))  # TrigToExp, ExpToTrig
equivalent(tan(2*x), 2*tan(x)/(1 - tan(x)**2))   # True: decided through exponential forms
simplify(cos(x)**4 - sin(x)**4)             # cos(2 * x)
```

## Linear systems

```python
s = solve_linear([x + y - 3, x - y - 1], [x, y])     # {x: 2, y: 1}
s = solve_linear(eqs, unknowns)                       # numeric: Dixon / modular, exact
s = solve_linear(eqs_with_g, unknowns)                # one parameter: interpolation
s.free, s.rank, s.consistent, s.method
solve_linear(eqs, unknowns, modulus=7)                # over F_7
```

## Polynomial systems

```python
groebner_basis([x**2 + y**2 - 1, x - y], [x, y], "lex")   # [x - y, y^2 - 1/2]  (F4, multi-modular)
groebner_basis(polys, gens)                                # degrevlex; coefficients in Q(i); parameters too
groebner_basis(polys, gens, modulus=65521)                 # over F_p
S = solve([x**2 + y**2 - 5, x*y - 2], [x, y])               # zero-dimensional: a Solutions object
len(S), S.dimension, S.multiplicities()                    # distinct, with multiplicity
S.exact()                       # rationals, square roots, AlgebraicNumber (a root of an irreducible factor)
S.real(30), S.numeric(30)       # certified balls
S.rur                           # t, m(T), x = g(T)/m'(T): the rational univariate representation
P = solve([x**2 + y**2 - a, x - y - b], [x, y])           # parameters: ParametricSolutions (generic)
P.exact(), P.conditions, P.at({a: 2, b: 0})                # x = b/2 ± sqrt(2a - b^2)/2, ...
solve([x*y - 1], [x, y]).exact()                           # infinitely many: [{x: x, y: 1/x}]
```

## Commutative quotients (Zhukovsky variables)

```python
xp, xm = symbols("xp xm")
R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
R.reduce(xp + 1/xp)                  # (u + I/2)/g   canonical normal form
R.inverse(xp + 2*xm), R.dimension    # 4
R.branch(xp, u, leading=u/g, order=6)                        # large-u branch
R.series((xp - 1/xp)*(xm - 1/xm), u, order=4, branches={xp: u/g, xm: u/g})   # certified
quotient_ring(gens, rels, order="degrevlex")     # large systems: F4 (backend="msolve"/"singular" on request)
```

## Noncommutative algebras

```python
W = weyl_algebra(); ad, a = W.gens
(a + ad)**4                          # normal ordered
V = virasoro_algebra(); L = V.L
commutator(L(2), L(-2))              # 4*L(0) + c/2
V.check_confluence(max_degree=3, label_range=3)   # Jacobi identity holds
S = shift_algebra("u"); S.S * u * S.Si             # u + I
A = algebra(["x", "y"], ["x*x = y"], complete=True)   # bounded Knuth-Bendix completion
algebra(["S"], ore={"S": (u, I)}, coefficients=R)     # coefficients modulo a quotient ring
```

Built-in families: `weyl_algebra`, `lie_algebra`, `clifford_algebra`, `grassmann_algebra`, `q_commuting_algebra`, `q_oscillator`, `shift_algebra`, `differential_algebra`, `virasoro_algebra`.

## Indexed tensors

```python
from wolfsymb.tensor import *
L = index_space("L", dim=symbol("D"))                  # metric L.metric, Kronecker delta L.delta
a, b, c, d = L.indices("a b c d")                      # -a lowers an index
R = tensor_head("R", [L] * 4, riemann_symmetry())      # also symmetric(n), antisymmetric(n), generators
canonicalize_indices(R(a, b, c, d) + R(b, a, c, d))    # 0
R(a, b, c, d) * R(-c, -d, -a, -b) == R(a, b, c, d) * R(-a, -b, -c, -d)   # True: symmetries, dummies, factor order
canonicalize_indices(L.metric(a, b) * R(-b, c, d, -a)) # metric contraction; traces give D
```

Canonical forms cover mono-term slot symmetries, permutations of equal factors and dummy renaming.
Multi-term identities: declare them on the head and use `tensor_reduce`.

```python
R = tensor_head("R", [L] * 4, riemann_symmetry(), identities=[cyclic_identity()])
tensor_reduce(R(a, b, c, d) * R(-a, -c, -b, -d))       # (1/2) R_abcd R^abcd
L4 = index_space("L4", dim=4)                          # integer dimension: dimension-dependent identities too
tensor_reduce(R(a, b, c, d) * R(-a, -c, -b, -d), certify=True)   # value + checked certificate
```

Curvature, covariant derivatives and bases of invariants:

```python
Rm = riemann_tensor(L)                                 # Bianchi I and II, [∇, ∇] in Wald's convention
e = L.indices("e")
covariant_derivative(Rm(-a, -b, -c, -d), -e)           # ∇_e R_abcd (the derivative index comes first)
len(tensor_basis([Rm] * 4)), len(tensor_basis(Rm, weight=6))   # 26 and 17 (FKWC)
o = L.subspace("o", symbol("No"))                      # subspaces: disjoint siblings, projecting deltas
eps = levi_civita(L4, signature=-1)                    # ε ε = signature · generalised delta
```

## Derivations: integration, ODEs, metrics and scripts

```python
from wolfsymb import *
from wolfsymb.geometry import Metric, diag
x, k, t, r, th, ph, M = symbols("x k t r th ph M")
y, A, B = function("y", 1), function("A", 1), function("B", 1)
integrate(x**2*exp(-x), x, 0, oo)                       # 2 (antiderivatives are checked by differentiation)
dsolve(diff(y(x), x, 2) + k**2*y(x), y(x))               # C1*cos(k*x) + C2*sin(k*x) (solutions are checked)
euler_lagrange(diff(y(t), t)**2/2 - k*y(t)**2/2, y(t))   # -k*y(t) - y''(t)
G = Metric(diag(-A(r), B(r), r**2, r**2*sin(th)**2), [t, r, th, ph]).einstein()
dsolve(numerator(G[0][0]), B(r))                         # -r/(C1 - r): Schwarzschild's g_rr
```

Whole derivations can be written as scripts in FacetIR syntax and run with `wolfsymb run file.ws`:
narration, assignments, printed results and `check(lhs = rhs)` statements that must hold. Ten worked
examples (Einstein's equations, Schwarzschild, Reissner-Nordström, Friedmann, geodesics and perihelion
precession, hydrogen from the Schrödinger equation and from so(4), the harmonic oscillator, angular momentum,
Maxwell's equations) are in `examples/physics`; see the reference guide `guide-scripts.md`.

Mathematica code converts to scripts: `wolfsymb convert notebook.nb > notebook.ws` (or a `.m`/`.wl` file of
InputForm code). Notebooks are read as files, without Mathematica and without evaluating anything. Definitions
with patterns (`f[x_?EvenQ]`, `f[x__]`, `f[i_, i_, n]`), rules, `Module`/`Block`/`With`, loops, part
assignment and the common list functions convert. Decimals become exact fractions. Graphics, numerics
(`NDSolve`, `NIntegrate`) and external packages are left as `# not converted (...)` or `# needs the package
...` comments. `wolfsymb run --keep-going` runs a converted script past failing statements, and
`tools/notebook_census.py NBDIR OUTDIR` converts and runs a directory of notebooks and ranks what stops them.

## η-functions (weak-coupling QSC)

```python
from wolfsymb import symbol, I, eta, zeta, EtaAlgebra
u = symbol("u")
E = EtaAlgebra(u)
E.canonical(eta(u, 2) * eta(u, 3))       # eta(u, 2, 3) + eta(u, 3, 2) + eta(u, 5)
E.canonical(eta(u + I, 2, 1))            # integer shifts removed
E.Sigma(u**2 * eta(u, 3))                # inverts F(u + I) - F(u) (convention="C1": F(u) - F(u + I))
E.large_u(eta(u, 2, 1), order=20)        # asymptotic series in 1/u
E.small_u(eta(u, 3, 2), order=4)         # Laurent series with zeta(3), zeta(3, 2), ...
eta(I, 3, 2)                             # -I*zeta(3, 2)
evaluate(zeta(5, 3), backend="arb", digits=50)
zeta_reduce(zeta(3, 5))                  # zeta(3)*zeta(5) - pi^8/9450 - zeta(5, 3)  (Data Mine basis)
zeta_reduce(mzv(-2, 1))                  # zeta(3)/8  (Euler sums to weight 8; mzv(-1) = -log 2)
from wolfsymb.relations import identify
identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)   # candidate by LLL, then proved by zeta_reduce
```

## Multiple zeta values and polylogarithms

`wolfsymb.polylog` evaluates MZVs, alternating (Euler) sums, harmonic
polylogarithms and Goncharov's G to any number of digits. Results are certified
balls (`Ball`), or mpmath numbers with `output="mpmath"`.

```python
from wolfsymb import polylog, hpl, mpl, zeta, symbols, evaluate, diff, rational
polylog.mzv(3, 5, 3, digits=1000)            # zeta(3, 5, 3), ~6 ms
polylog.mzv(3, 5, 3, digits=100, method="holder")  # or "akhilesh"; "auto" picks by predicted cost
polylog.mzv_method([(3, 5, 3)], digits=100)  # {'method': 'akhilesh', 'cost_holder': ..., ...}
polylog.mzv(2, -1)                           # Euler sum: zeta(3) - pi^2 log(2)/4
polylog.euler_sum(2, 1, signs=[1, -1])       # the same, with explicit signs
polylog.mzv_batch(words, digits=100)         # many words, shared suffix sums
polylog.hpl([0, 1, 0, -1], "1/3", digits=50) # H(0, 1, 0, -1; 1/3)
polylog.hpl([2, 1], 3)                       # m-notation; x > 1 read at x + i0
polylog.hpl([2, 1], 3, side=-1)              # ... or at x - i0
polylog.hpl_batch(words, 0.3)                # many HPLs at one point
polylog.G([1 + 2j, 0, 3], "2 - I", digits=40)  # Goncharov G(a1, a2, a3; y)

x, y, a = symbols("x y a")
hpl(x, 2, 1)                                 # hpl(x, 0, 1, 1): stored in a-notation
hpl(1, 0, 1, -1)                             # converted to Euler sums
diff(hpl(x, 1, 0, -1), x)                    # hpl(x, 0, -1) / (1 - x)
diff(mpl(y, a, 2), a)                        # total differential of G
evaluate(zeta(3, -1) * hpl(x, 0, 1), {x: rational(1, 2)}, backend="arb", digits=60)
```

Results carry `certified=True`: every truncation tail is bounded rigorously.
Divergent values such as `polylog.hpl([1], 1)` or `zeta(1, 2)` raise
`UnsupportedDomainError` instead of returning a number. In Mathematica syntax these print as `MZV[3, -1]`, `HPL[{0, 1}, x]` and
`G[{a, 2}, y]`, and read back the same way. A negative zeta index marks an
alternating sign in that slot. `zeta(s)` with one argument is still the Riemann
zeta function. Benchmarks: `python tests/benchmarks/bench_polylog.py`.

## Hypergeometric functions

The heads 0F1, 1F1, U, 2F1, pFq (with their regularized forms) and Appell F1–F4 have Mathematica's names and
principal values; `hyper_eval` plans each evaluation (Arb, transformations, parameter shifts, ODE transport,
expansions, unit-argument and Appell routes) and labels the result with its trust; germs, continuation paths,
monodromy, ε-expansions and Mellin–Barnes representations are part of the engine. See
[hypergeometric.md](hypergeometric.md) (user guide with the H-B01…H-B18 benchmark table) and
[hypergeometric-visual.md](hypergeometric-visual.md) (fast FP64 path and plots).

```python
from fractions import Fraction as R
from wolfsymb import hyper, hyper_eval, hyper_plan, appellF1, symbols
z = symbols("z")
hyper_eval(hyper([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], R(999, 1000)), digits=20).method   # 'unit_argument'
hyper_plan(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))).method                     # 'pfaffian_transport'
```

## Numerics and code generation

```python
evaluate(zeta(3), backend="arb", digits=50)        # certified ball arithmetic
from wolfsymb.codegen import compile, generate_code
f = compile([r1, r2], [x, y], jacobian=True)       # C, compiled and cached
values, jac = f(points)                             # numpy (n, 2) -> (n, 2), (n, 2, 2)
generate_code([r1], [x, y], target="cuda")          # CUDA kernel source
```

## Search and learning tools

`simplify` (best-first search with a strategy hook), `leaf_count`, `digest`, `stats`, `merge_terms`, `collect`, `apart`, `evaluate_mod`, path tools and budgets — see [search_tools.md](search_tools.md).

## Mathematica

```wolfram
Get["mathematica/WolfSymb.wl"]
WSSeries[Exp[Sin[x]], {x, 0, 400}]          (* identical to Series, much faster *)
WolfSymbRun[Together[1/(x + I) + 1/(x - I)]]
```

The bridge needs the `WolfSymbLink` library (`cmake --build build-rel --target wolfsymb_librarylink`).

## SymPy and FORM

`to_sympy(e)`, `from_sympy(s)`, `to_form(e)` (a FORM program), `from_form(text)`.

## Errors and budgets

Ordinary calculation errors are `WolfSymbError` subclasses with a stable `.code` (`E_PARSE`, `E_DIVISION_BY_ZERO`, `E_UNSUPPORTED_DOMAIN`, ...). Long computations honour `with time_limit(seconds):` and `interrupt_all()`; `set_threads(n)` controls parallel kernels, and results are identical for every thread count.

For a context-preserving, targeted stop use [`AbortController` / `abort_scope` and the `abort()` script command](abort-and-continue.md). `OperationAborted` is a KeyboardInterrupt-style cancellation signal; the next evaluation can reuse the same context.
