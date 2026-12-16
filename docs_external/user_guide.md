# WolfSymb user guide

WolfSymb is an exact symbolic kernel for theoretical physics: C++20 on FLINT, used from Python, from `.ws`
scripts and from Mathematica. This guide shows each capability with a short example; every Python block on
this page runs as written, top to bottom (the comments show the results). Where to go next:

- the [function reference](reference/index.md) has one page per function (usage, options, details, executed
  examples, algorithms and credits); the same records answer `help(...)` at runtime;
- the [documentation index](index.md) maps every topic to its page;
- [semantics.md](semantics.md) is the precise contract (L0, branch cuts, conventions, trust) and
  [benchmarks.md](benchmarks.md) has the measurements.

## Installation

```sh
brew install flint            # or build FLINT 3.6 with tools/build_flint.sh
uv venv && uv pip install -e ".[test]"
```

See [builds](builds.md) for the C++ tests, the Mathematica library and the build location.

## Getting help

```python
from wolfsymb import *
help("integrate")                  # the usage card: forms, options, one example
help("Integrate")                  # the same record, found by its Mathematica name
info("integrate").summary          # the record as an object (also .options, .examples, .to_json())
names("*elliptic*")[:3]            # ['algint.pseudoelliptic', 'elliptic.definite', 'elliptic.GR']
options("integrate")["backend"]["default"]   # 'exact'
explain("E_ARITY")                 # what an error code means, its causes and fixes
```

In `wolfsymb repl`, `?integrate`, `??integrate`, `?*ell*` and `?? branch cut` do the same; on the command line
`wolfsymb help integrate` and `wolfsymb explain E_ARITY`. See [help, errors and messages](help-and-errors.md).

## Expressions

```python
from wolfsymb import *
from fractions import Fraction
x, y, u, g = symbols("x y u g")
e = (x + y)**3 / (x - y)          # immutable, hash-consed; == is structural identity
expand((x + y)**3)                # x^3 + 3 * x^2 * y + 3 * x * y^2 + y^3
together(1/(x + I) + 1/(x - I))   # 2 * x / (x^2 + 1)   canonical over Q(i)
factor(x**4 - 1)                  # (x^2 + 1) * (x - 1) * (x + 1)
factor(x**2 + 1, gaussian=True)   # (x - I) * (x + I)
factor(x**6 - 1, modulus=101)     # over F_101 (Mathematica's Modulus -> 101)
add(*[x**k for k in range(4)])    # x^3 + x^2 + x + 1: build large sums in one step
mul(*[x - k for k in range(3)])   # x * (x - 2) * (x - 1)
```

Numbers are exact (integers, rationals, Gaussian rationals); floats are rejected. The text syntax is
[FacetIR](https://github.com/vanbaalon/facet-ir); Mathematica syntax works everywhere:
`from_mathematica("D[x^3 Sin[x], x]")`, `to_mathematica(e)`, `set_syntax("mathematica")`.

## Calculus: derivatives, series and limits

```python
x, y, u, alpha, a, eps = symbols("x y u alpha a eps")
leaf_count(diff(sin(x)*exp(x**2), x, 10))       # 2524: Leibniz and ODE recurrences keep it compact
gradient(x**2*y + sin(y), [x, y])               # [2 * x * y, x^2 + cos(y)]  (reverse mode)
jacobian([x*y, x + y], [x, y]), hessian(x**2*y, [x, y])
series(exp(sin(x)), x, 0, 1000)                 # lazy series; FLINT fast path at high order
series((1 + I/(2*u))**alpha, u, oo, 2)          # asymptotic, symbolic exponent
series(gamma(u + a)/gamma(u), u, oo, 2)         # Stirling: u^a * (1 + ...)
series(zeta(1 + eps), eps, 0, 2)                # 1 / eps + EulerGamma - eps * stieltjesGamma(1) + ...
series(exp(1/x) + x**alpha + sin(x), x, 0, 3)   # SeriesSum: one part per prefactor
inverse_series(series(x*exp(x), x, 0, 5))       # Lambert W: x - x^2 + 3 * x^3 / 2 - ...
series_weighted(1/(u - g**2), {g: Fraction(1, 2), u: 1}, 3, points={u: oo})   # g^2 counts like 1/u
limit((sin(tan(x)) - tan(sin(x)))/x**7, x, 0)   # -1/30
limit(I/x**2, x, 0)                             # DirectedInfinity(I)
```

## Trigonometry and exact values

```python
trig_expand(cos(3*x))                       # 4 * cos(x)^3 - 3 * cos(x)    (TrigExpand)
trig_reduce(sin(x)**4)                      # cos(4 * x) / 8 - cos(2 * x) / 2 + 3/8    (TrigReduce)
trig_to_exp(sin(x)), exp_to_trig(exp(I*x))  # TrigToExp, ExpToTrig
equivalent(tan(2*x), 2*tan(x)/(1 - tan(x)**2))   # True: decided through exponential forms
simplify(cos(x)**4 - sin(x)**4)             # cos(2 * x)
sin(pi/6), sec(pi/3), atan(1)               # (1/2, 2, pi / 4): folded at construction (L0)
simplify(cos(pi/5)), simplify(polygamma(1, Fraction(1, 4)))   # ((sqrt(5) + 1) / 4, pi^2 + 8 * Catalan)
diff(sec(x), x)                             # sec(x) * tan(x): sec, csc, cot, sech, csch, coth are heads
```

Which values L0 folds and which belong to `simplify` is stated in
[semantics §4](semantics.md#4-l0-the-normal-form-applied-by-every-constructor).

## Integration

`integrate(f, x)` returns an antiderivative and `integrate(f, x, a, b)` a definite integral; every result is
checked before it is returned (antiderivatives by differentiation, definite integrals against the numerical
integral, certified Arb quadrature where it applies). The full guide is [integration and summation](definite-integration.md).

```python
x, m = symbols("x m")
integrate(x*sin(3*x), x)                    # sin(3 * x) / 9 - x * cos(3 * x) / 3
integrate(1/(x**3 + x + 1), x)              # rootSum(t^3 + t + 1, log(x - t) / (3 * t^2 + 1), t)
integrate(sec(x), x)                        # atanh(sin(x)): real and continuous where sec is finite
integrate(exp(-x**2), x)                    # sqrt(pi) * erf(x) / 2: special-function answers
integrate(1/sqrt(1 - x**2)/sqrt(1 - m*x**2), x)   # ellipticF(asin(x), m): parameter m = k^2
integrate(exp(-x**2), x, 0, oo)             # sqrt(pi) / 2
integrate(1/(x**4 + 1), x, 0, oo)           # sqrt(2) * pi / 4
integrate(log(x)*log(1 - x)/x, x, 0, 1)     # zeta(3)   (hyperlogarithms)
integrate(exp(-x**2), x, 0, 1, backend="arb", digits=20)   # 0.74682413281242702540, a certified Ball
from wolfsymb.errors import NonElementaryError
try:
    integrate(exp(x**2)*x**2/(x + 1), x, special=False)
except NonElementaryError as err:           # the Risch algorithm proves there is no elementary antiderivative
    err.code                                # 'E_NOT_ELEMENTARY'
```

- Definite integrals with parameters take a region: `integrate(f, x, a, b, assume="a > b > 0")`; without it a
  region-dependent result is `piecewise(value, region, integral(...))`.
- A Cauchy principal value carries the message `W_PRINCIPAL`; a value found by integer-relation search
  (the last resort) carries `W_IDENTIFIED` and is a numerical identification, not a proof.
  `wolfsymb.definite.lastMethod()` reports the method and trust of the last definite integral.
- When nothing applies, `UnsupportedDomainError` names the most specific reason; all reasons are in
  `err.data["refusals"]`.
- Elliptic integrals use Mathematica's parameter m = k² (`ellipticF(phi, m)`); `wolfsymb.elliptic.GR`
  converts from Gradshteyn–Ryzhik's modulus.

## Summation

```python
from wolfsymb.summation import closed_sum, closed_product
k, n = symbols("k n")
closed_sum(k**2, k, 1, n)                        # n^3 / 3 + n^2 / 2 + n / 6
closed_sum(1/k**2, k, 1, oo)                     # pi^2 / 6
closed_sum((-1)**k/(2*k + 1)**2, k, 0, oo)       # Catalan
closed_sum(parse("binomial(n, k)^2"), k, 0, n)   # factorial(2 * n) / factorial(n)^2
closed_sum(parse("binomial(n, 3 k)"), k, 0, oo)  # (2^n + 2 * cos(pi * n / 3)) / 3   (multisection)
closed_product(k + Fraction(1, 2), k, 1, n)      # pochhammer(3/2, n)
```

In scripts the same engine is `sum[k : a .. b](f)` and `product[k : a .. b](f)`; with Mathematica syntax
`Sum`. Gosper's and Zeilberger's algorithms (with Petkovšek's Hyper) and the classical summation theorems
close hypergeometric sums; `assume=` decides their conditions. See
[sums and products](definite-integration.md#sums-and-products).

## Special functions

```python
z, nu = symbols("z nu")
evaluate(besselJ(0, 1), backend="arb", digits=20)              # certified ball
evaluate(ellipticK(Fraction(1, 2)), backend="arb", digits=20)  # complete elliptic K at m = 1/2
diff(erf(z), z), diff(besselJ(nu, z), z)
carlsonRF(0, 1, 2), weierstrassP(z, 1, 0)                      # heads; values with evaluate(...)
```

The heads (Gamma, polygamma, zeta, erf and erfc, Bessel, Airy, exponential, sine and cosine integrals,
complete and incomplete elliptic integrals, Carlson's R-functions, Jacobi and Weierstrass functions) are listed
with their branch cuts and Mathematica names in the reference guide
[functions](reference/guide-calculus.md).

## Hypergeometric functions

The heads 0F1, 1F1, U, 2F1, pFq (with their regularized forms) and Appell F1–F4 have Mathematica's names,
argument order and principal values. `evaluate(..., backend="arb")` gives certified values inside the
directly computable region; `hyper_eval` plans every evaluation (Arb, transformations, parameter shifts,
ODE transport, expansions, unit-argument and Appell routes) and labels the result with its trust.

```python
from fractions import Fraction as R
z, a, b, c, e = symbols("z a b c e")
hyper([R(1, 2)], [R(3, 2)], -z**2)                     # hypergeometric1F1(1/2, 3/2, -z^2): the right head
diff(hypergeometric2F1(a, b, c, z), z)                 # a * b * hypergeometric2F1(a + 1, b + 1, c + 1, z) / c
r = hyper_eval(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), 3), digits=20)
r.value, r.trust                                       # on the cut z > 1: the limit from below; 'numerically_enclosed'
hyper_eval(hyper([R(1, 3), R(1, 2), R(1, 4)], [R(3, 2), R(7, 4)], R(999, 1000)), digits=20).method   # 'unit_argument'
hyper_plan(appellF1(R(1, 3), R(1, 2), R(2, 7), R(5, 4), -2, R(-3, 2))).method                        # 'pfaffian_transport'
print(hyper_plan(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), 3)).explain())   # the chosen route and the alternatives
from wolfsymb import hypergeom
hypergeom.hyper_epsilon_expand(hypergeometric2F1(1, e, 1 + e, z), e, 2)       # 1 - e^2 * hpl(z, 0, 1) - e * log(1 - z) + O(e^3)
```

Germs, continuation paths and monodromy, contiguous shifts, poles and resonant limits, Mellin–Barnes and
divergent series, and the fast FP64 batch path are in [hypergeometric functions](hypergeometric.md) (with
the conventions table and the H-B01…H-B18 benchmarks) and
[fast batches, plots and visual analysis](hypergeometric-visual.md).

## Linear systems

```python
x, y, g = symbols("x y g")
s = solve_linear([x + y - 3, x - y - 1], [x, y])     # LinearSolution({x: 2, y: 1}, free=[])
s.free, s.rank, s.consistent, s.method               # ([], 2, True, 'modular')
solve_linear([g*x + y - 1, x - g*y], [x, y])         # parameters: {x: g / (g^2 + 1), y: 1 / (g^2 + 1)}
solve_linear([x + y - 3, x - y - 1], [x, y], modulus=7)   # over F_7
```

Numeric systems use Dixon's p-adic solver or sparse modular elimination, one-parameter systems interpolation;
every solution is checked exactly ([semantics §5.6](semantics.md#56-linear-systems)).

## Polynomial systems

```python
a, b = symbols("a b")
groebner_basis([x**2 + y**2 - 1, x - y], [x, y], "lex")    # [x - y, y^2 - 1/2]  (F4, multi-modular)
groebner_basis([x**2 + y**2 - 1, x - y], [x, y], modulus=65521)   # over F_p
S = solve([x**2 + y**2 - 5, x*y - 2], [x, y])              # zero-dimensional: a Solutions object
len(S), S.dimension, S.multiplicities()                    # (4, 4, [1, 1, 1, 1])
S.exact()                       # rationals, square roots, AlgebraicNumber (a root of an irreducible factor)
S.real(30), S.numeric(30)       # certified balls
S.rur                           # T, m(T), x = g(T)/m'(T): the rational univariate representation
P = solve([x**2 + y**2 - a, x - y - b], [x, y])           # parameters: ParametricSolutions (generic)
P.exact(), P.conditions, P.at({a: 2, b: 0})                # x = b/2 ± sqrt(2a - b^2)/2, ...
solve([x*y - 1], [x, y]).exact()                           # infinitely many: [{x: x, y: 1 / x}]
```

## Commutative quotients (Zhukovsky variables)

```python
u, g, xp, xm = symbols("u g xp xm")
R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
R.reduce(xp + 1/xp)                  # (u + 1/2 * I) / g   canonical normal form
R.inverse(xp + 2*xm), R.dimension    # ..., 4
R.branch(xp, u, leading=u/g, order=2)                        # large-u branch
R.series((xp - 1/xp)*(xm - 1/xm), u, order=2, branches={xp: u/g, xm: u/g})   # certified
```

## Noncommutative algebras

```python
W = weyl_algebra(); ad, a = W.gens
(a + ad)**4                          # normal ordered
V = virasoro_algebra(); L = V.L
commutator(L(2), L(-2))              # 4*L(0) + c / 2
V.check_confluence(max_degree=3, label_range=3)["confluent"]   # True: the Jacobi identity holds
S = shift_algebra("u"); S.S * u * S.Si                          # u + I
A = algebra(["x", "y"], ["x*x = y"], complete=True)             # bounded Knuth-Bendix completion
algebra(["S"], ore={"S": (u, I)}, coefficients=R)               # coefficients modulo a quotient ring
```

Built-in families: `weyl_algebra`, `lie_algebra`, `clifford_algebra`, `grassmann_algebra`, `q_commuting_algebra`,
`q_oscillator`, `shift_algebra`, `differential_algebra`, `virasoro_algebra`.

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
tensor_reduce(R(a, b, c, d) * R(-a, -c, -b, -d))                 # (1/2) R_abcd R^abcd
tensor_reduce(R(a, b, c, d) * R(-a, -c, -b, -d), certify=True)   # value + checked certificate
```

Curvature, covariant derivatives and bases of invariants:

```python
Rm = riemann_tensor(L)                                 # Bianchi I and II, [∇, ∇] in Wald's convention
e = L.indices("e")
covariant_derivative(Rm(-a, -b, -c, -d), -e)           # ∇_e R_abcd (the derivative index comes first)
len(tensor_basis([Rm] * 4)), len(tensor_basis(Rm, weight=6))   # (26, 17): FKWC bases
o = L.subspace("o", symbol("No"))                      # subspaces: disjoint siblings, projecting deltas
eps = levi_civita(index_space("L4", dim=4), signature=-1)   # ε ε = signature · generalised delta
```

## Derivations: ODEs, metrics and scripts

```python
from wolfsymb.geometry import Metric, diag
x, k, t, r, th, ph = symbols("x k t r th ph")
y, A, B = function("y", 1), function("A", 1), function("B", 1)
dsolve(diff(y(x), x, 2) + k**2*y(x), y(x))               # C1 * cos(k * x) + C2 * sin(k * x)  (checked)
euler_lagrange(diff(y(t), t)**2/2 - k*y(t)**2/2, y(t))   # -k * y(t) - diff[t, t](y(t))
G = Metric(diag(-A(r), B(r), r**2, r**2*sin(th)**2), [t, r, th, ph]).einstein()
dsolve(numerator(G[0][0]), B(r))                         # -r / (C1 - r): Schwarzschild's g_rr
```

Whole derivations can be written as scripts in FacetIR syntax and run with `wolfsymb run file.ws`:
narration, assignments, printed results and `check(lhs = rhs)` statements that must hold.

```ws
f := x^2 sin(x)
d := diff[x](f)
check(d = 2 x sin(x) + x^2 cos(x))
integrate(d, x)
sum[k : 1 .. n](k^3)
y0 := dsolve(diff[t, t](y(t)) + w^2 y(t), y(t))
check(diff[t, t](y0) + w^2 y0 = 0)
```

Ten worked examples (Einstein's equations, Schwarzschild, Reissner–Nordström, Friedmann, geodesics and
perihelion precession, hydrogen from the Schrödinger equation and from so(4), the harmonic oscillator, angular
momentum, Maxwell's equations) are in `examples/physics`. The language is described in the reference guides
[scripts](reference/guide-scripts.md), [the script language](reference/guide-script-language.md),
[lists](reference/guide-script-lists.md) and [script mathematics](reference/guide-script-math.md); the
command line in [the `wolfsymb` command](cli.md).

Mathematica code converts to scripts: `wolfsymb convert notebook.nb > notebook.ws` (or a `.m`/`.wl` file of
InputForm code). Notebooks are read as files, without Mathematica and without evaluating anything. Definitions
with patterns (`f[x_?EvenQ]`, `f[x__]`, `f[i_, i_, n]`), rules, `Module`/`Block`/`With`, loops, part
assignment, the common list functions and the plotting functions convert. Decimals become exact fractions.
Numerics (`NDSolve`, `NIntegrate`) and external packages are left as `# not converted (...)` or
`# needs the package ...` comments. `wolfsymb run --keep-going` runs a converted script past failing statements,
and `tools/notebook_census.py NBDIR OUTDIR` converts and runs a directory of notebooks and ranks what stops them.

## η-functions (weak-coupling QSC)

```python
u = symbol("u")
E = EtaAlgebra(u)
E.canonical(eta(u, 2) * eta(u, 3))       # eta(u, 2, 3) + eta(u, 3, 2) + eta(u, 5)
E.canonical(eta(u + I, 2, 1))            # integer shifts removed
E.Sigma(u**2 * eta(u, 3))                # inverts F(u + I) - F(u) (convention="C1": F(u) - F(u + I))
E.large_u(eta(u, 2, 1), order=4)         # asymptotic series in 1/u
E.small_u(eta(u, 3, 2), order=1)         # Laurent series with zeta(3), zeta(5), ...
E.taylor([3, 2], 1, 6)                   # exact C++ packet of eta(u + I, 3, 2) through u^6 (EtaSeries)
E.depth_plan(eta(u, 2) * eta(u + I, 3), 4)   # how deep each factor must go for [u^4]
s = E.laurent(eta(u, 2) * eta(u + I, 3) / (1 + u * eta(u + I, 2)), 4, max_weight=11)
s.coefficients()                         # truncated products/quotients/exp/log, weight filter in the engine
eta(I, 3, 2)                             # -I * zeta(3, 2)
evaluate(zeta(5, 3), backend="arb", digits=30)
zeta_reduce(zeta(3, 5))                  # zeta(3) * zeta(5) - pi^8 / 9450 - zeta(5, 3)  (Data Mine basis)
zeta_reduce(mzv(-2, 1))                  # zeta(3) / 8  (Euler sums to weight 8; mzv(-1) = -log 2)
zeta_reduce(zeta(1, 2), regularization="stuffle")   # EulerGamma*pi^2/6 - 2*zeta(3)
from wolfsymb.mzv_motivic import *
zeta_sv_expand(zeta_sv(5, 3))            # -10*zeta(3)*zeta(5): single-valued MZVs (Brown)
to_zeta_sv(4 * zeta(3)**2)               # zetaSV(3)^2
zeta_derivative(zeta(5, 3), 5)           # -5*zeta(3): the derivation d_5 of the motivic coaction
zeta_f_alphabet(zeta(5, 3))              # -5*fWord(5, 3)
from wolfsymb.relations import identify
identify(zeta(4, 2), [zeta(3)**2, pi**6], digits=60)[0]   # zeta(3)^2 - 4 * pi^6 / 2835: LLL, then proved
```

Conventions, the packet API, error codes, reduction tables and a worked perturbative order:
[η functions and MZVs](eta-conventions.md).

## Multiple zeta values and polylogarithms

`wolfsymb.polylog` evaluates MZVs, alternating (Euler) sums, harmonic polylogarithms and Goncharov's G to any
number of digits. Results are certified balls (`Ball`), or mpmath numbers with `output="mpmath"`.

```python
from wolfsymb import polylog
polylog.mzv(3, 5, 3, digits=1000)                  # zeta(3, 5, 3)
polylog.mzv(3, 5, 3, digits=100, method="holder")  # or "akhilesh"; "auto" picks by predicted cost
polylog.mzv_method([(3, 5, 3)], digits=100)        # {'method': 'akhilesh', 'cost_holder': ..., ...}
polylog.mzv(2, -1)                                 # Euler sum: zeta(3) - pi^2 log(2)/4
polylog.euler_sum(2, 1, signs=[1, -1])             # the same, with explicit signs
polylog.mzv_batch([(2, 1), (3,), (5, 3)], digits=100)   # many words, shared suffix sums
polylog.hpl([0, 1, 0, -1], "1/3", digits=50)       # H(0, 1, 0, -1; 1/3)
polylog.hpl([2, 1], 3)                             # m-notation; x > 1 read at x + i0
polylog.hpl([2, 1], 3, side=-1)                    # ... or at x - i0
polylog.hpl_batch([[0, 1], [1, 1]], Fraction(3, 10))   # many HPLs at one point
polylog.G([1 + 2j, 0, 3], "2 - I", digits=40)      # Goncharov G(a1, a2, a3; y)

x, y, a = symbols("x y a")
hpl(x, 2, 1)                                 # hpl(x, 0, 1, 1): stored in a-notation
hpl(1, 0, 1, -1)                             # -zeta(2, -1): converted to Euler sums
diff(hpl(x, 1, 0, -1), x)                    # hpl(x, 0, -1) / (1 - x)
diff(mpl(y, a, 2), a)                        # total differential of G
evaluate(zeta(3, -1) * hpl(x, 0, 1), {x: Fraction(1, 2)}, backend="arb", digits=60)
```

Results carry `certified=True`: every truncation tail is bounded rigorously. Divergent values such as
`polylog.hpl([1], 1)` or `zeta(1, 2)` raise `UnsupportedDomainError` instead of returning a number. In
Mathematica syntax these print as `MZV[3, -1]`, `HPL[{0, 1}, x]` and `G[{a, 2}, y]`, and read back the same way.
A negative zeta index marks an alternating sign in that slot. `zeta(s)` with one argument is still the Riemann
zeta function. Benchmarks: `python tests/benchmarks/bench_polylog.py`.

Nested harmonic sums S(n) at complex n, with expansions at any integer and at infinity:

```python
from wolfsymb.harmonic_sums import ssum_series, ssum_mellin
ssum_series("sSum(n, 2, 1)", "n", -1, 1)     # -pi^2/(6 (n + 1)) + zeta(3) + pi^4 (n + 1)/120 + O((n + 1)^2)
ssum_series("sSum(n, 2, 1)", "n", "oo", 2)   # powers of 1/n and log(n)
ssum_series("sSum(n, -2)", "n", -1, 1, parity="odd")   # continued from odd n (the default is "even")
ssum_mellin([2, 1], "x")                     # the Mellin representation in HPLs
evaluate(parse("sSum(1/3 + 2*I, 2, 1)"), backend="arb", digits=30)   # certified=False: estimated error
```

## Numerics and code generation

```python
import numpy as np
from wolfsymb.codegen import compile, generate_code
x, y = symbols("x y")
r1, r2 = x**2 + y*sin(x), x - y**2
evaluate(zeta(3), backend="arb", digits=50)        # certified ball arithmetic
f = compile([r1, r2], [x, y], jacobian=True)       # C, compiled and cached
values, jac = f(np.array([[1.0, 2.0], [0.5, 0.25]]))   # shapes (2, 2) and (2, 2, 2)
print(generate_code([r1], [x, y], target="cuda").splitlines()[0])   # CUDA kernel source
```

`compile` needs a C compiler (`cc`, or `$CC`).

## Plotting

```python
from wolfsymb import viz
x, a = symbols("x a")
fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(.1, 4, value=1)})
fig.save("explore.html")           # an offline interactive figure; fig.show() opens it in the browser
```

In scripts, `plot(sin(x), {x, 0, 2 pi})`, `plot3d`, `densityPlot`, `contourPlot`, `parametricPlot` and
`listPlot` make the same figures and `wolfsymb run --figures file.ws` publishes them. Browser plots are
evaluated in float64 and are sampled evidence, not proofs; special functions go through `viz.sample_plot`
(Arb point samples) or `viz.enclosure_plot` (certified boxes). See the [graphics guide](visualization.md) and
the [plotting reference](reference/guide-visualization.md).

## Search and learning tools

`simplify` (best-first search with a strategy hook), `leaf_count`, `digest`, `stats`, `merge_terms`,
`collect`, `apart`, `evaluate_mod`, path tools and budgets — see [search_tools.md](search_tools.md).

## Help, errors and messages

Every error is a `WolfSymbError` subclass with a stable `.code` and a payload for programs:

```python
from wolfsymb.errors import WolfSymbError
try:
    integrate(sin(x), x, 0, 1, digit=3)
except WolfSymbError as err:
    err.code                    # 'E_USAGE'
    err.to_dict()["did_you_mean"]   # ['digits']; also 'hint', 'where', 'doc', 'data'
from wolfsymb import messages
with messages.collect() as got:                 # messages (warnings) have codes too
    integrate(cos(x)/(x - 1), x, -oo, oo)       # -pi * sin(1), a principal value
[m.code for m in got]                           # ['W_PRINCIPAL']
```

Script errors show the line, the column with a caret and suggestions; `wolfsymb run --json` reports results and
errors per statement as JSON. Every code has a page in [errors/](errors/index.md); the guide is
[help, errors and messages](help-and-errors.md).

## Mathematica

`mathematica/WolfSymb.wl` is a Mathematica package: every `W`-function (210 of them) is the Mathematica
function of that name computed by WolfSymb in one persistent session.

```wolfram
Get["mathematica/WolfSymb.wl"]
WIntegrate[Log[x]/(1 + x^2), {x, 0, 1}]     (* -Catalan *)
WSum[1/k^2, {k, 1, Infinity}]               (* Pi^2/6 *)
WolfSymb[f[x_] := x^3; D[f[y], y]]          (* any code, held and evaluated by WolfSymb *)
WolfSymbHelp["Integrate"]                   (* the usage card *)
```

Errors appear as `WolfSymb::err` messages and return `$Failed`; plots return offline figures shown through
`WolfViz`. The LibraryLink functions (`WSSeries`, `WolfSymbRun`, …) call the C++ kernel without Python. See
[WolfSymb in Mathematica](mathematica.md) for the session, the errors and the translation table.

## AI agents

```sh
wolfsymb digest > llms.txt               # one line per function, under 40 KB
wolfsymb describe-api --json > api.json  # every record with its options and examples (wolfsymb-api/1)
wolfsymb mcp                             # MCP server: search, spec, run, check, explain
```

From Python: `info(name).to_json()`, `wolfsymb.agent.describe_api()`. See [agents.md](agents.md).

## SymPy and FORM

`to_sympy(e)`, `from_sympy(s)`, `to_form(e)` (a FORM program), `from_form(text)`.

## Budgets, threads and aborting

Long computations honour `with time_limit(seconds):`, `budget(terms=..., seconds=..., nodes=...)` and
`interrupt_all()`; `set_threads(n)` controls parallel kernels, and results are identical for every thread
count. A context-preserving, targeted stop uses [`AbortController` / `abort_scope` and the `abort()` script
command](abort-and-continue.md): `OperationAborted` is a KeyboardInterrupt-style cancellation signal, and the
next evaluation can reuse the same context.

```python
from wolfsymb.errors import BudgetExceeded
with time_limit(5):
    expand((x + y + 1)**20)
try:
    expand((x + y + 1)**30, budget=budget(terms=100))
except BudgetExceeded as err:
    err.code                       # 'E_BUDGET_EXPANSION'
```
