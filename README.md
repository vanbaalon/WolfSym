# WolfSymb

An exact, deterministic symbolic kernel for theoretical physics: C++20 on
[FLINT](https://flintlib.org), with a Python API and
[FacetIR](https://github.com/vanbaalon/facet-ir) as its text syntax.

It covers the expression kernel, series and limits, and algebras with
relations: the layers that the η-function engine for weak-coupling Quantum
Spectral Curve calculations will build on.

```python
>>> from wolfsymb import *
>>> x, y = symbols("x y")
>>> expand((x + y)**3)
x^3 + 3 * x^2 * y + 3 * x * y^2 + y^3
>>> cancel((x**2 - 1)/(x - 1))
x + 1
>>> together(1/(x + I) + 1/(x - I))
2 * x / (x^2 + 1)
>>> f = function("f", 1)
>>> diff(f(x**2), x)
2 * x * fderiv(f, seq{1}, x^2)
>>> to_text(x**2 - y/2, "core")              # FacetIR Core
'(+ (^ x 2) (* -1/2 y))'
>>> parse("diff[x](sin(x)^2)")                # FacetIR Surface
2 * cos(x) * sin(x)
>>> from_mathematica("D[x^3 Sin[x], x]")       # Mathematica syntax as an option
x^3 * cos(x) + 3 * x^2 * sin(x)
>>> set_syntax("mathematica"); x**2*sin(pi*y)
x^2*Sin[Pi*y]
>>> set_syntax("facet")
>>> equivalent((x + 1)**2, x**2 + 2*x + 1), equivalent(sin(x)**2, 1 - cos(x)**2)
(True, Unknown)
>>> u, a = symbols("u alpha")
>>> series((1 + I/(2*u))**a, u, oo, 2)
1 + 1/2 * I * alpha / u + (alpha / 8 - alpha^2 / 8) / u^2 + O(1 / u^3)
>>> series(gamma(x), x, 0, 1)
1 / x - EulerGamma + x * (EulerGamma^2 / 2 + zeta(2) / 2) + O(x^2)
>>> limit((1 + 1/x)**x, x, oo), limit(sin(1/x), x, 0)
(exp(1), Indeterminate)
>>> run("Series[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, {x, 0, 2}]", "mathematica")
-1/30 - 29 * x^2 / 756 + O(x^3)
>>> xp, xm, g = symbols("xp xm g")             # Zhukovsky variables
>>> R = quotient_ring([xp, xm], [g*xp**2 - (u + I/2)*xp + g, g*xm**2 - (u - I/2)*xm + g])
>>> R.reduce(xp + 1/xp)
(u + 1/2 * I) / g
>>> R.branch(xp, u, leading=u/g, order=1)
u / g + 1/2 * I / g - g / u + O(1 / u^2)
>>> W = weyl_algebra(); ad, a = W.gens
>>> (a + ad)**2
a^2 + 2*ad**a + ad^2 + 1
>>> L = virasoro_algebra().L
>>> commutator(L(2), L(-2))
4*L(0) + c / 2
>>> S = shift_algebra("u"); S.S * u * S.Si
u + I
```

## What is in this version

| Area | Status |
|---|---|
| Expression DAG | Immutable, hash-consed per context, sharded thread-safe interning, iterative destruction, address-free hashing |
| Numbers | Exact ℚ(i) (FLINT `fmpq` pairs); floats rejected |
| L0 normal form | Flattening, coefficient folding, term combination, canonical order, exponent rules valid on the principal branch, canonical radicals; see `docs_external/semantics.md` |
| Operations | `substitute`, `replace`, `diff` (shared-graph, user-function derivatives), `expand` (budgeted), `together`/`cancel`/`fraction` (canonical over ℚ(i)), `factor`, `gcd_poly`, `coeff`, `degree`, `equivalent` (tri-state with witnesses) |
| Syntax | FacetIR Surface, Strict, Core and Object (read and write), LaTeX; Mathematica InputForm/FullForm (read and write) |
| Serialisation | Deterministic, schema-versioned CBOR with a validating, bounded decoder |
| Series | Lazy Taylor, Laurent, Puiseux and asymptotic (x → ∞) series. Exact symbolic coefficients with `log` terms; prefactors `x^α` and `exp(P)`. Γ ε-expansions in γ_E and ζ values. FLINT fast path for high numeric orders |
| Limits | From the leading term of the lazy series, plus a sound bounded/oscillating analysis; results are a value, `oo`, `-oo`, `zoo`, `Indeterminate` or `Unknown` |
| Derivatives | `diff`, `gradient`, `jacobian`, `hessian` on the shared graph; `derivatives_at` (Taylor mode); `Series.diff()` |
| Kernel entry point | `run(text)` evaluates `series[x -> a](f)`, `lim[...]`, `expand(...)`, … and Mathematica's `Series`, `Limit`, `Normal`, `SeriesCoefficient`, `N` |
| Search and learning tools | `merge_terms`, `collect`, `apart`, `factor_terms`, `numerator`/`denominator`, form predicates, `leaf_count` (Mathematica semantics), stable `digest`, cheap `stats`/`poly_info`, path addressing, batched evaluation mod p, cooperative time limits; see `docs_external/search_tools.md` |
| Numerics | Ball arithmetic (`arb`) with automatic precision increase |
| Commutative quotients | `quotient_ring`: reduced Gröbner bases over ℚ(i)(parameters), canonical normal forms with inverses, minimal polynomials, branch selection and certified series on a branch (Zhukovsky variables) |
| Noncommutative algebras | `algebra`: word rewriting (Aho–Corasick), exchange templates for indexed families, Ore generators (shift and derivative operators with rational coefficients), confluence check and bounded completion; built-in Weyl, Lie (PBW), Clifford, Grassmann, q-commuting, q-oscillator, shift, differential and Virasoro algebras |
| Multivariate series | `series_weighted`: truncation by weights, e.g. g² counted like 1/u |
| Parallelism | `set_threads(n)` for FLINT's parallel kernels (default min(hardware, 4)); output identical for any thread count |

Not yet: modular linear solving, code generation, the η-module, indexed
tensors. The contract is `docs_external/semantics.md`;
design decisions are in `docs_external/adr/`.

## Build

Requirements: a C++20 compiler, CMake ≥ 3.24, FLINT 3 (`brew install flint`),
Python ≥ 3.10.

```sh
uv venv && uv pip install -e ".[test]"   # builds the nanobind module
pytest                                    # Python tests
cmake -S . -B build -G Ninja && cmake --build build && ctest --test-dir build   # C++ tests
```

`just` lists the common tasks (`just test`, `just asan`, `just tsan`,
`just differential`, `just bench`).

## Author

Nikolay Gromov

## Layout

```
cpp/core      errors, hashing
cpp/num       exact Q(i) numbers
cpp/expr      nodes, contexts, interning, L0 builders, canonical order, diff/substitute
cpp/poly      FLINT polynomial and rational-function kernels
cpp/series    lazy series engine, FLINT fast path, weighted truncation
cpp/algebra   quotient rings, noncommutative algebras
cpp/tools     search and learning tools, simplify
cpp/io        FacetIR projections, Mathematica bridge, CBOR
cpp/numeric   ball-arithmetic evaluation
bindings      nanobind module wolfsymb._core
python        the wolfsymb package
tests         Catch2 (cpp/), pytest (unit/, property/, fuzz/, golden/), differential/, benchmarks/
reference     Mathematica prototype and reference outputs (to be added)
docs_external semantics.md (the contract) and ADRs
```
