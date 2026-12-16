# WolfSymb

An exact, deterministic symbolic kernel for theoretical physics: C++20 on
[FLINT](https://flintlib.org), with a Python API, a script language (`.ws`) and
[FacetIR](https://github.com/vanbaalon/facet-ir) as its text syntax, plus a Mathematica package.

It covers the expression kernel, series and limits, polynomial systems, algebras with relations, tensors,
integration and summation, special and hypergeometric functions, multiple zeta values and polylogarithms,
and the η-function engine for weak-coupling Quantum Spectral Curve calculations. Every function has a help
record that people, editors and AI agents read the same way.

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
2 * x * f'(x^2)
>>> to_text(x**2 - y/2, "core")              # FacetIR Core
'(+ (^ x 2) (* -1/2 y))'
>>> parse("diff[x](sin(x)^2)")                # FacetIR Surface
2 * cos(x) * sin(x)
>>> from_mathematica("D[x^3 Sin[x], x]")       # Mathematica syntax as an option
x^3 * cos(x) + 3 * x^2 * sin(x)
>>> set_syntax("mathematica"); x**2*sin(pi*y)
x^2*Sin[Pi*y]
>>> set_syntax("facet")
>>> equivalent((x + 1)**2, x**2 + 2*x + 1), equivalent(sin(x)**2, 1 - cos(x)**2), equivalent(sqrt(x**2), x)
(True, True, False)
>>> u, a = symbols("u alpha")
>>> series((1 + I/(2*u))**a, u, oo, 2)
1 + 1/2 * I * alpha / u + (alpha / 8 - alpha^2 / 8) / u^2 + O(1 / u^3)
>>> series(gamma(x), x, 0, 1)
1 / x - EulerGamma + x * (pi^2 / 12 + EulerGamma^2 / 2) + O(x^2)
>>> limit((1 + 1/x)**x, x, oo), limit(sin(1/x), x, 0)
(exp(1), Indeterminate)
>>> run("Series[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, {x, 0, 2}]", "mathematica")
-1/30 - 29 * x^2 / 756 + O(x^3)
>>> integrate(x**2*exp(-x), x, 0, oo), integrate(log(x)/(1 + x**2), x, 0, 1)
(2, -Catalan)
>>> integrate(1/(x**3 + 1), x)
sqrt(3) * atan(sqrt(3) * (2 * x - 1) / 3) / 3 - log(x^2 - x + 1) / 6 + log(x + 1) / 3
>>> integrate(exp(-x**2), x)
sqrt(pi) * erf(x) / 2
>>> from wolfsymb.summation import closed_sum
>>> k = symbol("k")
>>> closed_sum(1/k**2, k, 1, oo)
pi^2 / 6
>>> simplify(sin(pi/12)), diff(sec(x), x)
((sqrt(6) - sqrt(2)) / 4, sec(x) * tan(x))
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

Help is part of the package: `help("integrate")` (or `?integrate` in `wolfsymb repl`) prints the usage card,
`help("Integrate")` finds the same record by its Mathematica name, and `explain("E_ARITY")` explains an error code.

## What is in this version

| Area | Status |
|---|---|
| Expression DAG | Immutable, hash-consed per context, sharded thread-safe interning, iterative destruction, address-free hashing |
| Numbers | Exact ℚ(i) (FLINT `fmpq` pairs); floats rejected |
| L0 normal form | Flattening, coefficient folding, term combination, canonical order, exponent rules valid on the principal branch, canonical radicals, exact values of trigonometric functions at simple rational multiples of π; see [semantics](docs_external/semantics.md#4-l0-the-normal-form-applied-by-every-constructor) |
| Operations | `substitute`, `replace`, `diff` (shared-graph, user-function derivatives), `expand` (budgeted), `together`/`cancel`/`fraction` (canonical over ℚ(i)), `factor`, `gcd_poly`, `coeff`, `degree`, `simplify`, `equivalent` (tri-state with witnesses; decides trigonometric identities) |
| Trigonometry | `trig_expand`, `trig_reduce`, `trig_to_exp`, `exp_to_trig`, `trig_simplify`; heads `sec`, `csc`, `cot`, `sech`, `csch`, `coth`; exact values at denominators 5, 8, 10, 12 in `simplify`; constants `pi`, `E`, `EulerGamma`, `Catalan` |
| Syntax | FacetIR Surface, Strict, Core and Object (read and write), LaTeX; Mathematica InputForm/FullForm (read and write) |
| Serialisation | Deterministic, schema-versioned CBOR with a validating, bounded decoder |
| Series | Lazy Taylor, Laurent, Puiseux and asymptotic (x → ∞) series. Exact symbolic coefficients with `log` terms; prefactors `x^α` and `exp(P)`, `SeriesSum` for mixed prefactors. Γ ε-expansions in γ_E and ζ values. FLINT fast path for high numeric orders |
| Limits | From the leading term of the lazy series, plus a sound bounded/oscillating analysis; results are a value, `oo`, `-oo`, `DirectedInfinity`, `zoo`, `Indeterminate` or `Unknown` |
| Derivatives | `diff`, `gradient`, `jacobian`, `hessian` on the shared graph; `derivatives_at` (Taylor mode); `Series.diff()` |
| Integration | Antiderivatives: rational functions by Lazard–Rioboo–Trager (C++) with real log/atan forms or `rootSum`, the Risch algorithm with a proof when no elementary antiderivative exists (`NonElementaryError`), special-function answers (erf, Ei, Si, Ci, Li₂, …), algebraic integrands with the torsion test, elliptic integrals in Legendre form; real and continuous forms. Definite integrals: Carlson reduction, residues, hyperlogarithms to MZVs, creative telescoping (incl. holonomic integrands), numerical identification as a labelled last resort; every result is checked numerically (certified Arb quadrature where it applies) before it is returned. See [integration and summation](docs_external/definite-integration.md) |
| Summation | Closed forms of polynomial, geometric, rational and hypergeometric sums (Gosper, Zeilberger with Hyper, the classical summation theorems), multisection with roots of unity, products |
| Special functions | Gamma, polygamma, zeta, erf, Bessel, Airy, exponential and trigonometric integrals, complete and incomplete elliptic integrals, Carlson's R-functions, Jacobi and Weierstrass functions; certified ball values |
| Hypergeometric functions | 0F1, 1F1, U, 2F1, pFq (and regularized forms) and Appell F1–F4: a cost-based evaluation planner with trust labels, contiguous shifts, poles and resonant limits, analytic continuation with monodromy, pFq at 1, Mellin–Barnes, ε-expansions to MZVs and HPLs, a fast FP64 batch path; see [hypergeometric functions](docs_external/hypergeometric.md) |
| Polynomial systems | F4 Gröbner bases (multi-modular over ℚ(i), over F_p, with parameters), FGLM, `solve` by rational univariate representation with certified real roots, parametric solutions |
| Kernel entry point | `run(text)` evaluates `series[x -> a](f)`, `lim[...]`, `expand(...)`, … and Mathematica's `Series`, `Limit`, `Normal`, `SeriesCoefficient`, `N` |
| Search and learning tools | `merge_terms`, `collect`, `apart`, `factor_terms`, `numerator`/`denominator`, form predicates, `leaf_count` (Mathematica semantics), stable `digest`, cheap `stats`/`poly_info`, path addressing, batched evaluation mod p, cooperative time limits; see [search tools](docs_external/search_tools.md) |
| Numerics | Ball arithmetic (`arb`) with automatic precision increase; certified quadrature |
| Polylogarithms | MZVs and Euler sums (Hölder convolution and Akhilesh's double tails in fixed point, chosen by predicted cost: ζ(3,5,3) to 10,000 digits in 0.3 s, all weight-12 MZVs at 100 digits in 57 ms), HPLs and Goncharov G anywhere in the plane (Taylor path continuation, x + i0 on cuts), certified balls; heads `hpl`, `mpl`; `wolfsymb.polylog`; nested harmonic sums at complex n with expansions at all integers and at infinity (`wolfsymb.harmonic_sums`); reduction to the Data Mine basis and integer-relation tools (`wolfsymb.relations`) |
| Commutative quotients | `quotient_ring`: reduced Gröbner bases over ℚ(i)(parameters), canonical normal forms with inverses, minimal polynomials, branch selection and certified series on a branch (Zhukovsky variables) |
| Noncommutative algebras | `algebra`: word rewriting (Aho–Corasick), exchange templates for indexed families, Ore generators (shift and derivative operators with rational coefficients), confluence check and bounded completion; built-in Weyl, Lie (PBW), Clifford, Grassmann, q-commuting, q-oscillator, shift, differential and Virasoro algebras |
| Tensors | Index spaces, slot symmetries, `canonicalize_indices`, multi-term identities (`tensor_reduce` with certificates), covariant derivatives, Riemann tensor, Levi-Civita symbols, invariant bases; component geometry (`Metric`: Christoffel symbols, curvature, Einstein tensor) |
| Multivariate series | `series_weighted`: truncation by weights, e.g. g² counted like 1/u |
| Scripts | `.ws` scripts in FacetIR syntax (`wolfsymb run`), modules, objects, checks; a converter from Mathematica notebooks and `.wl` code (`wolfsymb convert`) |
| Graphics | `wolfsymb.viz`: offline interactive 2D/3D figures, complex-analysis and proof views, publication export; see [graphics](docs_external/visualization.md) |
| Help, errors, agents | `help`, `info`, `names`, `search`, `options`, `guide`, `explain` in Python, scripts, the REPL and the CLI; structured error payloads with codes, hints and did-you-mean; message codes; VS Code extension; `wolfsymb mcp`, `describe-api`, `digest` for AI agents; see [help and errors](docs_external/help-and-errors.md) |
| Mathematica package | `mathematica/WolfSymb.wl`: 210 W-functions (`WIntegrate`, `WSum`, `WPlot`, …) in a persistent WolfSymb session; see [WolfSymb in Mathematica](docs_external/mathematica.md) |
| Abort and continue | `abort_scope` / `AbortController` and `abort()` in scripts stop a calculation and keep its context; see [abort and continuation](docs_external/abort-and-continue.md) |
| Parallelism | `set_threads(n)` for FLINT's parallel kernels (default min(hardware, 4)); output identical for any thread count |

## Performance

Measured against Mathematica 15 with the fair benchmark harness: five cold runs per task, WolfSymb in a fresh process per task, Mathematica caches cleared per run, and every output checked against Mathematica's (Apple M5 Max, medians):

- **Median speedup: 13.9x** over the 34 like-for-like tasks, with no output disagreements.
- By milestone, the median speedup is:
  - kernel: 11.1x;
  - series and derivatives: 63.6x;
  - algebras: 4.4x;
  - linear systems and code generation: 1.7x;
  - η-functions against the Mathematica prototype: 37.0x.
- Two sub-millisecond tasks are slower than Mathematica, both within the V1 limit of 2x: `groebner_cyclic4` at 0.8x (0.44 ms against 0.35 ms) and `minimal_polynomial_8` at 0.8x (0.54 ms against 0.43 ms).
- Gröbner bases (F4, multi-modular over ℚ): katsura-9 in 0.27 s against 71 s for Mathematica's `GroebnerBasis` and 102 s for Singular's `modStd`; `solve` with certified real roots is 1.6–8.5× faster than msolve's real solving on the standard systems (see [benchmarks](docs_external/benchmarks.md#gröbner-bases-and-polynomial-systems)).
- Integration: all 583 definite entries of Gradshteyn–Ryzhik 3.13–3.18 and all 298 indefinite entries of 2.58–2.62 in the internal corpus are solved, each answer checked by certified quadrature (Mathematica solved 9 of a 33-entry sample within 30 s); see [integration and summation](docs_external/definite-integration.md).
- Hypergeometric FP64 batch path: 1.56·10⁵ points/s on one thread (1.0·10⁶ on 18 cores) for 2F1 at random complex arguments, maximal relative error 7.7·10⁻¹⁴ against Arb, every point with an error estimate (see [fast batches](docs_external/hypergeometric-visual.md#the-fast-path)).

| Task | WolfSymb | Mathematica 15 | Speedup |
|---|---:|---:|---:|
| Fateman benchmark (f·(f+1), f = (1+x+y+z+t)^20) | 49.2 ms | 1.83 s | 37x |
| together of 50 rational functions | 5.27 ms | 87.9 ms | 17x |
| Series of exp(sin x) to order 1000 | 33.1 ms | 5.04 s | 152x |
| Series of (sin tan x − tan sin x)/x^7 to order 30 | 0.09 ms | 21.8 ms | 243x |
| (1 + i/2u)^α at u → ∞, 40 terms | 1.20 ms | 47.7 ms | 40x |
| Γ(1+ε)Γ(1−ε)²/Γ(1−2ε) to ε^8 | 3.95 ms | 255.1 ms | 65x |
| Inverse series (Lambert W) to order 200 | 15.6 ms | 38.10 s | 2,449x |
| Limit of (sin tan x − tan sin x)/x^7 | 0.09 ms | 7.50 ms | 83x |
| Zhukovsky: reduce (x⁺ + x⁻)^20 modulo the relations | 3.58 ms | 58.7 ms | 16x |
| Zhukovsky branch at large u, 40 terms | 0.76 ms | 20.42 s | 26,810x |
| Oscillator normal ordering of (a + a†)^30 | 39.5 ms | > 300 s | > 7,600x |
| PBW form of (e + f + h)^6 in U(sl₂) | 0.24 ms | 2.53 s | 10,615x |
| Virasoro mode products, (L₋₂+L₋₁+L₁+L₂)^6 | 10.4 ms | 34.60 s | 3,314x |
| η stuffle product of words of depth 4 and 5 | 0.73 ms | 50.8 ms | 70x |
| η shift by 3i | 19.0 ms | 1.27 s | 67x |
| Sparse linear system, 2000 unknowns | 0.94 s | 1.97 s | 2.1x |
| Dense linear system, 300 unknowns | 31.7 ms | 48.1 ms | 1.5x |
| Jacobian of 100 residuals in 100 unknowns | 0.55 ms | 0.61 ms | 1.1x |
| Gradient of one expression in 200 variables | 1.17 ms | 1.11 ms | 1.0x |
| Gröbner basis of cyclic-5 | 1.61 ms | 5.90 ms | 3.7x |

The very large ratios are algorithmic: lazy series against Mathematica's `Series`, the explicit root against Mathematica's complex square-root series, and native rewriting against pattern rules (Mathematica has no built-in noncommutative algebra, so those tasks are excluded from the like-for-like median). The full table, the protocol and the earlier SymPy and SymEngine comparison are in [docs_external/benchmarks.md](docs_external/benchmarks.md).

## Documentation

Start at the [documentation index](docs_external/index.md), which maps every topic to its page.

- [User guide](docs_external/user_guide.md): every capability with a short runnable example.
- [Numerical-method credits](docs_external/development/numerical-methods-credits.md): algorithm authors, research adaptations and library backends.
- [Function reference](docs_external/reference/index.md): one page per function with usage, options, details, executed examples, algorithms and credits, related functions; the same content is available at runtime through `help`.
- Guides: [integration and summation](docs_external/definite-integration.md), [hypergeometric functions](docs_external/hypergeometric.md), [graphics](docs_external/visualization.md), [help and errors](docs_external/help-and-errors.md), [the `wolfsymb` command](docs_external/cli.md), [Mathematica package](docs_external/mathematica.md), [AI agents](docs_external/agents.md), [abort and continuation](docs_external/abort-and-continue.md), [search tools](docs_external/search_tools.md), [builds](docs_external/builds.md).
- [Semantics](docs_external/semantics.md) is the precise contract (conventions, branch cuts, what L0 does); design decisions are in [docs_external/adr/](docs_external/adr/); [benchmarks](docs_external/benchmarks.md); runnable [examples](examples/).

## Interactive graphics

`wolfsymb.viz` (191 functions) and the script plotting builtins (`plot`, `plot3d`, `densityPlot`,
`contourPlot`, `parametricPlot`, `listPlot`, …) make immutable figures. Saved HTML is interactive and works
fully offline: sliders, pan/zoom, probes, source inspection and export; `.json` is the canonical spec and
`.svg`/`.pdf`/`.png` are vector or raster output. Families: scientific 2D plots (fields, contours, regions,
vector fields, statistics, maps, complex plots), 3D and advanced 3D (clipping, implicit surfaces, volumes,
streamlines), a complex-analysis laboratory (cuts, Riemann sheets, HPL/GPL continuation), algebra and proof
diagrams, composition (overlays, grids, insets, shared axes and controls) and large-data and publication
bundles. Browser plots are evaluated in float64 and are sampled evidence, not proofs; special functions go
through `sample_plot` (Arb point samples) or `enclosure_plot` (certified boxes).

```python
from wolfsymb import symbols, sin
from wolfsymb import viz
x, a = symbols("x a")
fig = viz.explore(sin(a*x), x=(-6, 6), parameters={a: viz.slider(.1, 4, value=1)})
fig.save("explore.html")          # or fig.show() to open it in the browser
```

Start at the [graphics guide](docs_external/visualization.md) (it maps every family to its guide and gallery)
and the [plotting reference](docs_external/reference/guide-visualization.md). In scripts,
`wolfsymb run --figures examples/graphics_script.ws` publishes every figure of a script.

## In Mathematica

`mathematica/WolfSymb.wl` loads WolfSymb as a Mathematica package: every `W`-function is the Mathematica
function of that name computed by WolfSymb (210 of them, generated from the converter's name table).

```wolfram
Get["mathematica/WolfSymb.wl"]
WIntegrate[x^2, {x, 0, 1}]                    (* 1/3 *)
WSum[1/k^2, {k, 1, Infinity}]                 (* Pi^2/6 *)
WMatrixExp[{{0, 1}, {-1, 0}}]                 (* {{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}} *)
WPlot[Sin[x], {x, 0, 2 Pi}]                   (* an offline interactive figure *)
WolfSymbHelp["Integrate"]                     (* the WolfSymb usage card *)
```

See [WolfSymb in Mathematica](docs_external/mathematica.md) for the session, errors and the full
Mathematica ↔ WolfSymb translation table.

## For AI agents

`wolfsymb mcp` is an MCP server (tools `search`, `spec`, `run`, `check`, `explain`), `wolfsymb describe-api`
writes the whole API as JSON (schema `wolfsymb-api/1`) and [docs_external/llms.txt](docs_external/llms.txt)
is a one-line-per-function digest. Errors are JSON payloads with a code, a hint and suggestions. See
[docs_external/agents.md](docs_external/agents.md).

## Build

Requirements: a C++20 compiler, CMake ≥ 3.24, FLINT 3 (`brew install flint`),
Python ≥ 3.10.

```sh
uv venv && uv pip install -e ".[test]"   # builds the nanobind module
pytest                                    # Python tests
cmake --preset release && cmake --build --preset release && ctest --preset release  # C++ tests
```

`just` lists the common tasks (`just test`, `just asan`, `just tsan`,
`just differential`, `just bench`).

Builds use the ignored `.build/` location; it can point to an external cache.
See [builds](docs_external/builds.md) for presets, the Mathematica library, regenerating the reference and
archived builds.

## Author

Nikolay Gromov

## Layout

```
cpp/core       errors, hashing
cpp/num        exact Q(i) numbers
cpp/expr       nodes, contexts, interning, L0 builders, canonical order, diff/substitute
cpp/poly       FLINT polynomial and rational-function kernels
cpp/series     lazy series engine, FLINT fast path, weighted truncation
cpp/groebner   F4 Gröbner bases, FGLM, rational univariate representation
cpp/linear     exact linear systems
cpp/algebra    quotient rings, noncommutative algebras
cpp/tensor     index canonicalisation, tensor identities
cpp/integrate  rational integration (Hermite reduction, Lazard–Rioboo–Trager)
cpp/holonomic  holonomic and Pfaffian systems (creative telescoping, certified transport)
cpp/hypergeom  hypergeometric and Appell heads, Arb numerics, derivative nodes, FP64 fast path
cpp/eta        η-function algebra
cpp/mzv        MZV reduction tables (Data Mine basis)
cpp/polylog    MZVs, Euler sums, HPLs and Goncharov polylogarithms
cpp/numeric    ball-arithmetic evaluation
cpp/codegen    C/CUDA code generation
cpp/tools      search and learning tools, simplify
cpp/io         FacetIR projections, Mathematica bridge, CBOR
bindings       nanobind module wolfsymb._core
python         the wolfsymb package (help index python/wolfsymb/_help.json)
mathematica    the Mathematica package WolfSymb.wl, WolfViz.wl and their tests
tools          reference builder, Mathematica package and VS Code grammar generators, vscode-ws extension
tests          Catch2 (cpp/), pytest (unit/, property/, fuzz/, golden/), differential/, benchmarks/
docs_external  user documentation: guides, the function reference, error pages, semantics.md, ADRs
```
