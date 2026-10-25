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
| Polylogarithms | MZVs and Euler sums (Hölder convolution and Akhilesh's double tails in fixed point, chosen by predicted cost: ζ(3,5,3) to 10,000 digits in 0.3 s, all weight-12 MZVs at 100 digits in 57 ms), HPLs and Goncharov G anywhere in the plane (Taylor path continuation, x + i0 on cuts), certified balls; heads `hpl`, `mpl`; `wolfsymb.polylog` |
| Commutative quotients | `quotient_ring`: reduced Gröbner bases over ℚ(i)(parameters), canonical normal forms with inverses, minimal polynomials, branch selection and certified series on a branch (Zhukovsky variables) |
| Noncommutative algebras | `algebra`: word rewriting (Aho–Corasick), exchange templates for indexed families, Ore generators (shift and derivative operators with rational coefficients), confluence check and bounded completion; built-in Weyl, Lie (PBW), Clifford, Grassmann, q-commuting, q-oscillator, shift, differential and Virasoro algebras |
| Multivariate series | `series_weighted`: truncation by weights, e.g. g² counted like 1/u |
| Parallelism | `set_threads(n)` for FLINT's parallel kernels (default min(hardware, 4)); output identical for any thread count |

Guides: [user guide](docs_external/user_guide.md), [semantics](docs_external/semantics.md) (the contract), [benchmarks](docs_external/benchmarks.md), [search tools](docs_external/search_tools.md); runnable [examples](examples/). The contract is `docs_external/semantics.md`;
design decisions are in `docs_external/adr/`.

## Performance

Measured against Mathematica 15 with the fair benchmark harness: five cold runs per task, WolfSymb in a fresh process per task, Mathematica caches cleared per run, and every output checked against Mathematica's (Apple M5 Max, medians):

- **Median speedup: 13.9x** over the 34 like-for-like tasks, with no output disagreements.
- By milestone, the median speedup is:
  - kernel: 11.1x;
  - series and derivatives: 63.6x;
  - algebras: 4.4x;
  - linear systems and code generation: 1.7x;
  - η-functions against the Mathematica prototype: 37.0x.
- Gröbner bases (F4, multi-modular over Q): katsura-9 in 0.41 s against 71 s for Mathematica's `GroebnerBasis` and 102 s for Singular's `modStd`; `solve` (rational univariate representation, certified real roots) is 1.4–7× faster than msolve on the standard benchmarks (see [benchmarks](docs_external/benchmarks.md#gröbner-bases-and-polynomial-systems)).
- Two tasks are slower than Mathematica, both within the V1 limit of 2x: `gradient_reverse_200` at 0.88x and `groebner_cyclic4` at 0.82x (0.42 ms against 0.35 ms).

| Task | WolfSymb | Mathematica 15 | Speedup |
|---|---:|---:|---:|
| Fateman benchmark (f·(f+1), f = (1+x+y+z+t)^20) | 55.1 ms | 1.83 s | 33x |
| together of 50 rational functions | 6.36 ms | 87.9 ms | 14x |
| Series of exp(sin x) to order 1000 | 45.5 ms | 5.04 s | 111x |
| Series of (sin tan x − tan sin x)/x^7 to order 30 | 0.10 ms | 21.8 ms | 214x |
| (1 + i/2u)^α at u → ∞, 40 terms | 1.55 ms | 47.7 ms | 31x |
| Γ(1+ε)Γ(1−ε)²/Γ(1−2ε) to ε^8 | 5.10 ms | 255.1 ms | 50x |
| Inverse series (Lambert W) to order 200 | 19.2 ms | 38.10 s | 1,989x |
| Limit of (sin tan x − tan sin x)/x^7 | 0.08 ms | 7.50 ms | 92x |
| Zhukovsky: reduce (x⁺ + x⁻)^20 modulo the relations | 4.41 ms | 58.7 ms | 13x |
| Zhukovsky branch at large u, 40 terms | 0.99 ms | 20.42 s | 20,720x |
| Oscillator normal ordering of (a + a†)^30 | 44.9 ms | > 300 s | > 6,680x |
| PBW form of (e + f + h)^6 in U(sl₂) | 0.31 ms | 2.53 s | 8,169x |
| Virasoro mode products, (L₋₂+L₋₁+L₁+L₂)^6 | 13.0 ms | 34.60 s | 2,655x |
| η stuffle product of words of depth 4 and 5 | 0.75 ms | 50.8 ms | 67x |
| η shift by 3i | 46.4 ms | 1.27 s | 27x |
| Sparse linear system, 2000 unknowns | 1.15 s | 1.97 s | 1.7x |
| Dense linear system, 300 unknowns | 37.9 ms | 48.1 ms | 1.3x |
| Jacobian of 100 residuals in 100 unknowns | 0.53 ms | 0.61 ms | 1.1x |
| Gradient of one expression in 200 variables | 1.26 ms | 1.11 ms | 0.9x |
| Gröbner basis of cyclic-5 | 1.56 ms | 5.90 ms | 3.8x |

The very large ratios are algorithmic: lazy series against Mathematica's `Series`, the explicit root against Mathematica's complex square-root series, and native rewriting against pattern rules (Mathematica has no built-in noncommutative algebra, so those tasks are excluded from the like-for-like median). The full table, the protocol and the earlier SymPy and SymEngine comparison are in [docs_external/benchmarks.md](docs_external/benchmarks.md).

## Documentation

- [Function reference](docs_external/reference/index.md): one page per function with usage, details, definition, executed examples, algorithms and credits, related functions.
- [User guide](docs_external/user_guide.md) and [semantics](docs_external/semantics.md) (the precise contract).

## Interactive graphics

`wolfsymb.viz` provides portable 2D and 3D plots with browser-side sliders, pan/zoom,
source inspection, immutable 2D graphics primitives, offline HTML and vector math labels. No kernel is needed
once an HTML figure is created. See the [graphics guide](docs_external/visualization.md)
and [runnable gallery](examples/visual_system.py) for supported functions,
export dependencies and current limits. The [primitive gallery](examples/graphics_primitives.py)
and [composition gallery](examples/graphics_composition.py) cover primitives,
overlays, nested grids, insets, shared controls/axes and vector legends/colorbars.
The [ten-stage roadmap](docs_external/visualization-roadmap.md) records completed
Stages 1–10 and their supported interfaces and limits. The [scientific 2D guide](docs_external/visualization-2d.md) and [58-panel gallery](examples/graphics_2d.py) cover density, contours, complex views, fields, statistics and supplied spatial data.
The [local interaction guide](docs_external/visualization-interaction.md) and
[interaction gallery](examples/graphics_interaction.py) cover bounded selectors, draggable
locators, pinned probes, linked row selection, playback, undo/replay and cancellable workers.
The [3D guide](docs_external/visualization-3d.md) and [3D gallery](examples/graphics_3d.py) cover
surfaces, parametric curves and surfaces, meshes, primitives, cameras and picking.
3D views include configurable colored lighting and screen-width curves, with
fast label projection during orbit/pan/zoom and settled collision routing.
The [advanced 3D guide](docs_external/visualization-advanced3d.md) and
[advanced gallery](examples/graphics_advanced3d.py) cover clipping and sections,
implicit surfaces, scalar slices, vector fields, streamlines, volumes and shared scales.
The [complex-analysis guide](docs_external/visualization-complex.md) and
[complex gallery](examples/graphics_complex.py) add editable paths/cuts, optional interactive 3D Riemann sheet views, log/power sheets,
linked value views, numerical zero/pole estimates and offline core-seeded HPL/GPL continuation.
The [algebra/proof guide](docs_external/visualization-algebra.md) and
[algebra gallery](examples/graphics_algebra.py) cover shared expression DAGs, typed tensor ports,
rewrite comparisons, core-checked tensor certificate records and native strategy timelines.
Stage 3's [2D coverage contract](docs_external/visualization-stage3.md) and
[core-agent handoff](docs_external/upstream-graphics-stage3-tasks.md) track the
expanded plot families and missing mathematical interfaces separately.

```python
from wolfsymb import symbols, sin
from wolfsymb import viz
x, a = symbols("x a")
viz.explore(sin(a*x), x=(-6, 6),
            parameters={a: viz.slider(.1, 4, value=1)}).show()
```

## In Mathematica

`mathematica/WolfSymb.wl` loads WolfSymb as a Mathematica package: every `W`-function is the Mathematica
function of that name computed by WolfSymb (188 of them, generated from the converter's name table).

```wolfram
Get["mathematica/WolfSymb.wl"]
WIntegrate[x^2, {x, 0, 1}]                    (* 1/3 *)
WSum[1/k^2, {k, 1, Infinity}]                 (* Pi^2/6 *)
WMatrixExp[{{0, 1}, {-1, 0}}]                 (* {{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}} *)
WPlot[Sin[x], {x, 0, 2 Pi}]                   (* an offline interactive figure *)
```

See [WolfSymb in Mathematica](docs_external/mathematica.md) for the session, errors and the full
Mathematica ↔ WolfSymb translation table. For agents: `wolfsymb mcp`, `wolfsymb describe-api` and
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
See [build locations and archived builds](docs_external/builds.md).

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
cpp/polylog   MZVs, Euler sums, HPLs and Goncharov polylogarithms
bindings      nanobind module wolfsymb._core
python        the wolfsymb package
tests         Catch2 (cpp/), pytest (unit/, property/, fuzz/, golden/), differential/, benchmarks/
reference     Mathematica prototype and reference outputs (to be added)
docs_external semantics.md (the contract) and ADRs
```

The [scale and release guide](docs_external/visualization-release.md) covers
packed data, core numeric services, optional WASM, notebook output and reproducible
publication. Core scripts can generate plots directly; run
`wolfsymb run --figures examples/graphics_script.ws` for a portable gallery.


A calculation can be aborted while retaining its context using `abort_scope` / `AbortController`, or `abort()` in a script. See [abort and continuation](docs_external/abort-and-continue.md).
