# WolfSymb documentation index

Every topic and the page that covers it. Guides explain a task with runnable examples; the
[function reference](reference/index.md) has one page per function (the same records answer `help(...)`
in Python, scripts, the REPL, the CLI, VS Code, the Mathematica package and the MCP server).

## Start here

| Topic | Page |
|---|---|
| Overview, feature table, performance | [README](../README.md) |
| Every capability with a short runnable example | [User guide](user_guide.md) |
| One page per function, by area or alphabetically | [Function reference](reference/index.md) |
| The precise contract: L0, branch cuts, conventions, trust, errors | [Semantics](semantics.md) |
| Installing, building, testing, regenerating generated files | [Builds](builds.md) |

## Mathematics

| Topic | Guide | Reference |
|---|---|---|
| Expressions, contexts, syntax (FacetIR, Mathematica), serialisation | [User guide: expressions](user_guide.md#expressions), [semantics §1–§4, §6–§7](semantics.md) | [core](reference/guide-core.md) |
| Polynomials, rational functions, factorisation, `simplify` | [User guide](user_guide.md#expressions), [search tools](search_tools.md) | [polynomials](reference/guide-polynomials.md) |
| Derivatives, series, asymptotics, limits | [User guide: calculus](user_guide.md#calculus-derivatives-series-and-limits), [semantics §5.1](semantics.md#51-series-asymptotics-and-limits) | [calculus](reference/guide-calculus.md) |
| Trigonometric identities, exact values, sec/csc/cot | [User guide: trigonometry](user_guide.md#trigonometry-and-exact-values), [L0 or simplify](semantics.md#4-l0-the-normal-form-applied-by-every-constructor) | [trigonometry](reference/guide-trigonometry.md) |
| Integration: antiderivatives, definite integrals, elliptic integrals, refusals | [Integration and summation](definite-integration.md), [conventions](semantics.md#59-integration-and-summation) | [integration](reference/guide-integration.md), [derivations](reference/guide-derivations.md) |
| Summation: closed forms, Gosper, Zeilberger, multisection | [Sums and products](definite-integration.md#sums-and-products) | [integration](reference/guide-integration.md) |
| Special functions (Gamma, zeta, erf, Bessel, Airy, elliptic, Carlson, Jacobi, Weierstrass) | [User guide: special functions](user_guide.md#special-functions) | [calculus](reference/guide-calculus.md), [integration](reference/guide-integration.md) |
| Hypergeometric functions: heads, planner, shifts and poles, continuation, pFq at 1, Mellin–Barnes, ε-expansions, Appell | [Hypergeometric functions](hypergeometric.md), [conventions](semantics.md#510-hypergeometric-functions) | [hypergeometric](reference/guide-hypergeometric.md), [symbolic](reference/guide-hypergeometric-symbolic.md), [continuation](reference/guide-hypergeometric-continuation.md), [multivariate](reference/guide-hypergeometric-multivariate.md) |
| Hypergeometric fast FP64 batches and plots | [Fast batches, plots and visual analysis](hypergeometric-visual.md) | [visual](reference/guide-hypergeometric-visual.md) |
| Linear systems, Gröbner bases, `solve` | [User guide](user_guide.md#polynomial-systems), [semantics §5.3, §5.6](semantics.md#53-commutative-quotient-rings) | [polynomials](reference/guide-polynomials.md) |
| Quotient rings (Zhukovsky variables), noncommutative algebras | [User guide](user_guide.md#commutative-quotients-zhukovsky-variables), [semantics §5.3–§5.4](semantics.md#54-noncommutative-algebras) | [algebras](reference/guide-algebras.md) |
| Indexed tensors, metrics and curvature | [User guide: tensors](user_guide.md#indexed-tensors) | [tensors](reference/guide-tensors.md), [geometry](reference/guide-geometry.md) |
| η-functions, MZVs, Euler sums, HPLs, Goncharov G, integer relations | [User guide: η-functions](user_guide.md#η-functions-weak-coupling-qsc), [η conventions, packets and error codes](eta-conventions.md), [semantics: η and polylogs](semantics.md#η-functions-and-multiple-zeta-values-eta-1) | [η-functions and zeta values](reference/guide-eta-zeta.md) |
| Multiloop Feynman integrals: IBP reduction, symbol calculus, intersection numbers, canonical differential equations | [Multiloop guide](reference/guide-multiloop.md) (credits on each page) | [ibp](reference/ibp.Family.reduce.md), [symbols](reference/symbol_calculus.symbol_of.md), [intersection](reference/intersection.intersection_number.md), [DEs](reference/feynman_de.solve_canonical.md) |
| Numerics (ball arithmetic), code generation | [User guide](user_guide.md#numerics-and-code-generation), [semantics §5.7](semantics.md#57-code-generation-and-batch-evaluation) | [calculus](reference/guide-calculus.md), [polynomials](reference/guide-polynomials.md) |
| Search and learning tools (measures, actions, budgets) | [Search tools](search_tools.md) | [core](reference/guide-core.md) |

## Scripts, tools and interfaces

| Topic | Page |
|---|---|
| `.ws` scripts: language, lists, mathematics, physics derivations | [User guide: derivations](user_guide.md#derivations-odes-metrics-and-scripts); reference guides [scripts](reference/guide-scripts.md), [language](reference/guide-script-language.md), [lists](reference/guide-script-lists.md), [mathematics](reference/guide-script-math.md) |
| The `wolfsymb` command: `run`, `check`, `repl`, `help`, `explain`, `convert`, `mathematica-server`, `describe-api`, `digest`, `mcp` | [The `wolfsymb` command](cli.md) |
| Help in Python, scripts, the REPL (`?`, `??`), the CLI, notebooks, VS Code and WFolio | [Help, errors and messages](help-and-errors.md#finding-and-reading-help) |
| Error payloads, error codes, messages (warnings) and how to silence them | [Help, errors and messages](help-and-errors.md), [error and message codes](errors/index.md) |
| Aborting a calculation and continuing in the same context | [Abort and continuation](abort-and-continue.md) |
| Mathematica package: W-functions, session, long calls (progress, where, status file, profile), transferring definitions, translation table | [WolfSymb in Mathematica](mathematica.md) |
| Data files: JSON, JSON Lines, CBOR, MessagePack (read, write, stream; exact numbers) and the plan for CSV, NPY, HDF5, Parquet, ... | [Data import and export](reference/guide-data-io.md), [plan](development/data-io-plan.md) |
| Converting Mathematica notebooks and code to scripts | [User guide](user_guide.md#derivations-odes-metrics-and-scripts), [CLI: convert](cli.md#convert) |
| AI agents: MCP server, `describe-api`, digest, error recovery | [WolfSymb for AI agents](agents.md), [llms.txt](llms.txt) |
| VS Code extension for `.ws` (hover, completion, diagnostics, Run) | [Help, errors and messages](help-and-errors.md#finding-and-reading-help), [builds](builds.md) |
| SymPy and FORM interchange | [User guide](user_guide.md#sympy-and-form), [semantics](semantics.md#interchange-with-sympy-and-form) |
| Budgets, time limits, threads | [User guide](user_guide.md#budgets-threads-and-aborting), [search tools](search_tools.md#budgets-and-interruption) |

## Graphics

| Topic | Page |
|---|---|
| Overview, supported mathematics, export, where to find each family | [Web-first graphics](visualization.md) |
| Scientific 2D plots: fields, contours, complex views, statistics, maps | [Scientific 2D graphics](visualization-2d.md) |
| Selectors, locators, probes, linked selection, playback | [Local interaction](visualization-interaction.md) |
| Surfaces, parametric curves and surfaces, meshes, cameras | [Core 3D graphics](visualization-3d.md) |
| Clipping, implicit surfaces, slices, vector fields, volumes | [Advanced 3D](visualization-advanced3d.md) |
| Branch cuts, paths, Riemann sheets, HPL/GPL continuation | [Complex analysis](visualization-complex.md) |
| Expression DAGs, tensor networks, rewrites, proof histories | [Algebra and proofs](visualization-algebra.md) |
| Large data, core numeric services, notebooks, publication | [Scale and publication](visualization-release.md) |
| Plotting reference (191 `viz` functions and the script builtins) | [Visualization reference](reference/guide-visualization.md) |
| History: the ten stages and the Stage 3 acceptance record | [Roadmap](visualization-roadmap.md), [Stage 3](visualization-stage3.md) |

## Performance and design

| Topic | Page |
|---|---|
| Benchmarks against Mathematica, SymPy, SymEngine, msolve, Singular, FORM, HPL | [Benchmarks](benchmarks.md) |
| Hypergeometric benchmarks H-B01…H-B18 | [Hypergeometric functions §11](hypergeometric.md#11-benchmarks-h-b01--h-b18) |
| Design decisions | [ADR-001 kernel](adr/ADR-001-core.md), [ADR-002 licence](adr/ADR-002-licence.md), [ADR-003 L0](adr/ADR-003-l0-rules.md), [ADR-004 syntax](adr/ADR-004-syntax.md), [ADR-005 algebras](adr/ADR-005-algebras.md), [VIS-001 graphics](adr/visual-system-001.md) |

## Work-stream notes

These pages record plans and hand-offs between work streams; they are kept for reference and are not user
guides: [visual system plan](visual_system_plan_v1.md) (a design proposal),
[graphics Stage 3 core tasks](upstream-graphics-stage3-tasks.md),
[graphics Stage 8 core tasks](upstream-graphics-stage8-tasks.md),
[WFolio native driver request](upstream-wfolio-native-driver.md),
[WFolio series compatibility note](upstream-wfolio-series-compatibility.md).

## Live calculation output

[Live canvases](live-calculations.md) provide bounded progress, metrics, curves
and figure snapshots, with a read-only Wolfbook watcher. [Persistent browser controls and owned runs](live-widgets.md) are available in N2;
native Wolfbook control integration remains separate.
