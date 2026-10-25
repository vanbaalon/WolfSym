# Core-agent handoff: mathematical support for graphics Stage 3

Requested by the user. Written 24 October 2026 by the graphics agent.
Status: core implementations verified and integrated below; original audit findings are retained as dated history.


## Stage 9 integration update

Core `evaluate_batch`, compiled C batch evaluation and `evaluate_box` are now
integrated through `viz.sample_plot` / `viz.enclosure_plot`. They preserve fixed
source points/boxes, per-item status, certification and precision. These are
implemented dependencies, not outstanding core requests. Native special
functions can be exported as prepared samples even where no browser lowering
exists. See [visualization-release.md](visualization-release.md).

## Current verification after core implementation

The original audit predates these implemented core changes and must not be read
as the current missing-function list:

| Core evidence | Graphics integration |
|---|---|
| 50a3bc4 — GFX-CORE-001 | Typed projections, modulus, phase and atan2 lower through native heads; browser values checked against Arb on both sides of cuts. |
| b7f1f40 — GFX-CORE-002 | Regions/masks accept native predicates and logic; piecewise lowers to lazy local selects. Compatibility viz.Condition constructs native predicates first. |
| 5f3beab — GFX-CORE-004 | Native domain/branch/trust/evaluator metadata travel in programs; viz.function_support() adds browser_float64. |

Gamma already exists in the core; its browser lowering is unavailable. The
compiler distinguishes those facts. Logical masks use Kleene false/true
dominance and lazy selects. Complex equality supports C×C; ordering is real-only.

Native floor/ceil/sign/min/max are also implemented in the working tree and
integrated with the browser compiler. Values at negative, zero and positive
inputs are checked against native Arb results; sampled floor/ceil/sign curves
split at discontinuities. The remaining structured batch-status API, genuine
set-valued evaluation and requested extra special-function spellings were not
observed in the current namespace. Existing codegen batches and Arb balls
already provide native numerical services; they are not missing.

Current evidence: visualization-core-integration.json. The original
core-api-audit.json is historical and must not override the current catalogue.


The graphics agent owns Stage 3 plotting and browser interaction. The agent
working on the core can take the core tasks below independently, updating the
status table and attaching tests. This handoff is via repository Markdown;
it does not require another chat, external message or a new agent process.

Plot-family coverage is specified in
[visualization-stage3.md](visualization-stage3.md). In particular, density,
contour, implicit/region, vector/stream and basic complex plots are Stage 3 work.

## Ownership and integration rules

- Keep mathematical expression identity, assumptions, evaluation conventions
  and supported-function semantics in the core.
- Keep sampling, marching/contour extraction, triangulation for rendering,
  stream integration, density estimation, binning, color mapping, axes,
  labels, camera behavior and browser numerical execution in graphics.
- Reuse existing core evaluators and code generation. Do not add a second
  symbolic AST, replace the exact kernel, or implement GUI/plot constructors
  in the core to satisfy this handoff.
- Ordinary interactive plots must run offline after creation. An optional host
  evaluator or native compiled library is not a browser evaluator. Never mark
  a function kernel-independent solely because C or Arb evaluates it.
- Names and signatures proposed here are negotiable; the mathematical contract,
  stable head identity, serialization and executable acceptance tests matter.
  Coordinate changes in this file before changing an already-used contract.

## Historical audit before core implementation

Source and installed development API were inspected and smoke-probed on the
date above. Concurrent core development may change this inventory; recheck it
before starting a ticket. See the reproducible probe below.

| Existing capability | Evidence / integration consequence |
|---|---|
| Exact complex constants and arithmetic | `I`, Gaussian-rational number support and complex arithmetic already exist. `sqrt(-1)` and `exp(I)` evaluate through Arb. Do not request complex-number infrastructure from scratch. |
| Complex ball evaluation | `python/wolfsymb/api.py: evaluate(..., backend='arb')`, `Ball`; `cpp/numeric/eval.hpp/.cpp`. Complex `log(-1)`, `sqrt(-1)`, `exp(I)` and `Gamma(1/2)` succeeded with certified point-result balls in the probe. |
| Elementary and several special functions | Public Gamma, zeta, polygamma, HPL/MPL/eta and their numerical implementations already exist. Some functions have restricted domains or side conventions; preserve those limitations. |
| Complex projections in the host evaluator | `cpp/numeric/eval.cpp` recognizes generic one-argument heads named `re`, `im`, `conjugate`, `abs`. Generic `re(1+2I)`, `im(1+2I)` and `abs(3+4I)` evaluated correctly. These are not equivalent to a complete typed public API. |
| Fast native batch evaluation | `python/wolfsymb/codegen.py` already supplies `compile(outputs, inputs, complex=True/False, jacobian=...)`; `tests/unit/test_codegen.py` exercises real/complex batches and Jacobians. Do not duplicate this service. |
| Symbolic differential operators | `diff`, `gradient`, `jacobian`, `hessian` exist. Reuse them for vector-field/phase-portrait preparation where appropriate. |
| Algebraic solving / root services | `python/wolfsymb/solve.py` and `cpp/numeric/roots.cpp` already provide algebraic solution/root machinery, including certified numeric roots in supported cases. A new generic plotting root solver is not requested here. |
| Capability discovery and budgets | `api.capabilities()`, resource budgets and cooperative interruption exist. Extend their granularity as needed, rather than replacing them. A cooperative budget is not a hard interrupt guarantee for every native call. |

## Historical gaps at the initial audit

At audit time, the public `wolfsymb` namespace did not expose `re`, `im`,
`conjugate`, `abs`, `arg`, `atan2`, `floor`, `ceil`, `sign`, `min`, `max`,
`piecewise`, `erf`, `besselj` or `airy_ai`. Absence of one spelling alone does
not prove the absence of every possible internal representation; the tickets
specify the public typed contract we need.

Generic `arg(1+I)` failed host Arb evaluation with
`UnsupportedDomainError: evaluate: no numerical value for 'arg'`.
The inspected builtin catalogue in `cpp/expr/expr.hpp` lacks typed projection,
argument/atan2, predicate and piecewise entries.

The current graphics compiler is deliberately much narrower:
`python/wolfsymb/viz/compiler.py` and `graphics/src/engine.ts` support real
float64 elementary programs. In the smoke probe, a complex constant failed
real conversion; generic `re` and Gamma were rejected as lacking a kernel-free
evaluator. **These compiler/runtime restrictions are graphics work**, not proof
that complex numbers or Gamma are missing from the core.

## Task register

| ID | Priority | Core deliverable | Stage 3 dependency | Status |
|---|---|---|---|---|
| GFX-CORE-001 | P0 | Typed public complex projections, modulus, phase and atan2 | Native symbolic component/phase expressions; useful complex plots can still derive components locally | Core implemented; integrated in graphics |
| GFX-CORE-002 | P0 | Typed predicates, Boolean combinations and lazy piecewise expressions | Symbolic region masks and piecewise/discontinuous functions | Core implemented; native predicates/piecewise integrated |
| GFX-CORE-003 | P1 | Typed real scalar helpers for discontinuous/clamped fields | Rich analytic discrete/scalar plots; explicit numerical data remains usable | Core implemented in working tree; helpers integrated and tested |
| GFX-CORE-004 | P1 | Per-function semantic and evaluator capability metadata | Reliable compiler support/error messages and function coverage | Core implemented; catalogue consumed by graphics |
| GFX-CORE-005 | P1 | Structured point-batch status and optional Arb batch interface | Optional high-precision/special-function preparation; not required for ordinary offline updates | Open |
| GFX-CORE-006 | P1 | Conservative domain/branch metadata adapter | Domain masks and honest principal-branch complex views | Partial: catalogue descriptions integrated; structured guard adapter not observed |
| GFX-CORE-007 | P2 | Genuine set-valued interval/box evaluation interface | Later certified refinement; not required to label sampled Stage 3 geometry honestly | Open |
| GFX-CORE-008 | P2 | Missing special-function families and capability fixtures | Expanded function coverage; separate from plot-family completion | Open |

P0 means the first core integration contract to agree, not permission to stop
all graphics progress. Priorities are for this subsystem; the core agent can
record scheduling constraints without silently changing the graphics contract.

## GFX-CORE-001: typed complex component and phase expressions

Requested public operations: `re(z)`, `im(z)`, `conjugate(z)`, `abs(z)` (or
`modulus(z)` with an explicit alias), `arg(z)` and real `atan2(y, x)`.

Promote/standardize existing projection behavior using stable typed identities,
not accidental matching of arbitrary user-function names. Preserve context,
free symbols, assumptions, expression digests, serialization and LaTeX output.
Specify principal argument range, negative-real-axis boundary behavior,
signed-zero policy and the undefined phase at zero. Specify atan2 argument
order explicitly as `(y, x)` if that proposed signature is adopted.

Required tests:

- Exact `re(3+4I)=3`, `im(3+4I)=4`, conjugation and modulus `abs(3+4I)=5`.
- `arg(I)=pi/2`, quadrants of `atan2`, negative-real-axis limits and a typed
  undefined/nonfinite status for `arg(0)`; do not silently make its phase zero.
- Symbolic expressions survive CBOR/text round trips, substitution and digest
  checks, with distinct native symbol assumptions preserved.
- Arb evaluation and supported real/complex native-code paths agree on regular
  points. Backends that lack an operation report unsupported explicitly.
- Conjugation and Re/Im/modulus are not treated as holomorphic functions of an
  unconstrained complex variable. Define derivative rules under real-variable
  assumptions or retain an explicit unevaluated/unsupported derivative.

The browser float64 complex interpreter and projection/color display remain
graphics-owned. Provide semantic fixtures it can use as an oracle.

## GFX-CORE-002: predicates and lazy piecewise expressions

Provide a public typed construction path for equality/inequality predicates,
Boolean `and/or/not`, and `piecewise([(value, condition), ...], default=...)`.
Use explicit constructors if Python operators already mean structural equality
or have incompatible truth semantics. Do not repurpose `Expr.__eq__` silently.

Define the ordering of real quantities, rejection of ordering general complex
values, unknown symbolic truth, boundary inclusion and unsupported predicates.
Conditions need typed serializable identities; source strings are not an
execution format. Piecewise evaluation must select branches lazily.

Required tests:

- Half-plane, disk and annulus predicates over two real variables, including
  strict/non-strict boundaries and nested Boolean combinations.
- A piecewise function that is `0` for `x<=0` and `log(x)` for `x>0` evaluates
  its first branch at zero/negative x without evaluating an invalid logarithm.
- Unknown conditions remain unknown; they must not be converted to Python
  truth or treated as false silently. NaN/nonfinite comparison policy is explicit.
- Substitution, free-symbol analysis, text/CBOR serialization and math labels
  preserve branch order, default policy and condition identity.
- Advertise supported predicate/piecewise evaluation per backend. Certified
  interval predicates may return unknown when a box straddles a boundary.

Region meshing, masks, hatching and contour extraction remain graphics work.

## GFX-CORE-003: real scalar helpers

Standardize typed `floor`, `ceil`, `truncate`, `sign`, `min`, `max`, a documented
rounding operation, fractional part and clamp (or documented typed composition).
Treat a unit-step helper as a documented convention, including its value at
zero. Do not conflate real sign with complex phase.

Required tests: negative inputs, exact integers/rationals, half-integer rounding
ties, nonfinite inputs, unsupported complex arguments, symbolic round trips,
and discontinuity metadata. Differentiate a discrete step from an interpolated
line. Browser execution of these small real operations is graphics-owned.

## GFX-CORE-004: granular numeric capability metadata

Extend existing capability discovery with a machine-readable function catalogue:
stable identity, arity, input/output domain, parameter roles, supported core
evaluators, branch convention, precision/trust limitations and explicitly
unsupported combinations. The graphics layer will publish its own browser
support table against those identities; the core must not guess browser support.

Examples that the catalogue must distinguish:

- Elementary complex operations supported by Arb and complex C code generation.
- Gamma supported by Arb and real C code generation; complex C support must
  reflect actual implementation, rather than being inferred from Arb support.
- HPL/MPL support through existing numerical services and their branch/side
  limitations; that does not imply portable browser execution.
- A declared unknown function is a valid symbolic object but has no numerical
  implementation. A known unsupported operation must never lower to JS `eval`
  or disappear from a source expression.

Expose the catalogue through a stable Python value/JSON-compatible dictionary
and test it against implemented evaluator dispatches. Reuse existing DAG access;
no browser-specific renderer or duplicate expression compiler is requested.

## GFX-CORE-005: structured batches and optional Arb evaluation

Audit and extend `wolfsymb.codegen.compile` before adding another batch API.
For host-side field preparation, we need multiple variables and outputs,
real/complex values, per-point/per-output validity/status, and bounded chunks.
For arbitrary-precision work, add a batch wrapper over existing Arb evaluation
without changing its mathematical semantics.

Return distinguishable finite, domain-invalid, nonfinite, unsupported,
precision-exhausted and cancelled outcomes. One pole should not discard every
otherwise valid point in a batch. State whether cancellation is cooperative and
which native calls cannot be interrupted. Preserve existing `certified=False`
results for evaluators that only estimate a tail.

Tests: a regular 2D field with several outputs; a grid crossing a pole/cut;
real/complex values; mixed per-point success/failure; shared subexpression
reuse; bounded memory; cancellation/partial-result status; comparison with
existing scalar `evaluate(..., backend='arb')` on regular points.

An offline document can embed returned data, with its finite sampled domain
and trust metadata. That alone cannot support fresh arbitrary pan/zoom or
parameter recomputation for an unsupported browser function. Graphics will
either supply a local evaluator, keep the data domain explicit, or report that
the requested resampling capability is unavailable.

## GFX-CORE-006: domain and branch metadata adapter

Provide a conservative structured view of known domain restrictions and branch
conventions of the retained expression: denominators, real-log/sqrt constraints,
typed predicates, known cuts/branch points where supported, assumptions and
unknown/unresolved restrictions. An adapter over existing analysis is sufficient.

Tests: `1/(x-y)`, real `log(x)`, principal complex `log(z)`/`sqrt(z)`, and an
existing HPL/MPL example with its actual side convention. Supply known versus
candidate versus unknown provenance. Boundary crossing must not silently choose
a different sheet. Explicit cuts can be rendered in Stage 3; continuation and
sheet tracking are Stage 7.

Do not claim that an analysis recovers analytic restrictions discarded before
the retained expression was built. Declared exclusions and original-source
provenance remain necessary after cancellation.

## GFX-CORE-007: optional true interval/box evaluation

This is a later numerical-service task. The existing `Ball` encloses a computed
point value; a point-result ball is not an enclosure of a whole x/y rectangle.
If input-box evaluation is exposed, distinguish it explicitly from point input.

Return certified/unknown/unresolved status, outward bounds and assumptions.
Tests must cover polynomial boxes, denominator-zero crossings, complex cuts,
dependency overestimation and resource exhaustion. A contour sign check at
four corner points does not certify that no component exists inside the cell.
No general topology guarantee is requested from a sampled Stage 3 contour plot.

## GFX-CORE-008: special-function expansion

Do not reimplement Gamma, zeta, polygamma or existing polylog functions just to
make a checklist longer. Audit/add missing typed families such as erf/erfc,
Bessel J/Y/I/K, Airy Ai/Bi, elliptic K/E and exponential integral where useful.
Agree names and branch conventions with the existing function catalogue.

Each added family needs symbolic identity/LaTeX/serialization tests, numerical
reference fixtures, regular/singular/cut cases, precision/trust metadata and an
accurate supported-backend entry. Add browser support separately when feasible;
an unsupported local evaluator must remain explicit. Function coverage and
plot-family coverage are separate acceptance dimensions.

## Completion receipt requested from the core agent

For each claimed ticket, update its status and append a receipt with:

1. Exact public names/signatures and relevant source files.
2. Implemented backends and explicitly unsupported cases.
3. Branch, domain, assumption and invalid-value semantics.
4. Test commands/results and small reproducible numerical fixtures.
5. Serialization/digest compatibility impact and any migration required.
6. Remaining limitations and the next integration action for graphics.

Do not mark a ticket complete solely because a generic function head parses.
The graphics agent will run integration checks before marking the corresponding
plot capability supported.

## Reproducible audit probe

Run from the repository with its development environment; no plotting kernel or
browser is required for this probe:

```python
import wolfsymb as w
from wolfsymb import viz
x = w.symbol('x')
names = ('re', 'im', 'conjugate', 'abs', 'arg', 'atan2', 'piecewise',
         'floor', 'ceil', 'sign', 'min', 'max', 'erf', 'besselj', 'airy_ai')
print({name: hasattr(w, name) for name in names})
for expr in (w.log(-1), w.sqrt(-1), w.exp(w.I),
             w.gamma(w.rational(1, 2)),
             w.function('re', 1)(1+2*w.I),
             w.function('abs', 1)(3+4*w.I)):
    print(w.evaluate(expr, backend='arb', digits=20))
for expr in (w.function('arg', 1)(1+w.I),):
    try:
        print(w.evaluate(expr, backend='arb', digits=20))
    except Exception as exc:
        print(type(exc).__name__, str(exc))
for expr in (w.sin(x), x+w.I, w.function('re', 1)(x+w.I), w.gamma(x)):
    try:
        viz.plot(expr, variable=x, domain=(-2, 2))
        print('browser compiler accepts', expr)
    except Exception as exc:
        print('browser compiler restriction:', type(exc).__name__, str(exc))
```

Probe results are an audit of the current development environment, not a
certificate that every core backend implements the same mathematical domain.

