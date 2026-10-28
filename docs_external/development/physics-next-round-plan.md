# Next development round: live calculations and numerical physics

27 October 2026. Planning baseline: `d7faec0`. **N1 output and the bounded N2 browser runtime are implemented; N3a ODE stepping/parameter scans and N3b bounded iteration observers are implemented; N4a machine collocation and N4b one-parameter continuation are implemented; N5a dyadic MP dense output, N5b real polynomial/rational Taylor kernels, N5c native MP Radau linear algebra, N5d stage/dense kernels, N5e guarded tableau construction/reuse, N5f bounded native expressions and N5g guarded block factors are implemented; broader N3 coverage, a live BVP explorer, MP collocation, the rest of N5 and N6–N10 remain proposals.**
See the [N1 delivery report](physics-n1-live-output.md) and
[live-output guide](../live-calculations.md) for the tested scope.
This updates delivery priorities after D3; it does not renumber the original
completed ten stages or declare the remaining [D4–D10 contracts](physics-numerics-round2-plan.md)
complete. Commit each bounded delivery with its tests, measurements and credits.

The first priority is a function-owned live workspace: progress, plots, tables
and controls belonging to a running calculation. The next priorities are BVPs and
continuation, the remaining measured MP bottlenecks, and cheaper repeated
observables. [Live-run design](live-calculation-canvas-design.md) specifies the
runtime; [research decisions and attribution](physics-next-round-literature.md)
separate established methods, recent research and optional dependencies.

## What the baseline actually provides

- D3 smooth sensitivities, shooting Jacobians and scalar inverse branches are
  implemented. The [dense Taylor follow-up](physics-d3-sensitivities.md)
  improved its largest measured MP sensitivity case 2.72x, but warm Mathematica
  remains about 3.2x faster. Native deployment in the shared runtime still needs
  a coordinated rebuild; the tested optimized build is isolated.
- Graphics already provide portable figures, local sliders, animation, revision
  checks and bounded render workers. `viz/interaction.py` explicitly excludes
  callbacks/kernel handles; `viz/publication.py` packages MIME and static output.
  This is a strong renderer foundation, not persistent numerical job control.
- `AbortController`/`abort_scope` provide targeted cooperative cancellation.
  They do not pause a native stack. Some foreign calls cannot be interrupted
  until they return. `mathematica_bridge.serve` is a serial request/reply loop;
  control requests cannot simply be queued behind a long evaluation.
- Existing mixed-precision refinement in `numerics/linear.py`, native MP residuals,
  and graphics controls must be reused, not presented as new work.
- The archived numerical audit covers 100 notebooks from 84 papers, with partial
  extraction. Its NDSolve, shooting, integration and spectral examples inform
  priorities, but its pre-D3 gap statuses are historical. This planning review
  inspected current source and reports; it did not rerun downloaded notebooks
  or claim a new corpus census. New long-time Hamiltonian and resonance features
  below are physics-usefulness proposals, not newly counted notebook demands.

## Delivery sequence

N labels are packets for this new round. M/L/XL are relative effort and uncertainty,
not calendar promises. N1–N3 form the first user-visible milestone; N4 is its first
substantial numerical application. Later packets have separate go/no-go gates.

| Packet | Scope and dependency | Acceptance evidence | Size / priority |
|---|---|---|---|
| **N1 — Live output and host contract** | `LiveCanvas`, stable output slots, text/progress/metrics, replace/append plots, snapshots, bounded queues and null/text sinks. First prove a Wolfbook output can update before evaluation returns; document host extension work separately. | Same output identity throughout a long function; slow consumer cannot grow memory without bound; reconnect gets a consistent snapshot; static/headless execution still works. No controls advertised until two-way transport works. | M / P0 |
| **N2 — Persistent function widgets** | N1; `LiveRun`, sliders/selectors/buttons/numeric fields, control acknowledgements, start/pause/resume/stop, worker ownership, revision history and disposal. Optional anywidget adapter for Jupyter; one runtime model across hosts. | Controls acknowledged while work is busy; two runs never consume each other's messages; stale results cannot overwrite a new parameter revision; close/rerun/reconnect and repeated disposal leave no orphan worker. | L / P0 |
| **N3 — Steppable numerical jobs** | N2; accepted-step/iteration observers, bounded traces and explicit stepper state. First an ODE and a parameter scan; then root/optimization/quadrature adapters. | Paused/resumed deterministic solve agrees with uninterrupted execution at the same tolerances; stopping retains actual partial domain; parameter changes obey the declared policy; observers do not mutate integrator state. | L / P0 |
| **N4 — Boundary values and branches** | Existing D3; N1–N3 provide the interface. Deliver D4a machine collocation, then D4b pseudo-arclength continuation. Unknown eigenvalue plus normalization, boundary layers and a Bratu fold. | Boundary/interior residuals and 20/100/500-node refinement; independent eigenmode oracle; track both Bratu branches through the fold, reject failed correctors and report branch identity. Compare total work with shooting and Mathematica. | L / P1 |
| **N5 — Native MP throughput** | Current profiles, independent of N4. First binary/native dense-output transfer and prepared Taylor coefficient kernels; separately structured Radau stage factors/native MP LU and residual-checked refinement. | Frozen before/after full-output tests at 30/50/100/200 digits; coupled dimensions 2/20/64/128 within budgets. Error and conditioning gates before speed claims. Keep each optimization only where measured beneficial, with fallback. | L / P1 |
| **N6 — Gradients of expensive observables** | N3 checkpointable state, D3 derivatives and N4 implicit residuals. First implicit derivatives of converged roots/BVPs; then a smooth scalar-objective checkpointed adjoint study. | Parameter counts 1/20/100/500; compare directional derivatives with D3/refined perturbations; record checkpoint storage and recomputation. State whether a derivative belongs to the continuous problem or the discrete solver. | XL / P1 research gate |
| **N7 — Oscillatory and higher-dimensional integrals** | D5/D6, numerical batching and N3 observer interface. Two independent commits: prepared Levin collocation, then randomized QMC with independent scrambles. | Fourier/Bessel controls over increasing frequency; endpoint/stationary-point failure cases; 4/6/10-D controls with change-of-variable Jacobians, seeds and empirical coverage. Precision/mesh refinement and independent controls, not just tolerance flags. | L / P1 |
| **N8 — Operators, propagators and spectra** | D7; operator matvec/adjoint contract, generalized sparse Hermitian-definite problems, fixed-shift factor reuse, exponential actions. Randomized Krylov is an opt-in research comparison after deterministic reference. | Dense 128/512/1024; sparse 1024/8192/32768 under memory caps. Original-pencil residuals, clusters/projectors, nonnormal controls and full requested action output. Distinguish action from materializing a full exponential. | L / P1 |
| **N9 — Reusable observable models** | N4/N6/N7 as required by the source observable. Prepared parameter dependence, validated 1-D surrogates and local uncertainty propagation; explore derivative-assisted AAA. | Count original solves, preparation and query costs separately; held-out points, poles, derivatives and integral checks; invalidate by parameters, domain, precision and source revision. Preview results remain labelled approximations. | M–L / P2 |
| **N10 — Structure-aware physics and composed release** | First a bounded Hamiltonian API and symplectic stepping; then use N8 for small separable lattice/Schrödinger examples. Finish three complete live scientific workflows and a compatibility audit. | Long-time energy drift, reversibility, phase error and unitary/norm checks; timestep/mesh refinement. Reproduce frozen live runs headlessly and export their provenance. No claim of general PDE/FEM/DAE support. | L / P2 |

N4's mathematical work can proceed independently once N1's event interface is
fixed; it need not wait for every widget convenience. N5 likewise does not depend
on UI completion. The remaining D9 LP/convex-QP and constrained-MP work stays on
the backlog: integrate its diagnostics with N3, but do not pretend N9 surrogate
work implements constrained optimization. MP BVPs, reset/grazing derivatives,
general DAEs and non-Hermitian nonlinear eigenproblems retain separate gates.

## N2 delivery — owned runs and browser controls

[N2](physics-n2-live-controls.md) implements importable workers, bounded command
history, checkpoint controls, accepted/applied revisions, pause/resume/stop,
view grace/reconnect and frozen export. The explicit loopback browser bridge is
the tested bidirectional host; native Wolfbook and optional Jupyter adapters
remain in the [host integration ticket](live-host-integration.md). JSON transfers
are the first supported boundary. Solver steppers, arbitrary object transport,
static-problem restart and indefinite detach remain outside this packet.

[N3a is delivered](physics-n3-steppable-jobs.md): accepted-step ODE jobs and
next-point parameter scans, explicit cooperative partial results, and bounded
traces, preserving ordinary solver return types. [N3b is delivered](physics-n3b-iteration-observers.md):
portable Newton, minimization iterations and completed quadrature segments, with
precision-preserving events and explicit diagnostic partials. Broader method
coverage, adaptive-panel/native callbacks and lifecycle qualification remain;
[N4a machine collocation is delivered](physics-n4a-collocation.md), including unknown
parameters, independent sampled defects and bounded mesh/work budgets.
[N4b continuation is delivered](physics-n4b-continuation.md): real one-parameter
Bratu fold crossing, ordered trace identity, rejected-step control and bounded
retention. This meets the bounded machine numerical acceptance; a live branch
explorer and MP collocation remain open. [N5a dyadic dense output](physics-n5a-dyadic-dense.md)
is delivered with bounded 2/20/64/128-state, 30/50/100/200-digit comparisons.
[N5b prepared polynomial/rational Taylor kernels](physics-n5b-taylor-kernel.md)
are delivered with conservative automatic dispatch; affine, complex and
transcendental graphs retain the portable recurrence. [N5c native MP Radau linear
algebra](physics-n5c-radau-native.md) now keeps matrix assembly, guarded factors,
solves and residual checks in C++. [N5d stage/dense kernels](physics-n5d-radau-stages.md) now retain native stage
buffers and dense polynomials, with portable-order rounding and lazy coefficient
export. [N5e guarded tableau construction and bounded reuse](physics-n5e-radau-tableau.md)
now reduce cold and repeated preparation costs. Python still owns Newton/adaptive
orchestration, callbacks and Gauss–Jacobi node generation.
[N5f](physics-n5f-native-expressions.md) now supports a bounded ordered native
RHS subset and batched state Jacobians, with conservative automatic dispatch.
[N5g](physics-n5g-block-factors.md) now factors exact dependency blocks with full
original-matrix audits. Next study irreducible stage transformations; broader
expression coverage and a complete native Newton trial remain separate work. Keep callback and old-extension
fallbacks and qualify each boundary independently.
Native acceleration requires a rebuilt extension; older
extensions retain the decimal/mpmath fallback.

## First implementation packet: N1 — delivered bounded output

Delivered: Python/.ws canvas, coalesced bounded snapshots, null/text/file sinks,
renderer and offline export, and an actual Wolfbook busy-cell WBPrint check.
N1 has a read-only watcher, not automatic function launching. Bidirectional
transport, controls, worker ownership, child panels and automatic reconnect are
N2 work. Compact curves auto-range; leaf Figure camera preservation is tested.
The original packet outline below remains useful for tracing scope decisions.

1. **Host feasibility and protocol fixture.** Identify the actual Wolfbook output
   extension/bridge owner and test bidirectional delivery during busy evaluation.
   The graphics MIME alone is insufficient. Keep a capability matrix for
   Wolfbook, Jupyter/VS Code, standalone browser and CLI. Build a fake transport
   fixture to test logic without launching a kernel.
2. **Backend-neutral API.** Add a proposed `python/wolfsymb/live/` package with
   canvas, event types, bounded sink and snapshot registry. Numeric algorithms
   depend only on an observer interface; no numerical import requires a browser,
   notebook server or UI package. A function can accept a caller-supplied canvas
   or create a child panel. Multiple calls get separate identities by default.
3. **Stable rendering.** Reuse VisualSpec figures; add a host-owned mount/update/
   dispose adapter instead of regenerating HTML per frame. Start with a curve,
   progress bar, named metrics and text log. Preserve user zoom while replacing
   data unless an explicit auto-range setting requests otherwise.
4. **One bounded demo.** A long authored calculation reports a curve and residual
   in place while its final value remains the normal function result. N1 only
   promises output; N2 changes the opt-in asynchronous invocation into a handle.
5. **Validation and commit.** Fake-clock protocol tests, browser rendering tests,
   actual-host smoke, cancellation/disposal, static export and docs/examples.
   Record frontend render latency separately from numerical work. A missing
   host path stays explicitly unsupported rather than silently opening a server.

The first integrated milestone N1–N3 adds a live RG trajectory/parameter scan with
progress, current scale, error/residual diagnostics, pause/resume, stop and a
controlled change in the next parameter point. N4 adds a mode/continuation explorer
with a branch diagram and normalization diagnostics. These are useful scientific
applications, not animations of a precomputed answer.

## Extra features worth prioritizing inside these packets

- **Calculation recorder and replay:** exact input, backend/precision, seeds,
  parameter revisions, control application times, checks and saved checkpoints.
  Export a reproducible script plus final figure. A notebook snapshot alone does
  not restore a live process or a suspended native stack.
- **Resource panel and checkpointable scans:** visible active jobs, RSS, elapsed
  time and work counters; pause expensive scans, reuse preparation and resume
  completed parameter points. Default one compute worker, rather than one heavy
  process per slider movement. Revisit worker count only after memory tests.
- **Convergence dashboard:** accepted/rejected steps, Newton residual, linear
  residual, condition estimates and independent refinement differences. Progress
  uses honest work/interval coverage; adaptive solvers should not invent an ETA.
- **Precision-aware controls:** exact integer/rational inputs and explicit decimal
  precision fields for MP parameters. A browser double must never masquerade as
  a 50-digit value. Keep presentation precision separate from source precision.
- **Physics invariants:** norm, energy, Wronskian, normalization and constraint
  residual monitors attached to solved quantities. A monitor reports evidence;
  it does not make an uncertified solver certified.
- **Branch-aware exploration:** changing a parameter can follow an existing root/
  mode branch, start a new problem, or drive a time-dependent simulation. Show
  which behavior is active and preserve the corresponding result history.

## Numerical decisions and stopping criteria

Use established implementations first: SciPy BVPs and sparse actions, FLINT native
arithmetic, existing mixed refinement and the renderer. Study modern algorithms
where a measured bottleneck matches their assumptions. A JAX/Julia/CUDA runtime
is not a default dependency of an exact/multiprecision CAS.

The most actionable recent studies are accelerated Levin–Clenshaw–Curtis
(Iserles–Maierhofer, published 2025), derivative-assisted AAAbudget (Mitchell,
2025 preprint), and randomized restarted Krylov (Guidotti et al., revised
September 2026). Low-rank p-AAA (Balicki–Gugercin, July 2026) is a later multidimensional
surrogate experiment. The [research register](physics-next-round-literature.md)
records scope, credit and validation requirements; these are candidates, not
claims of implemented speedups.

For N5, reject shortcuts that reduce requested precision, return fewer values or
measure only native multiplication while omitting expression/output costs. For
N8, never apply low-rank compression blindly to unitary time evolution: unitary
matrices do not generally have decaying singular values. For N9, require an
explicit observable/domain contract; poles and branch changes invalidate reuse.
GPU work, including WolfNum if available, starts only with sufficiently large
machine/batched workloads and includes synchronization, transfers, fallback counts
and peak device/host memory. Prior WolfNum buffer probes are not production
integration or proof of a current usable build.

## Shared acceptance and ownership

Every implemented packet includes Python, camelCase `.ws` surfaces where supported,
help/reference examples, truthful conversion coverage, source citations and a
separate commit. Wrapper coverage can be scoped explicitly; do not map general
`DynamicModule`/`Manipulate` to an incomplete equivalent. Core symbolic, neural,
math layout, packaging and external Wolfbook host work keep their owners.

Benchmarks compare frozen parent/new source and native builds with Mathematica
at matched achieved accuracy, retaining complete outputs. Record cold preparation,
warm evaluation, UI-disabled overhead, monitoring-on overhead, RSS and failure
cases separately. Use sequential bounded experiments; small controls start with
45-second/512-MiB limits, large-matrix studies declare larger limits in advance.
For the live layer, target less than 5% monitoring overhead on selected long jobs,
10–20 rendered updates/s, and p95 command acknowledgement below 100 ms on the
local host. These are proposed acceptance targets to measure, not present promises;
command application remains limited by actual safe points. A stress run must have
bounded queues and stable worker count even when the producer greatly outpaces
rendering.

This is a documentation/research delivery. No implementation tests or new speed
claims are implied by this plan; its checks are source review, primary-source
review, document links and consistency with committed reports.
