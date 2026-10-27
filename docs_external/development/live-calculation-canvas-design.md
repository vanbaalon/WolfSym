# Live canvases and persistent function widgets

27 October 2026. **N1 output and a bounded N2 runtime are implemented; N3 and the remaining host adapters are proposed.**
The [live-output guide](../live-calculations.md) documents executable APIs;
the [N2 guide](../live-widgets.md) documents the supported `live.start`, controls
and `checkpoint` subset. The richer examples below remain design illustrations. This document specifies
N1–N3 of the [next-round plan](physics-next-round-plan.md). Initial user target:
Wolfbook/VS Code, with a common Python/.ws model and an optional Jupyter adapter.
A host must pass the capability tests before being advertised as supported.

## User model

A function receives a canvas in which it can update named panels while it works.
It can publish progress, text, equations, metrics, tables, existing WolfSymb
figures, or bounded data series. It can also declare controls. A live call owns
its state and returns a handle; a control event changes that state according to
a declared policy rather than rerunning the notebook cell.

Two invocation forms preserve the ordinary numerical API:

- `calculate(..., canvas=canvas)` is synchronous and returns its ordinary result.
  It can publish output as it runs; interactive control requires a cooperative
  checkpoint and a transport that can deliver commands while calculation is busy.
- `live.start(calculate, ..., canvas=canvas)` is opt-in asynchronous execution and
  returns `LiveRun`. The handle exposes status, parameters, diagnostics, partial
  results, pause/resume/stop, snapshots and final result retrieval. Calling a
  normal existing solver without this adapter retains its current return type.

The same function may create its canvas if one is not supplied. Nested functions
use named child panels; they do not implicitly spawn new kernels or processes.
Different calls get independent handles even when they call the same function.
A handle can be displayed in multiple views with one authoritative parameter state.

Illustrative Python design, not executable package documentation:

```python
# calculate is a registered function available in the compute worker.
def calculate(model, *, canvas):
    drive = canvas.slider("drive", value=0, minimum=-1, maximum=1,
                          apply="next_step")
    trace = canvas.series("trajectory", max_points=5000)
    stepper = prepare_stepper(model)        # proposed steppable solver interface
    while not stepper.finished:
        controls = canvas.checkpoint()     # pause/stop; coherent applied revision
        if controls.changed("drive"):
            stepper.set_forcing(controls["drive"])  # declared driven-system model
        step = stepper.advance()
        trace.append(step.t, step.y)
        canvas.metric("residual", step.residual)
        canvas.progress(step.covered_fraction)
    return stepper.solution()

run = live.start(calculate, model, canvas=live.canvas(title="Trajectory"))
display(run)                               # persistent output, no cell rerun
```

This example is explicitly a **driven system**. For a static parameter-dependent
boundary problem, use an apply button or debounced `new_problem` policy instead:
retain the widget and prepared model, then perform a fresh solve or branch
continuation. Reinterpreting an old trajectory as the solution for a new global
parameter would be incorrect.

## Reuse and missing infrastructure

| Existing component | Reuse | Missing work |
|---|---|---|
| `viz/interaction.py`, `graphics/src/interaction-ui.ts` | Controls, local parameter declarations and accessibility patterns | Bind controls to running computations rather than only browser-local figure programs |
| `viz/publication.py` and VisualSpec | Portable figures, MIME, static export, provenance | Live output identity, model updates and host-to-runtime messages |
| `graphics/src/render-jobs.ts` | Revision fencing, bounded geometry caches, renderer-worker disposal | Compute-job ownership; render-worker cancellation is not solver cancellation |
| `api.AbortController`, `abort_scope`, `check_abort` | Targeted cancellation | Pause/resume and serializable algorithm state; abort is not a resumable checkpoint |
| `numerics/ode.py`, `ode_radau.py`, roots and optimizer loops | Accepted-step/iteration boundaries, partial-result diagnostics | Observer events, steppers, invalidation and checkpoint contract |
| `mathematica_bridge.py` | Existing persistent session state and serialization conventions | Busy evaluation currently blocks the serial request/reply loop; a separate live transport/control dispatcher is needed |

`tools/vscode-ws` is principally a script editing/run extension, not the full
Wolfbook notebook renderer. The external host extension needs an explicit
integration ticket. Do not equate custom MIME output with working comms.

```mermaid
flowchart LR
    F[Function or numerical stepper] -->|events and snapshots| R[Live run registry]
    R -->|bounded output queue| H[Host adapter]
    H --> V[Persistent canvas and controls]
    V -->|validated commands| H
    H --> Q[Priority control queue]
    Q -->|apply at safe point| F
    R --> P[Recorder and static export]
```

## Execution and lifetime

The renderer and control dispatcher must stay responsive while compute is busy.
An asyncio wrapper alone does not make a blocking Python/native function
interruptible. Existing Python modules also contain mutable process-level state;
thread safety cannot be assumed across arbitrary symbolic calls.

Default first implementation: one bounded, persistent compute worker for live
jobs, with commands handled independently from its calculation loop. The worker
owns its Expr context and prepared numeric objects. Serialize supported exact
inputs and numerical records, not pointers or opaque native handles. Worker
startup must use an explicit spawn policy; arbitrary notebook closures and
nonserializable external resources are not silently promised to migrate.
Registered worker-resident functions provide the reliable first asynchronous
path. A cooperative same-kernel adapter may support local functions when the
host event loop can actually service controls. Document its weaker blocking and
hard-stop guarantees. Test both rather than assuming ipywidgets makes either safe.

States are `created`, `running`, `pausing`, `paused`, `stopping`, `completed`,
`cancelled`, `failed`, then `disposed`. A pause acknowledgement means the request
was received; `paused` means execution has reached a safe point. Stop requests
use the targeted abort handle; never `interrupt_all` for a single widget.
A foreign native call may delay stopping. Hard termination is allowed only for
an owned isolated worker, with its partial state marked lost and other jobs
unaffected; it is never a shared-kernel restart.

Closing the last view cancels the job by default after a short reconnect grace
period. Explicit detach keeps a named job in the resource manager with a deadline
and budget. Rerunning a cell disposes its old view and follows that policy; it
does not leave an invisible computation behind. Reopening a saved notebook shows
a frozen snapshot with an explicit reconnect/resume action. A page must not
silently recreate a computation on load.

## Parameter semantics

| Control class | Example | Application and mathematical meaning |
|---|---|---|
| View-only | Plot range, visible components, display digits | Immediate local update; no numerical problem change |
| Observation | Sampling cadence, displayed diagnostics | Next reporting boundary; no change to accepted states |
| Algorithm setting | Future step cap, iteration/work budget | Safe-point transaction after validation; record effective iteration/time and any error-contract change |
| Driven model | External force from the current simulation time | New piecewise segment; invalidate derivatives/Jacobians/caches as needed; earlier history retains old parameters |
| New static problem | Coupling, potential, initial data, boundary target | New problem revision, recompute affected quantities; reuse only valid preparation and explicit warm starts |
| Continuation | Next branch parameter/arclength step | Predictor/corrector with branch identity and residual checks; parameter sweeps alone cannot cross a fold reliably |

Requested, acknowledged and applied values are distinct. Display pending edits;
never label an output with a parameter revision it has not used. Apply related
parameter edits atomically. Sliders coalesce intermediate values; buttons such
as single-step/save/apply are ordered actions with deduplication identifiers.
The authoritative numeric value is validated in the backend. MP controls accept
exact integer/rational or precision-tagged decimal text; a JavaScript float only
supplies machine precision. Changing digits cannot retroactively upgrade already
computed states. A display-only high-digit formatter is not new accuracy.

Pause/resume within one process can retain live solver state. Checkpoint/restart
across processes additionally needs algorithm/controller state, accepted time,
precision/backend, parameter revision, random state, input/source hashes and an
explicit supported-version schema. For ODEs include event and multistep history
where needed. Start with a single-step deterministic method and parameter scans;
unsupported checkpoint types fail explicitly. Do not expose automatic sensitivity
restart until the existing seed/identity semantics are preserved.

## Messages, throughput and storage

A proposed `wolfsymb.live/1` envelope contains session identity, run identity,
generation, monotonically increasing sequence, parameter revision, message kind
and typed payload; binary buffers have shape, dtype and size metadata. View-only
state has its own revision so a zoom action need not invalidate a numerical solve.

Output messages include `declare`, `replace`, `append`, `metric`, `progress`,
`status`, `snapshot`, `error` and `result`. Commands include `set_parameters`,
`apply`, `pause`, `resume`, `step`, `stop`, `snapshot` and `dispose`. Acknowledgements
include command identity, accepted/rejected state, reason and applied revision.
Reconnection uses a full snapshot plus subsequent sequence numbers; a missing
patch base requests resynchronization. Reject stale generations and late results.

Initial tunable defaults: one compute worker, 16 MiB live-output queue, 32 MiB
retained display history and 10,000-point series cap; per-run compute memory and
wall-clock budgets are separate. Benchmark defaults start at 512 MiB/45 seconds;
interactive long jobs declare appropriate limits rather than inheriting a
45-second timeout silently. Coalesce metrics and replacement frames before
serialization; keep only the newest display frame when rendering falls behind.
Batch series samples and transfer binary arrays where supported. Render at most
10–20 times/s by default while allowing the calculation to advance faster.

Never discard final results, errors, stop requests or parameter acknowledgements
to make space for plots. Recorder storage has its own cap/chunking policy. Plot
aggregation is presentation-only: sampled/decimated curves cannot replace the
full numerical result unnoticed. Control/provenance history and accepted outputs
remain separately accessible. Enforce command/frame size limits and isolate
messages by owned run; arbitrary control text is data, not evaluated source.

A snapshot contains current figures, control declarations/values, diagnostics and
provenance. Static HTML retains local view interactions but cannot promise live
Python calculations when no runtime is attached. SVG/PDF exports remain usable.
Notebook saves store bounded snapshots and optional checkpoint references, never
a full event stream or live kernel handle by default.

## Host strategy and references

Use one host-neutral model and the existing renderer. Prototype an optional
[anywidget](https://anywidget.dev/en/afm/) Jupyter adapter for portable model/view
lifecycle and messaging. [Jupyter comms](https://jupyter-client.readthedocs.io/en/stable/messaging.html)
are a transport reference, not a guarantee that a busy kernel services callbacks.
The [ipywidgets asynchronous guide](https://ipywidgets.readthedocs.io/en/8.1.2/examples/Widget%20Asynchronous.html)
illustrates the need for cooperative/background execution.

Wolfbook needs a native host adapter with working bidirectional delivery and
lifecycle events; use the [VS Code notebook API](https://code.visualstudio.com/api/extension-guides/notebook)
as a host reference, not an assertion that its standard Jupyter widget support
covers arbitrary Wolfbook cells. Panel's [async callback design](https://panel.holoviz.org/en/docs/latest/how_to/callbacks/async.html)
and ipycanvas's [batched drawing](https://ipycanvas.readthedocs.io/en/latest/animations.html)
are useful references. Neither becomes a required replacement for WolfViz.

The Mathematica analogues are [Monitor](https://reference.wolfram.com/language/ref/Monitor.html)
for progress and [DynamicModule](https://reference.wolfram.com/language/ref/DynamicModule.html)
for local interactive state. The proposed API is not a full implementation of
Mathematica dynamic evaluation. [Diffrax manual stepping](https://docs.kidger.site/diffrax/usage/manual-stepping/)
informs the solver-state boundary; it is not a new mandatory JAX dependency.

## Acceptance fixtures and first scope exclusions

1. **Slow producer/slow consumer:** 1,000 updates/s for a bounded stress interval;
   verify bounded queue/RSS, final-result delivery and no growing worker count.
2. **Two simultaneous views/runs:** shared state only for the same handle; stale,
   duplicate, reordered and cross-run commands cannot corrupt output.
3. **Busy compute:** pause/stop acknowledgement remains responsive; application
   latency is reported honestly for a deliberately long non-cooperative call.
4. **Deterministic continuation:** uninterrupted versus pause/resume equivalence;
   new-parameter and driven-parameter controls give their documented mathematics.
5. **Lifecycle:** cell rerun, last-view close, renderer crash, worker crash,
   reconnect and repeated dispose; no hidden orphan, dangling callback or global
   interrupt. Frozen final output survives worker cleanup.
6. **Precision and validity:** reject out-of-range controls and low-precision
   promotion; displayed revision matches numerical data; partial outputs retain
   their actual domain, convergence state and error evidence.
7. **Accessibility and export:** keyboard controls, readable labels/status, reduced
   motion, static fallback, replayable parameter history and offline snapshots.

Measure no-UI, reporting-disabled, reporting-on and rendering-on costs separately.
Target less than 5% monitoring overhead for selected long numerical jobs and
local p95 acknowledgement below 100 ms; these are goals to test. No hard real-time
scheduling, arbitrary native-stack suspension, collaborative multi-user editing,
remote service deployment or general callback serialization is in the first scope.
