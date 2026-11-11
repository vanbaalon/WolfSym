# Persistent live calculations and controls

N2 adds an owned worker for a running function, controls, checkpoint
acknowledgements, pause/resume/stop and a local-browser view. It reuses the
[N1 canvas](live-calculations.md). The current interactive host is the browser;
native Wolfbook controls and Jupyter comm integration are still separate work.

Run the complete example:

```sh
python examples/live_widget.py
```

Open the printed loopback URL. Move **Drive force**, change the displayed
**Diagnostic**, mark a state, pause, resume or stop. These actions address the
same worker and canvas; they do not restart the function. The example changes
future forcing in a driven oscillator. It does not reinterpret the old trajectory
as the solution for a different static parameter.

## Starting and owning a run

```python
from wolfsymb import live

with live.LiveSession() as session:
    run = session.start(
        "wolfsymb.live.examples:driven_oscillator",
        steps=4000, delay=.01,
        title="Driven oscillator", wall_seconds=60,
    )
    print(session.serve(run))   # explicitly start the loopback bridge
    result = run.result()      # worker and bridge remain responsive while waiting
```

`serve` returns a URL; it does not open a browser or a Wolfram kernel. The context
manager owns the worker and bridge and closes both on exit. To retain a final
browser display, leave the context alive until the browser has received that
snapshot; the example briefly does this before teardown. Closing the context
ends the connection. Save `run.to_html()` or `run.snapshot()` for a lasting copy.

A function must be importable as `module:function`, or supplied as an importable
top-level callable. Notebook closures, native expression handles and arbitrary
Python objects are not transferred. Place custom functions in a Python module
on the import path. Arguments are finite JSON data, at most 64 KiB; use strings for integers outside
the exact browser range (`2**53 - 1`); the worker
gets its own Python/native context and a `canvas` keyword argument. A bounded
JSON result comes back through `run.result()`. Unsupported values fail explicitly.

The convenience `live.start(...)` uses a default one-run session. Its owner is
available as `run.session`. Use an explicit session/context when possible. A
session defaults to one retained run, including completed handles; call
`session.release(run)` to close and remove an old handle before starting another.
Up to four simultaneous runs can be explicitly requested with `max_runs`.
`run.close()` is idempotent and retains its final in-memory snapshot/result, while
removing worker files. `session.close()` also closes the transport.

## A worker function

This pattern belongs in an importable module:

```python
def scan(count, *, canvas):
    canvas.slider("scale", value=1.0, minimum=0.0, maximum=2.0,
                  step=.01, policy="driven", label="Scale")
    canvas.select("display", value="value", options=["value", "square"],
                  policy="observation", label="Display")
    canvas.button("mark", label="Mark state")
    trace = canvas.series("values", max_points=1000)
    marks = []
    for i in range(count):
        state = canvas.checkpoint(at=i)
        value = state["scale"] * i
        for _ in range(state.pressed("mark")):
            marks.append([i, value])
        if canvas.ready or i == count - 1:
            trace.append(i, value if state["display"] == "value" else value**2)
            canvas.progress((i + 1) / count)
            canvas.flush()
    return {"marks": marks, "count": count}
```

Declare controls before the first checkpoint. Supported kinds are `slider`,
`number`, `select` and `button` (up to 32 declarations). Declarations take a
readable `label` and an explicit mathematical policy: `observation`, `algorithm`
or `driven`. These labels do not automatically modify a solver, invalidate its
caches or restart a static problem; the function must implement the stated
semantics. For a new static problem, start a new run. [N3a](development/physics-n3-steppable-jobs.md) now provides machine ODE
stepping and next-point parameter scans.

`checkpoint(at=...)` is an explicit safe point. It returns immutable applied
values, `revision`, `changed(key)` and the new button count `pressed(key)`.
While paused, it can accept edits and update the visible control state, but it
does not return or advance computation until resumed. Button counts are delivered
to the function when the checkpoint returns; acknowledgement is not a claim
that arbitrary user callback code has already executed. There is no callback
source evaluation or general native-stack suspension.

Machine controls validate bounds and any declared step grid. Precision-aware
number fields use, for example:

<!-- doc-example: skip (fragment: canvas is the control-panel argument of a live function) -->
```python
canvas.number("coupling", value="1/3", minimum="0", maximum="2", digits=30,
              policy="observation")
```

Values remain strings: exact integers/rationals or decimal text with at least
the declared significant digits. A JavaScript float cannot silently become a
30-digit input. The function chooses how to evaluate this data; declaring digits
does not upgrade already computed states.

## Requested, accepted and applied

<!-- doc-example: skip (fragment: run is the handle of a live session started as above) -->
```python
snapshot = run.snapshot()
ack = run.set_parameters({"drive": .4},
    expected_revision=snapshot["requested_revision"], command_id="drive-edit-1")
run.pause()
run.resume()
run.stop()
```

An immediate acknowledgement says **accepted**. The snapshot records **applied**
only after the worker reaches a checkpoint. Values in an edit transaction are
validated together; a rejected edit changes none of them. Each edit requires the
current requested revision. Duplicate IDs with identical contents are idempotent;
reusing an ID for different data is rejected. Run identities fence cross-run
messages. Button commands use `run.command("press", {"key": "mark"}, ...)`.

A pause can first show `pausing`; `paused` means a checkpoint has been reached.
Stop has priority over ordinary edits. If the worker cannot cooperate within
`stop_grace` (default one second), the owner kills **that worker only** and reports
that its in-memory state was lost. The last received display survives. No shared
kernel restart, global interrupt or unrelated process termination is involved.

The UI shows requested/applied revisions and command status. Individual output
slots show the revision at which they were last updated. A curve may retain
older segments from a driven trajectory; its last-update revision does not
relabel its entire history. The full run snapshot records applied commands and
effective checkpoint labels, function source hash, original arguments and their
hash. It also distinguishes an available final result from partial display data.

## Bounds and lifecycle

- Default limits: one retained run, 45-second wall-clock deadline, 16 MiB canvas,
  1 MiB JSON result, 256 accepted commands and a 128 KiB command mailbox. Limits
  are explicit constructor/start arguments where supported. There is no OS RSS
  cap; a custom function can still allocate large numerical data. Worker functions
  must not launch unmanaged child processes; ownership covers the spawned worker.
- Sliders debounce edits in the browser. The parent retains bounded command
  history and rejects further ordinary commands when full; stop/disposal remain
  available. Acknowledgements and final results are not evicted for plot data.
- Output is one atomically replaced snapshot, not an accumulating frame queue.
  Commands are another atomic mailbox; a blocked worker cannot block parent-side
  acceptance. Keep reporting/checkpoints at suitable iteration boundaries.
- Views heartbeat. Closing or losing the last attached view requests cancellation
  after `view_grace` (default five seconds); reconnecting within that grace keeps
  the same run. Another attached view keeps it alive. There is no indefinite
  detach, automatic restart or process-checkpoint restore in N2.
- Normal parent exit reaps workers. A worker also checks parent death. The latter
  guard was tested for a call releasing the GIL; a native call holding the GIL
  can delay it after an abrupt parent crash. While the parent is alive, its
  independent deadline/stop enforcement does not depend on the worker's GIL.
- The local bridge binds only to `127.0.0.1`, uses an unguessable capability path,
  validates Host/Origin and accepts only bounded control data. It cannot upload
  functions or evaluate control text. Keep the capability URL local to its owner.
  It is not a remote service or a multi-user permission system.

`run.to_html()` is an offline frozen export with current control values, canvas
and embedded run metadata. It has no live controls, transport token or automatic
reconnect. Notebook/widget comm support is not inferred from HTML display.

## Numerical jobs and partial results

Run `python examples/live_numerical_job.py ode` (or `scan`) for an initially
paused adaptive trajectory or frequency scan. The example prints a local URL;
attach and Resume before its deadline. ODE pause/resume retains the same adaptive
state. Scan edits apply to the next point and are recorded per point.

After `run.stop()` and `run.wait()`, check `snapshot["partial_result_available"]`.
When true, `run.partial_result()` returns a bounded numerical endpoint/scan record
with its actual computed interval or completed points. `run.result()` still
requires a completed result. A crash or hard kill does not promise partial data.
Check the returned numerical `status`, separately from worker lifecycle status:
a finished budget-limited job may not have reached the requested final time.

See the [N3a contracts and measurements](development/physics-n3-steppable-jobs.md).
The new endpoint record is not an interpolating ODESolution. Existing ordinary
solver return types and the independent Wolfbook distribution boundary are unchanged.

### Root, minimization and quadrature notifications

`IterationObserver(canvas)` from `wolfsymb.live.jobs` connects a supported
solver's `observer=` callback to this same runtime. Run
`python examples/live_numerical_job.py root`, `minimum` or `quadrature` to try it.
Root observation requires explicit unbracketed `method="newton"` and uses the
portable loop. Minimization reports its actual iteration boundaries. Quadrature
requires explicit machine `method="gauss-kronrod"` and reports completed finite
1D segments, not internal adaptive panels. Numerical return types are unchanged.

On stop, the partial is a bounded `iteration-diagnostics` record. It does not
claim a converged root/minimum or a full integral. Values retain decimal/complex
text at their declared precision. See the [N3b report](development/physics-n3b-iteration-observers.md)
for the exact supported routes, examples, benchmarks and limitations.

## Scripts

Worker argument types remain the function's responsibility. For the bundled
oscillator, integer zero is a valid delay:

```ws
r := liveStart("wolfsymb.live.examples:driven_oscillator", {1000, 0})
liveServe(r)
answer := liveResult(r)
liveDispose(r)
```

For interactive use choose a function that performs enough work to remain active;
the CLI process must stay alive, for example while `liveResult` waits. The facade
also provides `liveSnapshot`, `liveSet(run, {"name" -> value}, revision)`,
`livePause`, `liveResume` and `liveStop`. Exact noninteger arguments are supplied
as strings for a function designed to consume them, rather than silently coerced.
The Python example with `.01` delay is the simplest visible demonstration.

See the [API reference](reference/live.start.md),
[validation report](development/physics-n2-live-controls.md) and
[host integration ticket](development/live-host-integration.md).
