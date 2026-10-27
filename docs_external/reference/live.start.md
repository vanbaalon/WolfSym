# live.start

> `live.start(function, *args, **kwargs)`  
> Start an imported function in an owned worker; return a LiveRun handle.
>
> `live.LiveSession(max_runs=1, max_commands=256, stop_grace=1.0, view_grace=5.0)`  
> Explicit owner for bounded runs and the optional local-browser bridge.
>
> `session.start(function, *args, title="Calculation", wall_seconds=45, max_bytes=16777216, max_result_bytes=1048576, **kwargs)`  
> Start an importable module:function with JSON arguments; the worker supplies canvas.
>
> `session.serve(run)`  
> Return a loopback capability URL for live controls; do not open a browser.
>
> `liveStart(function, args); liveServe(run); liveSnapshot(run)`  
> Script: start a worker, expose its browser view, or obtain an owned snapshot.
>
> `liveSet(run, rules, revision); livePause(run); liveResume(run); liveStop(run)`  
> Script: submit validated edits or lifecycle commands.
>
> `liveResult(run); liveDispose(run)`  
> Script: wait for a JSON result or dispose the owned worker.

*Module:* `wolfsymb`

## Details

- The first contract accepts importable top-level functions or module:function strings. Closures, live Expr contexts, file handles and arbitrary Python objects are not serialized. Arguments are finite JSON (64 KiB); results have a separate bounded transfer budget.
- A worker function declares canvas.slider, number, select and button controls before its first canvas.checkpoint(at=...). A checkpoint returns immutable applied values, revision, changed(key) and pressed(key). It is a cooperative safe point, not a native-stack suspension.
- Policies observation, algorithm and driven label the mathematical meaning. Changes to a static problem require a new run; no automatic solver restart or derivative invalidation is claimed.
- run.set_parameters(values, expected_revision=...) validates an atomic transaction. An accepted acknowledgement is distinct from applied status. Duplicate IDs do not apply twice; stale revisions and cross-run commands are rejected. Final history records effective checkpoints.
- Machine sliders/numeric fields validate bounds. Number fields with digits use exact integer/rational strings or sufficiently long decimal text, retaining that text rather than silently upgrading a JavaScript float.
- run.pause/resume/stop submit commands; wait/result wait for worker completion. close is idempotent. A non-cooperative owned worker is killed after stop_grace and its in-memory state is marked lost. No shared kernel or unrelated process is interrupted.
- The session caps handles as well as workers; close/release an old run before starting another. Each run has a wall-clock deadline. Display, command and result budgets do not impose an OS RSS limit.
- Browser views heartbeat; the last disconnected view cancels after view_grace unless it reconnects. Terminal views retain their final display. Explicit session.close removes the transport and owned workers. No persistent detach or restart-from-disk is implemented.
- Snapshots include applied/requested revisions, control history, input and function-source provenance. run.to_html() exports frozen values, the canvas and embedded run metadata; it never starts a worker or reconnects automatically.
- Wolfbook remains a read-only output host. Native notebook controls and optional Jupyter/anywidget comm adapters require separate host integration. The implemented bidirectional host is the explicit loopback browser bridge.

## Examples

### Basic examples

```python
with live.LiveSession() as session:
    run = session.start("wolfsymb.live.examples:driven_oscillator", steps=20, delay=0)
    result = run.result(timeout=5)
result["steps"]
```
```text
= 20
```

```ws
r := liveStart("wolfsymb.live.examples:driven_oscillator", {20, 0})
answer := liveResult(r)
liveDispose(r)
```

## Returns

LiveRun; result() returns the JSON result after completion. Sessions and runs are context managers.

## Algorithms and credits

Original subprocess, atomic mailbox and local-browser transport, reusing the N1 canvas and WolfViz. anywidget AFM (Trevor Manz and contributors) informed model/view cleanup; Project Jupyter documents busy-kernel message constraints; Microsoft VS Code documents renderer-to-extension messaging. No source is ported and no new runtime dependency is added. See physics-n2-live-controls.md and numerical-methods-credits.md.

## Related functions

[`live.canvas`](live.canvas.md)

## Guides

[Live calculation output](guide-live-output.md)
