# Live output from a calculation

N1 adds a canvas that an ordinary Python or `.ws` function can update as it
works. The function keeps its usual return value. This release provides output;
the [N2 runtime](live-widgets.md) adds owned workers and browser controls.

```python
from pathlib import Path
from wolfsymb import live

# calculate accepts an optional canvas; the caller owns its lifetime.
with live.canvas(title="Calculation", sink=live.SnapshotFileSink("/tmp/run.json")) as canvas:
    canvas.text("phase", "working")
    canvas.metric("residual", 0.003)
    canvas.progress(0.5)
    curve = canvas.series("trajectory", max_points=1000)
    curve.extend([(0, 1), (1, 0.7), (2, 0.3)])
    canvas.flush()
    # result = calculate(..., canvas=canvas)
Path("/tmp/run.html").write_text(canvas.to_html())
```

The complete [harmonic oscillator example](../examples/live_calculation.py) runs
with or without a canvas and returns exactly the same `(t, x, v)` tuple. It uses
fixed-step velocity Verlet as an authored demonstration, not a new general ODE
solver. To make updates visible during the host check:

```sh
python examples/live_calculation.py --snapshot /tmp/oscillator.json --html /tmp/oscillator.html --delay .1
```

The optional delay is for the demonstration only. Run this in a terminal while
an existing Wolfbook kernel evaluates the watcher below. N1 does not launch or
manage the producer process for you.

## Slots, delivery and lifetime

- `text(key, text)`, `metric(key, value)` and `progress(fraction, key="progress", label="")`
  replace a named slot. Progress is in `[0,1]`, or `None` for indeterminate work.
- `table(key, columns, rows)` takes up to 32 columns and 256 rows.
- `figure(key, fig)` accepts an existing `viz.Figure`. HTML retains the complete
  portable spec. Replacing a leaf figure preserves compatible x/y camera ranges;
  composed-document and 3-D camera preservation are not provided. Unchanged
  figures are not remounted. Browser-only sliders in a Figure remain local
  graphics interactions; they do not control the numerical function.
- `series(key, max_points=5000)` returns a series with `append(x,y)` and
  `extend(points)`. Re-declaring the same series preserves its data. A batch and
  a retained window each have a hard 10,000-point cap. Curves auto-range and
  show how many samples remain; no point is interpolated into the scientific result.
- `snapshot()` returns an owned JSON-compatible copy. It contains the run ID,
  sequence, status and all current slots. A new view can render that snapshot;
  automatic host reconnect is not implemented.

Updates coalesce in the current slots; there is no event backlog. The default
serialized-state cap is 16 MiB and 64 slots (hard limits: 64 MiB and 256 slots).
This bounds retained display state, **not** total Python/renderer RSS, caller
allocations or serialization temporaries. Supply sampled display data rather
than a full scientific dataset. A slot cannot change kind during a run.

`flush()` synchronously publishes pending state at most every `interval` seconds
(default 0.1). `force=True` bypasses the interval. A slow sink blocks that call;
it cannot build an unbounded queue. A failing sink raises and leaves the update
pending for retry. Slots may still change while a sink writes; those changes
remain pending for the next flush. Sinks must not call `flush()` reentrantly.

`NullSink()` discards delivery while retaining the canvas. `TextSink(stream)`
writes compact lines. `SnapshotFileSink(path)` atomically replaces one file;
its parent directory must exist. The caller owns the file and can remove it
afterward. No sink starts a thread, child process, HTTP server or kernel.

At existing iteration boundaries, use `canvas.ready` to avoid preparing display
data more often than delivery is due. It is a hint, not an automatic observer:

```python
if canvas.ready:
    canvas.metric("residual", residual)
    canvas.flush()
# Before completing, always record the final diagnostics, then finish().
```

`finish(status="completed")` forces final delivery and rejects later updates.
The other terminal states are `failed` and `cancelled`. A context manager marks
an exception as failed, or `KeyboardInterrupt` as cancelled, while preserving
the original exception. These labels do not stop or pause a solver. An explicit
final-delivery failure remains retryable. Ordinary function results stay outside
the display budget.

`NumericValue` metrics retain decimal strings, precision, source and error fields
in snapshots. Display coordinates are finite machine numbers and are not
certified values. Integers outside the exact JavaScript integer range are
rejected as coordinates; use a text/precision-aware metric for exact results.

## Wolfbook and other hosts

From Python, `print(live.wolfbook_adapter())` gives the installed bridge path.
In **an existing Wolfbook kernel**, load that path and watch the producer's file:

```wl
Get["/absolute/path/to/wolfsymb/live/WolfLive.wl"];
WolfLive`WolfLiveWatch["/tmp/oscillator.json", 30];
```

The watcher uses Wolfbook's existing `WBPrint` replacement output. It accepts
newer snapshots belonging to its first run ID, stops on a terminal snapshot
or its time limit, and returns the last snapshot. It does not start a producer
or send commands to it. Text, metrics, progress, tables and sampled curves render
in this bridge. Figure specs remain available in the HTML export.

Wolfbook clears temporary `WBPrint` output when the next cell starts. Keep the
returned final snapshot or the HTML file if the result should remain visible.
The [N1 verification report](development/physics-n1-live-output.md) records an
actual intermediate update while the cell was running, followed by completion.

| Host | N1 capability | Limit |
|---|---|---|
| Python / CLI | Null, text or atomic-file delivery; snapshots | Caller runs the calculation |
| Wolfbook 2.10.1 | Read-only live watcher in an existing kernel | Temporary output; no controls; Figures via HTML |
| Standalone browser | Offline snapshot; `WolfLive.mount(...).update(snapshot)` adapter | No built-in stream/server |
| Jupyter / generic MIME host | Frozen JSON/HTML snapshot | No comm connection or anywidget adapter |

The small browser renderer keeps slot DOM identities, rejects stale sequences
and cross-run updates, and has idempotent `destroy()`. Its trusted host calls
`update(snapshot)` explicitly. Exported HTML never polls a file or connects to a
service. The Python MIME representation is a frozen snapshot, not a live widget.

## Scripts

```ws
c := liveCanvas("Calculation", "/tmp/script-live.json")
canvasText(c, "phase", "working")
canvasMetric(c, "exact", 1/3)
canvasProgress(c, 1/2)
canvasSeries(c, "curve", {{0, 0}, {1, 1/2}}, 1000)
canvasFlush(c)
canvasFinish(c)
saveCanvas(c, "/tmp/script-live.html")
```

`canvasFigure(c,key,figure)` accepts an existing script plot. Exact script metrics
are displayed as text; coordinate rationals are explicitly converted to machine
display numbers. The [API reference](reference/live.canvas.md) includes executed
Python/script examples. Failed script jobs should be handled by their caller;
there is no implicit script-wide canvas registry or automatic disposal.

[N2 now adds](live-widgets.md) persistent calls, worker ownership, browser controls
with acknowledged revisions and disposal. N3 will connect that runtime to
steppable numerical jobs.
The [design document](development/live-calculation-canvas-design.md) describes
those proposed APIs; they are not part of the N1 implementation.
