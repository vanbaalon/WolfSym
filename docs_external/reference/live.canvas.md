# live.canvas

> `live.canvas(**kwargs)`  
> Create bounded named output slots; no worker, browser, server or kernel is started.
>
> `liveCanvas(title, path)`  
> Script: create a canvas with an optional atomic JSON snapshot file.
>
> `canvasText(c,key,text); canvasMetric(c,key,value); canvasProgress(c,fraction)`  
> Script: replace text, a metric or progress.
>
> `canvasSeries(c,key,points,maxPoints); canvasFigure(c,key,figure)`  
> Script: append a bounded coordinate batch or replace a portable Figure.
>
> `canvasFlush(c); canvasFinish(c); saveCanvas(c,path)`  
> Script: deliver pending state, mark completed, or save a frozen HTML view.

*Module:* `wolfsymb`

## Details

- Python constructor keywords: title="Calculation", sink=None (NullSink), max_bytes=16777216, max_slots=64, interval=0.1 and clock=time.monotonic. The clock is injectable for tests.
- Use c.text, metric, progress, table, figure and series. c.series(key,max_points=5000) retains a bounded tail; append(x,y) or extend(points) adds display samples. Batches and windows have a hard 10000-point limit.
- flush() rate-limits synchronous delivery. ready is a reporting hint: skip expensive display preparation until due. finish() forces final delivery. A function still returns its ordinary result.
- Snapshots own their JSON data. Updates coalesce by slot; run identity and monotonically increasing sequence reject cross-run/stale frames. The retained serialized state has a byte cap; this is not a process RSS limit.
- NumericValue metrics preserve decimal strings, precision, source and error fields. Coordinates/progress are finite machine numbers; script metrics preserve exact expressions as text.
- NullSink, TextSink(stream), SnapshotFileSink(path), snapshot(), to_html() and wolfbook_adapter() are available in wolfsymb.live. HTML/MIME output is a frozen offline snapshot, not an attached widget.
- WolfLiveWatch reads atomic JSON snapshots into an existing Wolfbook WBPrint output while its cell runs. It supports text/metrics/tables/curves; portable Figure specs remain available in HTML. Temporary WBPrint output clears on the next cell.
- No worker, controls, pause/resume, background I/O, automatic reconnect or numerical observer integration is provided in N1. See ../live-calculations.md for host setup and limitations.

## Examples

### Basic examples

```python
c = live.canvas(title="Residual", max_bytes=4096, max_slots=4, interval=0.1)
c.metric("residual", 0.01)
c.progress(0.5)
c.snapshot()["slots"]["residual"]
```
```text
= {'kind': 'metric', 'value': 0.01}
```

```python
trace = c.series("history", max_points=3)
trace.extend([(0, 1), (1, 0.1), (2, 0.01), (3, 0.001)])
c.finish()["status"]
```
```text
= completed
```

```ws
c := liveCanvas("Script calculation")
canvasText(c, "phase", "working")
canvasMetric(c, "exact result", 1/3)
canvasProgress(c, 1/2)
canvasSeries(c, "history", {{0, 1}, {1, 1/2}}, 100)
canvasFlush(c)
canvasFinish(c)
```
```text
LiveCanvas('Script calculation', status='running')
LiveCanvas('Script calculation', status='running')
LiveCanvas('Script calculation', status='running')
LiveCanvas('Script calculation', status='running')
true
LiveCanvas('Script calculation', status='completed')
```

## Returns

LiveCanvas; final numerical results remain the caller function's return values.

## Algorithms and credits

Original snapshot/coalescing and renderer implementation, reusing WolfSymb VisualSpec/WolfViz. Wolfbook contributors are credited for the existing WBPrint replacement-output transport. Jupyter display/comm protocols and anywidget informed the separation of output from future control transport; no source from those projects is ported and no dependency is added. See the N1 report and numerical-methods-credits.md.

## Guides

[Live calculation output](guide-live-output.md)
