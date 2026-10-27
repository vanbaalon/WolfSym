"""N1 live output, intentionally separate from persistent controls (N2)."""
from build_reference import entry

GUIDE=dict(name='live-output',title='Live calculation output',
    summary='Bounded output for ordinary functions: progress, metrics, curves and portable figures. Python and script callers share the same state; controls and numerical job ownership are not implemented in N1.',
    sections=[('Canvas and script facade',['live.canvas'])])

ENTRIES=[entry('live.canvas',[
    ('live.canvas(**kwargs)', 'Create bounded named output slots; no worker, browser, server or kernel is started.'),
    ('liveCanvas(title, path)', 'Script: create a canvas with an optional atomic JSON snapshot file.'),
    ('canvasText(c,key,text); canvasMetric(c,key,value); canvasProgress(c,fraction)', 'Script: replace text, a metric or progress.'),
    ('canvasSeries(c,key,points,maxPoints); canvasFigure(c,key,figure)', 'Script: append a bounded coordinate batch or replace a portable Figure.'),
    ('canvasFlush(c); canvasFinish(c); saveCanvas(c,path)', 'Script: deliver pending state, mark completed, or save a frozen HTML view.')],
    aliases=['liveCanvas','canvasText','canvasMetric','canvasProgress','canvasSeries','canvasFigure','canvasFlush','canvasFinish','saveCanvas'],
    setup='from wolfsymb import live\n',guides=['live-output'],
    summary='Bounded live text, metrics, progress, tables, curves and figure snapshots.',
    details=[
        'Python constructor keywords: title="Calculation", sink=None (NullSink), max_bytes=16777216, max_slots=64, interval=0.1 and clock=time.monotonic. The clock is injectable for tests.',
        'Use c.text, metric, progress, table, figure and series. c.series(key,max_points=5000) retains a bounded tail; append(x,y) or extend(points) adds display samples. Batches and windows have a hard 10000-point limit.',
        'flush() rate-limits synchronous delivery. ready is a reporting hint: skip expensive display preparation until due. finish() forces final delivery. A function still returns its ordinary result.',
        'Snapshots own their JSON data. Updates coalesce by slot; run identity and monotonically increasing sequence reject cross-run/stale frames. The retained serialized state has a byte cap; this is not a process RSS limit.',
        'NumericValue metrics preserve decimal strings, precision, source and error fields. Coordinates/progress are finite machine numbers; script metrics preserve exact expressions as text.',
        'NullSink, TextSink(stream), SnapshotFileSink(path), snapshot(), to_html() and wolfbook_adapter() are available in wolfsymb.live. HTML/MIME output is a frozen offline snapshot, not an attached widget.',
        'WolfLiveWatch reads atomic JSON snapshots into an existing Wolfbook WBPrint output while its cell runs. It supports text/metrics/tables/curves; portable Figure specs remain available in HTML. Temporary WBPrint output clears on the next cell.',
        'No worker, controls, pause/resume, background I/O, automatic reconnect or numerical observer integration is provided in N1. See ../live-calculations.md for host setup and limitations.'
    ],
    examples={'Basic examples':[
        'c = live.canvas(title="Residual", max_bytes=4096, max_slots=4, interval=0.1)\nc.metric("residual", 0.01)\nc.progress(0.5)\nc.snapshot()["slots"]["residual"]',
        'trace = c.series("history", max_points=3)\ntrace.extend([(0, 1), (1, 0.1), (2, 0.01), (3, 0.001)])\nc.finish()["status"]',
        '%ws\nc := liveCanvas("Script calculation")\ncanvasText(c, "phase", "working")\ncanvasMetric(c, "exact result", 1/3)\ncanvasProgress(c, 1/2)\ncanvasSeries(c, "history", {{0, 1}, {1, 1/2}}, 100)\ncanvasFlush(c)\ncanvasFinish(c)'
    ]},
    algorithms='Original snapshot/coalescing and renderer implementation, reusing WolfSymb VisualSpec/WolfViz. Wolfbook contributors are credited for the existing WBPrint replacement-output transport. Jupyter display/comm protocols and anywidget informed the separation of output from future control transport; no source from those projects is ported and no dependency is added. See the N1 report and numerical-methods-credits.md.',
    returns='LiveCanvas; final numerical results remain the caller function\'s return values.',
    trust='Sampled display data; does not certify the underlying calculation.',status='implemented')]
