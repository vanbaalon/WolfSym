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

GUIDE['summary'] += ' N2 adds imported worker functions, checkpoint controls and an explicit local-browser bridge; native Wolfbook controls remain unsupported.'
GUIDE['sections'].append(('Persistent runs and controls',['live.start']))
ENTRIES.append(entry('live.start',[
    ('live.start(function, *args, **kwargs)', 'Start an imported function in an owned worker; return a LiveRun handle.'),
    ('live.LiveSession(max_runs=1, max_commands=256, stop_grace=1.0, view_grace=5.0)', 'Explicit owner for bounded runs and the optional local-browser bridge.'),
    ('session.start(function, *args, title="Calculation", wall_seconds=45, max_bytes=16777216, max_result_bytes=1048576, **kwargs)', 'Start an importable module:function with JSON arguments; the worker supplies canvas.'),
    ('session.serve(run)', 'Return a loopback capability URL for live controls; do not open a browser.'),
    ('liveStart(function, args); liveServe(run); liveSnapshot(run)', 'Script: start a worker, expose its browser view, or obtain an owned snapshot.'),
    ('liveSet(run, rules, revision); livePause(run); liveResume(run); liveStop(run)', 'Script: submit validated edits or lifecycle commands.'),
    ('liveResult(run); liveDispose(run)', 'Script: wait for a JSON result or dispose the owned worker.')],
    aliases=['liveStart','liveServe','liveSnapshot','liveSet','livePause','liveResume','liveStop','liveResult','liveDispose','live.LiveSession','live.LiveRun'],
    setup='from wolfsymb import live\n',guides=['live-output'],related=['live.canvas'],
    details=[
        'The first contract accepts importable top-level functions or module:function strings. Closures, live Expr contexts, file handles and arbitrary Python objects are not serialized. Arguments are finite JSON (64 KiB); results have a separate bounded transfer budget.',
        'A worker function declares canvas.slider, number, select and button controls before its first canvas.checkpoint(at=...). A checkpoint returns immutable applied values, revision, changed(key) and pressed(key). It is a cooperative safe point, not a native-stack suspension.',
        'Policies observation, algorithm and driven label the mathematical meaning. Changes to a static problem require a new run; no automatic solver restart or derivative invalidation is claimed.',
        'run.set_parameters(values, expected_revision=...) validates an atomic transaction. An accepted acknowledgement is distinct from applied status. Duplicate IDs do not apply twice; stale revisions and cross-run commands are rejected. Final history records effective checkpoints.',
        'Machine sliders/numeric fields validate bounds. Number fields with digits use exact integer/rational strings or sufficiently long decimal text, retaining that text rather than silently upgrading a JavaScript float.',
        'run.pause/resume/stop submit commands; wait/result wait for worker completion. close is idempotent. A non-cooperative owned worker is killed after stop_grace and its in-memory state is marked lost. No shared kernel or unrelated process is interrupted.',
        'The session caps handles as well as workers; close/release an old run before starting another. Each run has a wall-clock deadline. Display, command and result budgets do not impose an OS RSS limit.',
        'Browser views heartbeat; the last disconnected view cancels after view_grace unless it reconnects. Terminal views retain their final display. Explicit session.close removes the transport and owned workers. No persistent detach or restart-from-disk is implemented.',
        'Snapshots include applied/requested revisions, control history, input and function-source provenance. run.to_html() exports frozen values, the canvas and embedded run metadata; it never starts a worker or reconnects automatically.',
        'Wolfbook remains a read-only output host. Native notebook controls and optional Jupyter/anywidget comm adapters require separate host integration. The implemented bidirectional host is the explicit loopback browser bridge.'
    ],
    examples={'Basic examples':[
        'with live.LiveSession() as session:\n    run = session.start("wolfsymb.live.examples:driven_oscillator", steps=20, delay=0)\n    result = run.result(timeout=5)\nresult["steps"]',
        '%ws\nr := liveStart("wolfsymb.live.examples:driven_oscillator", {20, 0})\nanswer := liveResult(r)\nliveDispose(r)'
    ]},
    algorithms='Original subprocess, atomic mailbox and local-browser transport, reusing the N1 canvas and WolfViz. anywidget AFM (Trevor Manz and contributors) informed model/view cleanup; Project Jupyter documents busy-kernel message constraints; Microsoft VS Code documents renderer-to-extension messaging. No source is ported and no new runtime dependency is added. See physics-n2-live-controls.md and numerical-methods-credits.md.',
    returns='LiveRun; result() returns the JSON result after completion. Sessions and runs are context managers.',
    trust='Control transport and sampled diagnostics; does not certify a solver or silently change its precision.',status='implemented'))
