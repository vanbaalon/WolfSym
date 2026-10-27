# Live calculation output

Bounded output for ordinary functions: progress, metrics, curves and portable figures. Python and script callers share the same state; controls and numerical job ownership are not implemented in N1. N2 adds imported worker functions, checkpoint controls and an explicit local-browser bridge; native Wolfbook controls remain unsupported.

## Canvas and script facade

- [`live.canvas`](live.canvas.md) — Create bounded named output slots; no worker, browser, server or kernel is started.

## Persistent runs and controls

- [`live.start`](live.start.md) — Start an imported function in an owned worker; return a LiveRun handle.
