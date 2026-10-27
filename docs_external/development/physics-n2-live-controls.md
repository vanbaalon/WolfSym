# N2: owned calculations and checkpoint controls

27 October 2026. Baseline `286dc2b`. [User guide](../live-widgets.md),
[reference](../reference/live.start.md), [example](../../examples/live_widget.py).

Implemented: importable Python functions in owned worker processes; Python and
script handles; sliders, bounded number fields, selectors and counted buttons;
atomic validated edits; requested/applied revisions; cooperative pause/resume,
priority stop, bounded history and deadline enforcement; local-browser controls;
view grace/reconnect; frozen export and input/source provenance. No new package
dependency or shared-kernel mutation is required.

The tested bidirectional host is an **explicit loopback browser bridge**. N1's
Wolfbook watcher remains read-only. Native Wolfbook and optional anywidget/Jupyter
adapters are in the [host ticket](live-host-integration.md). The earlier plan's
avoidance of an independent dashboard framework is preserved: this narrow
standard-library transport reuses WolfViz and the N1 renderer. Its local HTTP
service is explicit, not silently started by canvas construction or display.

## Runtime contract

Each worker owns its native context. A new interpreter receives only a bounded
JSON job description and imports the named function. No forked native objects,
notebook closure pickling, source upload, control-text evaluation or shared global
interrupt is used. The parent accepts commands independently of compute, writes
an atomic bounded mailbox, and reads atomically replaced worker snapshots.
The worker applies commands only at explicit `canvas.checkpoint(at=...)` calls.

Accepted commands and applied control state are distinct. Parameters are applied
as validated transactions; duplicate command IDs are idempotent and stale or
cross-run edits are rejected. Buttons count pulses for delivery when a checkpoint
returns; acknowledgement is not a general callback completion guarantee. Applied
history records the effective checkpoint and revision. Old display slots retain
their last-update revision, even when control values change while paused.

One retained run per session is the default. The command history caps at 256
commands and 128 KiB; stop remains available when ordinary commands are refused.
A canvas defaults to 16 MiB, a result to 1 MiB and a run to 45 seconds. These are
transfer/ownership bounds, not a hard OS memory ceiling for arbitrary user code.
Native expression serialization, steppers, automatic restart for changed static
problems, cross-process solver checkpoint restoration and indefinite detach are
outside this packet. Functions must not spawn unmanaged child processes.

Disposal is idempotent. Graceful stop uses the checkpoint mailbox; after grace,
the parent terminates its own non-cooperative worker and reports lost in-memory
state while retaining the last display. Normal interpreter exit reaps workers.
The worker also has a parent-death guard; a native call holding the GIL can delay
that guard after an abrupt parent crash. This limitation does not affect the
independent parent's stop/deadline enforcement while it remains alive.

## Validation

42 focused Python tests passed across live runtime/output, script regression and
VS Code extension tests. The new reference pages' examples also run. Coverage
includes deterministic pause/resume equality, atomic validation, duplicate button
commands, stale and cross-run edits, precision-text rejection, declared step
validation, worker exception/crash/result-budget failures, stop priority after
history exhaustion, a blocked worker, two independent runs, reconnect grace,
last-view expiry, normal and abrupt parent exit, explicit disposal, static
provenance export, script handles, and HTTP Host/Origin/run identity checks.

Testing caught an interpreter-exit ordering issue: `TemporaryDirectory`'s global
finalizer could delete the mailbox before the runtime's atexit cleanup. The owner
now removes its directory explicitly **after reaping the worker**. Normal-exit
testing requires both worker disappearance and no ignored atexit exception.
The abrupt-parent test confirms the guard for a blocking call releasing the GIL;
it does not claim to interrupt a GIL-holding native call after parent death.

The [browser receipt](../../tests/benchmarks/results/physics-n2-browser.json)
uses Chromium and the actual HTTP transport/worker, not mocked responses. It
checks pause with an unchanged step, an edit applied while paused, button
acknowledgement, stable control DOM, a second view of the same run, survival after
one view closes, resumed progression and targeted stop. The final UI was visually
inspected. Browser teardown and the finite host fixture close their resources.
An early fixture closed its server before the last browser poll; it now allows
a bounded final-delivery interval. The user example does the same.

## Measurements

[Raw sequential measurement and source hashes](../../tests/benchmarks/results/physics-n2-runtime.json)
record macOS ARM64 and Python 3.14.6. Twenty samples are used for each control
latency distribution. These are local observations, not hard real-time promises.

| Measurement | Observed |
|---|---:|
| Spawn to first worker output | 259 ms |
| HTTP acceptance with blocked worker, median / p95 | 0.91 / 10.92 ms |
| Command to applied checkpoint, median / p95 | 24.07 / 26.55 ms |
| Non-cooperative stop with 150 ms grace | 165 ms |
| Worker resident memory | 90.62 MiB |
| Parent peak resident memory | 98.55 MiB |
| Final 20-command snapshot | 10,950 bytes |

The blocked fixture uses `time.sleep` as a bounded non-cooperative stand-in; the
latency measurement is about the independent parent dispatch, not the numerical
speed of a native solver. The sequential benchmark verifies both workers are
reaped and the host thread is closed. No Mathematica speedup is claimed: N2 adds
control/lifecycle infrastructure, not a new numerical algorithm. N3 will measure
observer/stepper overhead on actual solver workloads, including disabled output.

## Reproduction and remaining work

```sh
python -m pytest -q tests/unit/test_live_runtime.py tests/unit/test_live_output.py tests/unit/test_script.py tests/unit/test_vscode_extension.py
python tools/build_reference.py --check live.canvas live.start
python tests/benchmarks/physics_n2_runtime.py
# In a separate terminal; finite 45-second maximum:
python tests/benchmarks/physics_n2_host.py /tmp/physics-n2-url
NODE_PATH="$PWD/graphics/node_modules" node tests/benchmarks/physics_n2_browser.cjs /tmp/physics-n2-url /tmp/physics-n2-controls.png
```

Use an installed/tested native extension and the existing graphics test tooling;
no downloaded notebooks or new Wolfram kernels are involved. URL files are local
capabilities and are intentionally absent from committed receipts. The existing
unresolved `integrate_numeric` reference link and seven pre-N1 script-example
coverage gaps are unchanged; new N2 names have executed examples.

Next: N3 accepted-step ODE observation/stepping and a parameter scan, with ordinary
return types unchanged, honest partial domains, precision/error provenance,
repeatable pause/resume and measured monitoring overhead. The host adapter ticket
can proceed independently. Method/source credits are in
[numerical-methods-credits.md](numerical-methods-credits.md).
