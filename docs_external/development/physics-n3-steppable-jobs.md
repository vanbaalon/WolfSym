# N3a — accepted-step ODE jobs and parameter scans

27 October 2026. This is the first bounded N3 delivery. Root, optimization and
quadrature observers, stiff/MP stepping and persistent checkpoint recovery remain
future work. Ordinary `solve_ivp` and its `ODESolution` return type are unchanged.
The private companion stays independent of Wolfbook; no release is authorized.

## Delivered contracts

`wolfsymb.numerics.steppers.ODEStepper` uses SciPy's public DOP853/RK45 classes.
It accepts a real machine callback or prepared `ODESystem`, forward or backward
intervals, scalar local tolerances, a maximum step and evaluation/step budgets.
Calling `step()` advances one accepted step while retaining the same adaptive
solver, including its cached stages and step-size choice. This is an in-memory
state, not a serialized process checkpoint. No UI or worker starts on import.

`state` is a frozen `ODEStep(t, y, steps, nfev, step_size)`. Callbacks receive
copied numerical arrays and observers receive immutable accepted states.
Recursive observer stepping is rejected. An observer exception propagates after
the accepted step has been committed; the caller may continue. An RHS exception
terminates that stepper. Evaluation/step exhaustion produces `limited` with the
last accepted state, never a fictitious endpoint at the requested final time.

`result()` is a detached JSON-compatible endpoint record with requested and
computed intervals, tolerances, diagnostics and a bounded tail of accepted nodes.
It is **not an interpolating solution**, and a truncated trace does not cover the
whole computed interval. At most 10,000 nodes and 65,536 state components are
retained; defaults are 256 nodes, 100,000 steps and 1,000,000 RHS evaluations.
These are work/storage limits, not an OS memory cap. Local tolerances and step
size are reported; a certified/global error estimate is not available.

`wolfsymb.live.jobs.run_ode(stepper, canvas=...)` checks controls at accepted-step
boundaries and coalesces live output. Pausing does not reconstruct the integrator.
It permits observation declarations only: changing the RHS silently would
invalidate cached derivatives. Start another run for a different static IVP.
The displayed trajectory is the first component at reporting times, with its
own 256-point tail. It is not the complete accepted mesh. A returned numerical
`status` must be checked even when the worker lifecycle says `completed`:
finishing a budget-limited job does not mean reaching the requested endpoint.

`parameter_scan(function, points, canvas=...)` calls `function(point, controls)`
with immutable applied values. Edits affect the next point; each scalar result
records its point, values and revision. The list is finite (default 1,000 points,
maximum 10,000), and retained result data is capped at 512 KiB before the worker's
separate transfer cap. The current point cannot be interrupted cooperatively.
A long point remains subject to the worker's stop grace and hard deadline.

Cooperative cancellation carries a bounded partial result through
`run.partial_result()`, separately from `run.result()`. The snapshot exposes
`partial_result_available`; close/disposal retains that in-memory result.
Hard kills, crashes, late cancellation after the job returns, and an oversized
partial transfer need not produce a partial result. The last display may still
survive. No numerical completion is inferred from that display.

## Use

Run `python examples/live_numerical_job.py ode` or use `scan`. Both explicitly
start an owned worker, pause it, print its local URL and wait. Attach a browser
or the private companion, then Resume before the 120-second deadline. No browser,
Wolfram kernel, extension installation or automatic reconnection is launched.
The companion still opens beside the notebook; this does not implement inline
Wolfbook cells or qualify Wolfbook compatibility.

A custom importable worker can construct its own `ODEStepper` and call `run_ode`.
A synchronous caller can use `step()`/`result()` without a canvas. Scan callbacks
remain local to the owned worker; only bounded JSON crosses the process boundary.
These new helpers are Python APIs; no new `.ws` aliases or package-wide exports
are claimed. Existing `liveStart` can invoke the example worker by module name.

## Validation and performance

- **39 Python tests pass** across live output, runtime and jobs. They cover exact
  equality with SciPy's accepted mesh, both directions and methods, immutable
  observers, recursive-step rejection, callback mutation, work budgets, numerical
  failure, real-worker pause/resume, cancellation/partial data, scan revisions,
  shutdown, and the existing host/runtime regressions.
- **11 Node tests pass**, including two new failure tests: malformed/truncated/
  oversized replies, frozen last snapshot after a disconnected backend, stopped
  polling, and cancellation of an in-flight command during panel close.
- Native VS Code 1.142.0 smoke also passes with the updated N3 runtime and the
  existing driven-oscillator fixture: real webviews, two workers, control edits,
  shared panels and disposal. `tests/benchmarks/physics_n3_adapter_receipt.json`
  records worker/host/editor cleanup and source hashes. This is a compatibility
  regression check, not a native N3 numerical UI or Wolfbook qualification.
- An unchanged command mailbox now avoids repeated parsing and history traversal.
  It still checks parent ownership and the mailbox's inode/mtime/size at every
  checkpoint; atomic replacement is detected even with equal size and timestamp.
  New-change/button flags do not replay on cached reads. ControlState attributes
  as well as their values are immutable.

Warm medians, five repetitions; identical oscillator endpoint request, maximum
step .02, local relative/absolute controls 1e-9/1e-12:

| End time | Direct SciPy stepping | New stepper | Live before | Live after | Mathematica NDSolveValue |
|---|---:|---:|---:|---:|---:|
| 10 | 9.61 ms | 14.58 ms | 27.10 ms | 18.76 ms | 0.559 ms |
| 100 | 98.71 ms | 146.41 ms | 267.28 ms | 179.71 ms | 2.649 ms |

The mailbox optimization improves the live path **1.44–1.49x** in these probes.
Checked RHS copies/validation and frozen accepted states still cost about 48–52%
over raw SciPy; live reporting/checkpoints add about 23–29% over the stepper.
**Mathematica remains much faster**, about 34x/68x relative to the live path.
This is a diagnostic comparison, not equal algorithms: Mathematica selects its
method and builds an interpolating solution internally; our result keeps an
endpoint and bounded trace. Both meet an independently checked 1e-8 endpoint
error threshold (observed WS <=6.2e-15; Mathematica <=1.1e-9). Cold import/process
startup, browser rendering and communication latency are excluded from timings.
There is no faster-than-Mathematica claim.

At 1,001/10,000 accepted steps with a 64-node tail, tracemalloc retained
26,336/26,368 bytes (peaks 27,650/27,682). This checks Python stepper storage only,
not native RSS, process-wide memory, or a long-duration UI soak. No GPU path is
used: tiny sequential adaptive IVPs do not provide a justified accelerator batch.

The Python probe is `tests/benchmarks/physics_n3_jobs.py`; before/after and
Mathematica JSON receipts sit beside it. The `.wl` comparison ran through Wolfbook
on the existing idle physics benchmark kernel, without starting/restarting any
kernel or editing the active notebook. Versions: Python 3.14.6, SciPy 1.18.1,
NumPy 2.5.4, Mathematica 15.0.1, macOS ARM64. Tests use the existing isolated native
build; no shared native module was replaced. All test-owned workers were reaped.

## Attribution and next work

SciPy supplies the numerical implementation; this packet adds lifecycle,
validation and bounded observation around its public interfaces. See the
[credits register](numerical-methods-credits.md) for SciPy, Hairer–Nørsett–Wanner,
and Dormand–Prince attribution. No numerical source was copied or vendored.

Next: general iteration observers for root/optimization/quadrature, broader
failure/lifecycle and memory soak tests, then N4 boundary values/continuation.
A measured native stepper for prepared RHS programs is the performance direction;
merely changing the UI transport cannot close the arithmetic gap above. Stiff,
complex and MP steppers, dense-output retention, events, driven RHS cache
invalidation and durable resume each require their own numerical contracts.
