# N3b — root, minimization and quadrature observers

27 October 2026. This extends [N3a](physics-n3-steppable-jobs.md) with synchronous,
immutable iteration events and an opt-in live bridge. Existing `RootResult`,
`MinimumResult` and `QuadratureResult` return types remain unchanged. No worker,
server, browser or Wolfram kernel starts when a solver or observer is imported.
Wolfbook and WolfSymb remain independently distributed; the companion is private.

## Supported boundaries

| Solver | Explicit opt-in | Events and limitations |
|---|---|---|
| `find_root` | `method="newton", observer=callback`, no bracket | Initial residual, accepted damped Newton iterates, final reason. Selects the existing portable loop instead of the opaque native scalar path. Scalar/system and machine/MP contracts otherwise remain the same. |
| `find_minimum` | `observer=callback` | Initial point, SLSQP major iterations, accepted Newton refinements/MP steps, final diagnostics. Quadratic direct solves emit initial/final only. A major iterate is not a promise of descent, feasibility or convergence. |
| `nintegrate` | `method="gauss-kronrod", observer=callback`, one finite real iterator, machine precision | Initial boundary, each completed user-specified segment, final diagnostics. Includes scalar/vector and complex integrands. Does not expose QUADPACK's internal adaptive panels. |

Brent/ITP/Halley/bracket root observers, maxima, multistart, MP/Arb/weighted/nested
quadrature and contours are explicitly rejected for observation in this packet.
Ordinary calls to those methods still work as before. Symbolic scalar Newton
with an observer can be slower than its ordinary native route: this is an
explicit portable-loop feature, not a callback inside the native solver.

`IterationEvent` has solver/phase, iteration and evaluation counts, working
precision, point, estimate, optional error estimate, optional computed interval,
and final reason. Numerical data are immutable tuples of decimal/complex **text**,
so callbacks never receive solver arrays or contexts and MP values do not pass
through a float. The root estimate is a residual norm. SLSQP iteration events
contain the point but no objective estimate: monitoring does not reevaluate the
objective or alter evaluation counts. Its final event includes the value after
independent stability diagnostics. Callback exceptions propagate; callbacks do
not restart a solver or implicitly modify its tolerances/problem parameters.

Quadrature segment estimates cover only the interval from the original start to
the last completed segment endpoint, in integration order. They are cumulative
estimates, not full-domain results or enclosures. The reported segment error is
the accumulated quadrature estimate, excluding source/interpolation/truncation
uncertainty and final serialization rounding. The final event includes the
solver's quadrature error and reason, while the normal result retains its full
separate error evidence. Failure during the next segment cannot advertise that
segment as completed. Breakpoints affect the numerical workload and tolerance
allocation; the observer does not introduce breakpoints automatically.

## Live use

```python
from wolfsymb.live.jobs import IterationObserver
from wolfsymb.numerics.roots import find_root

# Inside an importable worker receiving canvas=...:
observer = IterationObserver(canvas)
result = find_root(expression, variable, initial=1,
                   method="newton", observer=observer)
# Return bounded serializable fields, as usual for an owned worker.
```

Use a fresh observer for each solver invocation. It accepts observation controls
only, checkpoints after each notification and coalesces display updates. The
same call stack resumes after pause. There is no process checkpoint, restart or
serialization of native solver state. Setup, a line search, derivative/stability
work and one quadrature segment can run between notifications. A long such unit
can exceed stop grace and be terminated by the owned-worker runtime. Wall-clock
budgets include paused time.

Default retention is 64 events and 128 KiB, with at most 64 KiB per event and
4,096 point/estimate entries from solver emission. The final diagnostic is kept;
older events are evicted by count or bytes. A callback supplied directly by the
user can retain unbounded data; the solver itself does not collect history.
Live `run.partial_result()` after cooperative stop returns
`kind="iteration-diagnostics"`, the last event and bounded trace. This is **not a
converged root or optimum**, and a prefix integral is not the full integral.
Hard kills do not promise partial results. Scientific completion still comes
from the ordinary result's convergence/error/stability fields.

Runnable examples:

```sh
python examples/live_numerical_job.py root
python examples/live_numerical_job.py minimum
python examples/live_numerical_job.py quadrature
```

They start paused, print an explicit local URL and wait up to 120 seconds for
attachment/resume and completion. Use a browser or the isolated companion. The
example problems are small and can finish quickly after resuming. The script
opens no browser, installs no extension and does not change Wolfbook. New APIs
are Python callables; no new `.ws` callback syntax is claimed.

## Evidence and performance

**162 selected tests pass**, including 21 observer tests plus the existing live,
root, Halley, system-acceleration, quadrature, observable and constrained-
optimization suites. Tests cover machine/MP events, frozen state, identical
portable results/evaluation counts, failure propagation and budget exhaustion.
Real workers are paused/resumed deterministically and stopped both initially
and mid-iteration; their processes are reaped. A 10,000-event test retains at
most eight events/4 KiB under its configured cap. This is bounded-retention
evidence, not a process RSS or long-duration native-host soak.

Warm medians in milliseconds (Python 3.14.6, SciPy 1.18.1, macOS ARM64):

| Case | Ordinary WS | Discard observer | Live observer | Ordinary Mathematica |
|---|---:|---:|---:|---:|
| Root of x²−2, supplied callback Jacobian | 0.0401 | 0.0551 | 0.8170 | 0.0560 |
| Rosenbrock minimum | 1.0161 | 1.2049 | 2.6068 | 0.2744 |
| Gaussian integral over 16 explicit segments | 0.8991 | 0.9987 | 2.0358 | 47.3282 |

The final Python probe uses seven rotating batches of 100 complete solver calls,
with prepared inputs and warm caches. The live column includes actual file
mailbox checks and coalesced/terminal snapshot writes; process startup and UI
rendering are excluded. Discard callbacks add about 15/189/100 microseconds;
full live output adds about 0.78/1.59/1.14 ms over ordinary solves. Direct copying
of immutable event fields avoids recursive dataclass copying, but the preliminary
and final probes do not establish a consistent speedup, so none is claimed.

Mathematica 15.0.1 used five warm batches of ten, with default method selection,
no observers or live transport, and explicit per-segment `NIntegrate` calls.
WS minimization additionally performs its independent stationarity/stability
checks. Tolerances are documented in the drivers, not claimed to be identical
internal stopping rules. Root/quad absolute errors were below 5e-15; WS minimum
objective was about 5.6e-23. This is not an all-cases-faster result: live root and
minimum remain slower. The Gaussian example is favorable to WS, but an earlier
shared-context Mathematica probe took 12.48 ms rather than 47.33 ms; symbolic
setup, context and timing variability prevent treating that ratio as a general
quadrature speedup. The final reference ran with a separate `$Context` and
System-only context path to avoid pre-existing symbol-shadowing warnings.

Reproduce with `tests/benchmarks/physics_n3b_observers.py` and the adjacent `.wl`
driver (evaluate the latter through Wolfbook). The final JSON receipts include
source hashes; `physics_n3b_first_probe.json` preserves the preliminary Python
probe, not a causal optimization baseline. No native rebuild occurred. Mathematica
used the existing idle physics benchmark kernel; none was started/restarted and
the active notebook's source and unsaved content were left intact.

## Attribution and remaining work

The numerical algorithms are existing WolfSymb Newton code, SciPy SLSQP and
SciPy's QUADPACK interface. This packet adds observation/lifecycle contracts;
it does not introduce a novel optimizer or quadrature method, copy upstream code,
or add dependencies. Primary references are recorded in the
[credits register](numerical-methods-credits.md).

N3 now has ODE, scan and these bounded observer routes. Native scalar-root
callbacks, true adaptive-panel quadrature observation, broader method coverage,
long-duration lifecycle tests and durable recovery remain separate work. The
next planned numerical capability is N4 boundary-value collocation and branch
continuation; the private adapter's independent release gates remain open.
