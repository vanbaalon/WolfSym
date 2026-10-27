# R3a: bounded within-step polynomial events

27 October 2026. Baseline: `4cb3577`. **R3 is partially implemented.** This unit
improves event detection; it does not add general MP stiff integration, stiffness
diagnostics, Rosenbrock/SDIRK, state resets or a GPU backend. R3b remains next.

## Behavior

Endpoint signs can miss two crossings in a single accepted step and cannot
reliably find a grazing root. `ODEEvent(..., detection="auto")` now tries exact
root isolation on a supported event polynomial, with an explicit sign fallback.
`detection="sign"` retains the original behavior; `detection="polynomial"` raises
when the requested polynomial path is unavailable.

- Time-only symbolic polynomials work with all ODE backends. Roots are prepared
  once for the requested interval and reused within that solve.
- State-dependent symbolic polynomials compose the actual Taylor dense pieces.
  Other dense backends retain signs in auto mode. Only referenced state rows are
  converted, so an unrelated complex state does not disable a real event.
- Rational constants are preserved exactly. Other real constants and dense
  coefficients are frozen at guarded working precision and converted to exact
  binary rationals. Composition and root decisions then use exact arithmetic.
  This isolates roots of the **frozen polynomial**, not the unknown true ODE
  trajectory. Public time/state NumericValues remain approximate; certified=False.
- Root occurrences include `detection`, `multiplicity` and `polynomial_interval`
  (exact Fraction endpoints). The printed time may round outside that much finer
  polynomial interval. No global event-time accuracy bound is inferred.
- Direction follows integration order, including reverse solves. Grazing roots
  are emitted for direction=0 only; initial zeros retain their unconditional
  record/terminal behavior. Roots are sorted before terminal stopping. Shared
  exact step roots are deduplicated. Identically zero polynomials produce no
  additional discrete events after the initial record.
- `solution.event_detection` records polynomial/sign step counts, identically
  zero steps and fallback reasons per event. Joined solutions sum counters and
  retain branch metadata. Parameter-bound events currently lowered to callbacks
  retain the callback fallback; explicit polynomial mode rejects them.

Bounds: 256 expression nodes/1024 edges, nonnegative integer powers through 64,
isolated degree <=96 after removing an outer positive power, 32768 bits per input
coefficient, 100000 composition multiplication operations and 512 subdivision
nodes per step/event. High-degree repeated-root clusters can exhaust isolation;
auto mode reports this and uses signs, while strict mode raises. Callbacks,
nonpolynomial expressions and discontinuous predicates have no all-roots promise.
Boolean predicates are rejected. Event work is separate from the RHS evaluation
budget; cancellation remains cooperative around bounded operations/native calls.

## Algorithm and optimization

An early attempt to send every high-degree dense polynomial to the global real
root isolator spent excessive time on roots outside the step. The final path uses
existing square-free/native isolation through degree 16 and Bernstein/Descartes
subdivision on [0,1] above that. Zero sign variations exclude interior roots; one
proves one simple root. Exact endpoint checks handle rational roots, and bounded
bisection refines simple roots. Unresolved clusters are never declared root-free.
Outer positive powers are removed before isolation and restore multiplicity,
so a squared event does not needlessly double the root-polynomial degree.

Power-to-Bernstein conversion clears coefficient and binomial denominators with
a common positive scale. Half-interval de Casteljau subdivision uses integer
additions and shifts with a uniform positive scale. This preserves sign counts
and avoids repeated Fraction gcd work. Dense preparation is restricted to states
actually referenced by the event. No third-party source was copied.

## Correctness and timings

The [Python driver](../../tests/benchmarks/physics_r3_events.py) uses 2/20/100
states with y_i'=1 and event `(y_0-1/4)*(y_0-3/4)`. Taylor takes one step: sign
mode misses both events, polynomial mode finds both. The nonlinear control uses
`y'=-y^2, y(0)=1`, with grazing event `(y-3/4)^2` at t=1/3; it has no finite
polynomial lift. This control is validated at 30 and 50 digits, not 80 digits.

The [authored Wolfbook notebook](../../tests/benchmarks/physics_r3_events.wb)
runs NDSolveValue with matching precision goals, Interpolation detection and
IntegrateEvent=True, through the existing kernel. An initial fixture had a held
expression scoping error; it was corrected before the retained final measurements.
The final run produced no kernel messages and checks actual InterpolatingFunction
results before exporting. No downloaded notebook was executed.

| Case | Digits | States | WolfSymb ms | Mathematica ms | Events: WS / M |
|---|---:|---:|---:|---:|---:|
| Two crossings | 30 | 2 | 0.884 | 8.092 | 2 / 2 |
| Two crossings | 30 | 20 | 2.953 | 31.171 | 2 / 2 |
| Two crossings | 30 | 100 | 12.944 | 131.497 | 2 / 2 |
| Two crossings | 50 | 2 | 0.922 | 12.744 | 2 / 2 |
| Two crossings | 50 | 20 | 3.066 | 51.541 | 2 / 2 |
| Two crossings | 50 | 100 | 13.177 | 222.930 | 2 / 2 |
| Two crossings | 80 | 2 | 0.869 | 22.637 | 2 / 2 |
| Two crossings | 80 | 20 | 3.051 | 94.197 | 2 / 2 |
| Two crossings | 80 | 100 | 12.581 | 404.317 | 2 / 2 |
| Nonlinear grazing | 30 | 1 | 52.127 | 37.556 | 1 / 0 |
| Nonlinear grazing | 50 | 1 | 289.335 | 153.055 | 1 / 0 |

Both systems find the two linear crossings; WolfSymb is about 9–32× faster on
these deliberately simple full-solve controls. Taylor exactly represents their
linear trajectories in one step, while Mathematica's general solver has different
setup and stepping costs. This is **not a general ODE or stiff-solver speed claim**.
Python retains full event state vectors and dense solutions. Each median uses five
sequential repeats including first-call costs; input system construction is outside
the timer, and solve/event output construction is inside. Processes/kernel runs
were sequential on a shared macOS ARM64 desktop, not a dedicated benchmark host.
Python 3.14.6 and Mathematica 15.0.1 were used; Python peak RSS was 99 MiB. No native
binary or dependency was changed. Source/native/driver hashes are in the JSON.

The grazing rows are **not equivalent successful outputs**: Mathematica misses
the squared root in this configuration. Rewriting it as the simple event y=3/4
finds t=1/3, at about 35.8/145.7 ms for 30/50 digits, with time errors about
2.8e-29/1.7e-48. WolfSymb's squared-event time errors are about 3.3e-31/3.3e-51,
primarily public decimal rounding. These particular errors are independently
known from the analytic solution; they do not certify arbitrary events. Python
remains slower on the nonlinear control; further native polynomial preparation
is a candidate after profiling, not a delivered speed claim.

Raw data: [Python](../../tests/benchmarks/physics_r3_events_python.json),
[Mathematica](../../tests/benchmarks/physics_r3_events_mathematica.json).
Reproduce Python with `--output FILE --repeats 5`; run the authored notebook on an
existing Wolfbook kernel. Sign mode is a correctness baseline and must not be
reported as an equal-capability performance competitor.

Validation: **287 targeted Python tests**, including 24 new event tests, plus
five executed reference pages. Controls cover initial/end roots, reverse and
filtered directions, odd/even multiplicities, terminal domains, breakpoints,
nonlinear precision refinement, unused complex states, exact outside-boundary
roots, high-degree multiple crossings, explicit subdivision-budget failure and
ndsolve/interior-branch metadata. A pre-existing reference checker warning about
integrate_numeric remains outside these pages.

## Literature, credits and next unit

- Francesco Biscani and Dario Izzo, *Reliable event detection for Taylor methods
  in astrodynamics* (2022), [doi:10.1093/mnras/stac1092](https://doi.org/10.1093/mnras/stac1092),
  [arXiv:2204.09948](https://arxiv.org/abs/2204.09948): motivates polynomial event
  root isolation. [heyoka documentation](https://bluescarni.github.io/heyoka/tut_events.html)
  describes integrating event equations alongside the ODE. This unit instead
  composes bounded polynomial events with existing dense pieces; it does not port
  heyoka, its JIT, arbitrary analytic event integration or reset/cooldown machinery.
- Bernard Mourrain, Fabrice Rouillier and Marie-Françoise Roy, *The Bernstein Basis
  and Real Root Isolation*, MSRI Publications 52 (2005), 459–478,
  [primary text](https://library.slmath.org/books/Book52/files/24roy.pdf): sign
  variation and de Casteljau isolation. Original local implementation; the integer
  scaling is an arithmetic optimization, not a new root isolation method.
- Existing WolfSymb/FLINT root_intervals handles low-degree square-free isolation;
  Collins–Akritas/Descartes attribution and bundled dependency notices remain.
  [WhenEvent documentation](https://reference.wolfram.com/language/ref/WhenEvent.html)
  guides the independent Wolfram comparison. No proprietary algorithm is inferred.

Next: **R3b's work/precision study for general MP stiffness**, followed by a chosen
implicit implementation, Jacobian/factor validity and residual checks, stiffness
diagnostics and reduced RG/Higgs controls. The proposed 10²–10⁸ stiffness ratios,
2/20/100 states and 30/50/80 digits remain acceptance work for that solver; these
linear event controls do not satisfy it. Kværnø's
[ESDIRK construction](https://cds.cern.ch/record/848108/files/cer-002531442.pdf)
and the SciML methods in the literature ledger remain comparison candidates.
