# Physics Stage 7 — ODEs, events and shooting

Implemented 2026-10-27. PW-07.1–5 are implemented within the bounded contracts
below. The original RG trajectory remains blocked by its literal initial stop
condition; this is not reported as a reproduction of the paper's results.
No WolfNum/GPU backend is used.

## Public behavior

- `ODESystem` prepares symbolic first-order equations, exact parameter bindings,
  state Jacobians and structural sparsity, or explicit-precision callbacks.
  `ndsolve` lowers isolated higher derivatives through order eight, validates
  initial conditions, and chooses reverse time when conditions are at the upper
  endpoint. Missing/duplicate conditions, unbound symbols, singular initial
  values, mass-matrix systems and delays are rejected.
- `solve_ivp` provides DOP853, Radau and BDF at machine precision. Nonholomorphic
  complex systems are split into real variables, including stiff methods; a
  complex analytic Jacobian is not assumed. SciPy's low-level step interface
  supplies actual accepted-step limits and reusable dense output.
- Higher precision uses analytic Taylor coefficients compiled from the symbolic
  expression DAG. Supported recurrences cover arithmetic, fixed powers,
  exp/log/sin/cos and real/imaginary/conjugate operations. A short low-order trial
  avoids constructing unnecessary coefficients for slowly varying flows; tail
  estimates and independent defects at three points control step rejection.
  Unsupported analytic DAGs and arbitrary-precision callbacks fall back to
  mpmath's Taylor implementation, whose callback must honor elevated `ctx`
  precision. Discontinuous inputs require declared breakpoints.
- Autonomous polynomial systems with **exact finite monomial closure** use an
  exponential of the lifted system. Closure is bounded by 48 monomials and degree
  eight; unsuccessful closure is abandoned, never truncated. This handles the
  nominated nonlinear stiff problem `u'=-1000*u+v^2, v'=-v` by adding `v^2`.
  SciPy evaluates machine exponentials; the existing native Arb matrix exponential
  accelerates multiprecision evaluation. This is a bounded stiff route, not a
  general arbitrary-precision implicit solver.
- `ODESolution` records actual/requested domain, integration orientation, local
  tolerances, steps, evaluations, termination reason and working precision.
  Dense first derivatives differentiate the interpolation itself. Components
  adapt to `NumericFunction` and can be sampled or reused by `find_root`.
  `restart` starts at the actual endpoint, with explicitly supplied new options.
  Extrapolation and precision promotion are rejected. Work exhaustion returns a
  partial solution; converted `NDSolve` raises on incomplete integration.
- Continuous real zero events support terminal/nonterminal and directional
  detection. Direction follows integration order, including backward integration.
  Initial zero events are recorded immediately. Safeguarded secant/bisection
  localizes sign changes; tangencies and multiple crossings inside one accepted
  step are not guaranteed. Declared breakpoints force one-sided evaluation and
  restart. Boolean predicates are rejected rather than interpreted as zeroes.
- Converted `NDSolve` returns reusable rule-style components; `NDSolveValue`
  returns component functions. `y[t]/.First[s]`, later time substitutions and
  first derivatives work in the WolfSymb session. The Mathematica bridge displays
  ``WolfSymb`ODESolutionData`` metadata; it does **not** serialize a native Wolfram
  `InterpolatingFunction`. Keep sampling in the bridge session. Supported
  `WhenEvent[g==0,"StopIntegration",Direction->…]` becomes a terminal zero event.
  Legacy `EventLocator`/Boolean actions receive a diagnostic. The compatibility
  alias `StiffnessSwitching` selects BDF, not automatic method switching.
- `shooting_solve` composes flow evaluation and the existing local root solver.
  Boundary residuals may include a norm-accumulator state. Explicit multiple
  shooting nodes add state unknowns and continuity residuals. A measured
  finite-perturbation flow amplification check rejects unstable single shooting;
  this is a diagnostic, not a rigorous condition bound.

Working precision and local tolerances are not global error guarantees. Results
remain `certified=False`, `accuracy_digits=None`; Arb's internal point exponential
cannot certify all initial-data, interpolation and shooting errors. Callback
Taylor arithmetic is not counted as extra RHS calls; work counters count actual
calls and accepted steps. Cancellation is cooperative around Python/backend calls.

## Source-grounded RG validation

The read-only source is Astrid Eichhorn, Zois Gyftopoulos and Aaron Held,
[Quark and lepton mixing in the asymptotically safe Standard Model](https://arxiv.org/abs/2507.18304),
`RG-flow-Integration_v2.nb`. The exact local snapshot and selected cell texts are
recorded in [the source manifest](../../tests/benchmarks/physics_stage7_sources.json).
SHA-256: `9c760e30815493122e8db4e694bc9ff7d41f3dc44c35a7e3db554be8ce530886`.
The downloaded notebook was never executed. The arXiv page may change; the hash,
not the current web version, identifies the transcription evidence.

The authored arithmetic transcription preserves `t=Log[mu]`, the Planck switch
at `Log[10^19]`, `Fg2=9749/10^6`, `Fy2=-327/10^6`, and the source's 20-state
Yukawa/mixing order. The printed PMNS betaN term `No*(1-No-M)` is retained; no
physics correction to its difference from the CKM expression is asserted.
Tiny initial couplings down to roughly 1e-129 are normalized by their original
scales so absolute tolerance cannot simply discard their evolution.

The original selected initial set has `yt=4.58839e-36` and
`yb=0.0968781637255882…`. Its literal stop condition
`Abs[yt]>ytinitial || Abs[yb]>ytinitial` is already true. Thus a full trajectory
with the original stopping semantics cannot be used as the intended flow
acceptance test. The implementation diagnoses unsupported legacy event semantics;
we do not silently repair the threshold or claim completion of that reproduction.

The labelled 20-component UV benchmark covers `60000 -> 59999.9`, with the
original stop disabled and UV gauge values fixed (`g2=g3=0`). The omitted squared
couplings are about 3.32e-509 and 2.28e-509 at the start. A separate short-window
run of the full gauge equations with the original initial parameter set agrees
with the reduced 80-digit result to 4.75e-50. Precision refinement at 30/50/80
working digits gives maximum 30-vs-80 difference 4.64e-30 and 50-vs-80 difference
4.75e-50 in the **normalized** state. These are measured point comparisons, not
rigorous global bounds. The independent Mathematica solve agrees at 50 digits
within 4.75e-50. See [refinement evidence](../../tests/benchmarks/physics_stage7_refinement.json).

## Mathematica comparison and optimization

Authored equations were run through Wolfbook in an existing kernel, in short
bounded batches. The driver and saved notebook are
[physics_stage7.wl](../../tests/benchmarks/physics_stage7.wl) and
[physics_stage7.wb](../../tests/benchmarks/physics_stage7.wb).
All 18 final comparisons pass numerical agreement gates. Timings are warm public
solve plus dense samples, median of five, with prepared systems/equations and no
solved-answer cache. Machine goals are 10 digits and multiprecision goals are 40
at 50 working digits. Startup and symbolic preparation are excluded on both sides.
Python's public numeric result materialization is included. Versions are in the
frozen JSON records. Ratios above one favor WolfSymb.

| Fixture | Working digits | WolfSymb ms | Mathematica ms | Ratio |
|---|---:|---:|---:|---:|
| oscillator | 15 | 0.091 | 0.611 | 6.69× |
| stiff-nonlinear | 15 | 0.068 | 0.618 | 9.11× |
| nonlinear | 15 | 0.908 | 0.202 | 0.22× |
| backward | 15 | 0.049 | 0.186 | 3.82× |
| complex | 15 | 0.970 | 0.212 | 0.22× |
| event | 15 | 0.175 | 0.254 | 1.45× |
| breakpoint | 15 | 1.033 | 0.223 | 0.22× |
| oscillator | 50 | 0.724 | 53.517 | 73.93× |
| stiff-nonlinear | 50 | 0.986 | 0.299 | 0.30× |
| nonlinear | 50 | 16.475 | 40.041 | 2.43× |
| backward | 50 | 0.510 | 28.356 | 55.62× |
| complex | 50 | 2.419 | 52.881 | 21.86× |
| event | 50 | 0.615 | 3.611 | 5.87× |
| breakpoint | 50 | 8.230 | 5.513 | 0.67× |
| large-64 | 15 | 6.931 | 4.199 | 0.61× |
| large-256 | 15 | 19.619 | 15.436 | 0.79× |
| rg-uv-20 | 15 | 1.471 | 3.615 | 2.46× |
| rg-uv-20 | 50 | 101.780 | 477.374 | 4.69× |

These are fixture results, not universal performance claims. The 50-digit stiff
row compares the same finite polynomial lift with Mathematica `MatrixExp`, **not**
a completed `NDSolve` run. Its tested high-precision NDSolve configurations failed
or exceeded the short-batch budget; no speedup is assigned to those attempts.
The valid MatrixExp baseline is faster than our public ODE wrapper.

Initial Mathematica default dense output failed accuracy/domain gates, despite
plausible timings. Those values are excluded; the retained initial attempt is
labelled failed evidence. The accepted settings use `InterpolationOrder->All`,
high-precision `Extrapolation`, and explicit `s=1-t` reparameterization for the
backward baseline. The complex baseline splits real and imaginary parts.
A malformed exploratory stiff equation was corrected before final comparisons;
its timings have no evidentiary value.

Optimization removed repeated NumericFunction wrapping for machine callbacks,
used native Arb for lifted exponentials, and introduced the low-order Taylor
trial. During development the 256-component callback case fell from roughly
57 ms to about 20 ms, and the 50-digit RG case from roughly 550 ms to about
100 ms. Final recorded timings above remain authoritative: several machine cases,
large callback systems and the piecewise multiprecision callback still lose to
Mathematica. No claim of a general speed lead is made.

## Validation and boundaries

The focused suite covers analytic oscillators, machine stiff backends, the
30/50/80-digit nonlinear stiff lift, nonclosed nonlinear Taylor flow, complex
nonholomorphic equations, backward evolution, event localization, initial events,
breakpoint direction/restart, independent dense defects, a lacunary forcing
counterexample, precision rejection, work limits and cancellation. Shooting
recovers the Dirichlet eigenvalue pi^2 and unit integral norm; single shooting
of `y'=30y` fails amplification while six segments succeed. Shooting is checked
against analytic truths; it has no matched timing claim in the table above.

Selected regression gate: 269 tests (33 focused ODE cases), excluding the old
all-stage audit expectation test. The audit contains six pre-existing stale
expectations from earlier stages; Stage 7's NDSolve row is updated and passes.
All Stage 7 reference examples execute during generation. The broad help-coverage gate also exposes pre-existing missing stieltjes_gamma/stieltjesGamma records and six older option-example gaps; none comes from Stage 7. Reproduce with the environment's
installed extension, NumPy/SciPy/mpmath, then run:

```sh
python -m pytest -q tests/unit/test_numerics_ode.py
python tests/benchmarks/physics_stage7.py --verify-only
python tests/benchmarks/physics_stage7_refinement.py
```

No PDE/FEM, DAE/mass-matrix solve, delay equations, general implicit MP stiff
solver, event side effects, general tangency detection or native Wolfram
InterpolatingFunction serialization is claimed. Full long-range RG reproduction
requires resolving the original stop-condition ambiguity. Algorithm/backend
attribution is in [numerical-methods credits](numerical-methods-credits.md).
