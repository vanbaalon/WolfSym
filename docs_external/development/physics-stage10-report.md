# Stage 10 — rational differential systems and integrated physics workflows

27 October 2026. PW-10.1–PW-10.4 delivered for the bounded class below.
PW-10.5 has eight passing, independently checked fixtures; four are explicitly
labeled analogues. Source reductions and whole-notebook replays are different
claims: **no whole downloaded notebook is reported as replayed**.

## Implementation and reuse audit

`RationalLinearSystem` represents homogeneous `Y'=A(x)Y` over exact Q(x), after
explicit rational parameter specialization. A verified rational cyclic gauge
maps the matrix system to the existing scalar `LinearODE` engine. The default
rank bound is 8; an explicit `max_dimension` up to 32 is supported and stress
checked. Coordinate rows are tried first, then a bounded polynomial family;
users can supply a cyclic row. Failure is explicit.

The audit found that `calculus.frobenius` deliberately omits obstructed logarithmic
branches, whereas `hypergeom.continuation.LocalBasis` and `cpp/holonomic` already
provide complete canonical logarithmic groups, majorant bounds, connections and
monodromy. Stage 10 therefore adds exact rational coefficients to that same basis
convention and conjugates certified scalar transport. It does not replace the
engine, repurpose a truncated series as a global solution, or duplicate `germ`'s
hypergeometric-specific function identity claims.

The exact identity `C'+CA=BC` is checked after uncoupling. Every scalar logarithmic
recurrence equation, including resonance compatibility, is checked. Physical,
scalar and gauge singularities are retained separately. A rational gauge may
introduce apparent poles: general paths must avoid them. Constant systems bypass
the gauge during transport and use the existing certified Arb matrix exponential.

Ordinary points infer their indicial roots. At singular points of order above two,
explicit candidate roots may be required; exact deflation verifies completeness.
Rational exponents and theta coefficients support exact series. The scalar Fuchs
criterion allows derivative companions with higher matrix poles but rejects
irregular points. General Stokes analysis, parameter case decomposition, arbitrary
nonrational coefficients and global connection through apparent poles remain gaps.

## Public contract

- Python: `RationalLinearSystem`, `dsolve_linear`, `SystemLocalBasis`,
  `LinearSystemSolution`, `SystemTransport`; scalar construction accepts
  low-derivative-first coefficients or `LinearODE`, and `ThetaOperator.to_d()`.
- Script: `dsolveLinear`, `linearSystemValue`, `linearSystemSeries`.
- Mathematica conversion: selected `DSolve[...,{f[x],g[x],...},x]` returns the
  documented solution/system **object**, not replacement rules. The converter
  records this partial semantic mapping. Scalar DSolve retains its existing route.
  The bridge displays metadata and exports values as exact rectangular `Interval`
  enclosures, not fabricated executable Wolfram functions.
- Exact Gaussian rational initial values, or exactly rank-many scalar linear
  boundary conditions, select a solution. Boundary solves are recomputed during
  precision escalation, with ball inverse/residual checks. Unsupported forcing,
  nonlinear systems, higher-order coupled syntax and DAEs fail explicitly;
  higher-order scalar operators use `from_scalar`.
- Local scalar coefficient order precedes differentiation and gauge conversion.
  `series_exact` is a truncation; `evaluate` invokes the certified full local engine.
  The local basis generally is not identity-normalized in original coordinates.
- Paths retain their vertices, normalization and winding word. For algebraic
  non-Gaussian singularities no compact word is claimed; segment intersections
  are still checked exactly. Connection singular endpoints resolve to ordinary
  overlap points. Monodromy uses the column convention `Phi -> Phi M`.
- The enclosure target is `radius <= 10^-digits * max(1,|Re(mid)|,|Im(mid)|)`.
  Attempts use `digits+10,+30,+70,+150`; exhaustion raises. Condition estimates
  are midpoint 1-norm diagnostics (LAPACK, 30-digit mpmath fallback for severe
  conditioning), not a bound or the criterion certifying accuracy.

Examples: [`examples/physics_stage10.py`](../../examples/physics_stage10.py) and
[`examples/physics_stage10.ws`](../../examples/physics_stage10.ws).
The [reference guide](../reference/guide-rational-systems.md) specifies the API.

## Verification

The focused new tests cover an ordinary oscillator, nilpotent and fractional
Jordan residues, integer-resonant logarithms, scalar/system round trip, parameter
specializations including rank-degenerate zero, singular mass matrices, illegal
paths (including algebraic poles), boundary conditions and 60-order ill-conditioning.

The rank-four Picard–Fuchs fixture checks every exact log coefficient against
native balls, analytic-period coefficients against their independent hypergeometric
recurrence, fundamental rank by certified inversion, off-grid matrix ODE residuals
by symmetric differences, and scalar residuals by independent hypergeometric
numerical differentiation. Connection matrices compose to an enclosure of identity.
The known LCS loop agrees with the upper triangular matrix whose entries are
`(2*pi*i)^(j-i)/(j-i)!`. The Jordan loop separately checks its `2*pi*i` off-diagonal.

Run the focused suite and the fresh campaign:

```sh
python -m pytest tests/unit/test_rational_system.py tests/unit/test_hypergeom_continuation.py tests/unit/test_numerics_ode.py -q
python tests/benchmarks/physics_stage10_campaign.py
python tests/benchmarks/physics_stage10.py
python tests/benchmarks/physics_stage10_scale.py
```

The focused system/continuation/ODE suite passed **77 tests**. The broader selected
special-function, optimization, converter and bridge suite passed **210 tests**
before final integration, including generated Mathematica table consistency.
The campaign records time, precision, residuals and macOS process peak RSS. RSS is
cumulative, not per-case allocation or a cross-system memory comparison. Existing
repository-wide reference-generation/core-audit failures are not relabeled as
Stage 10 successes; only targeted reference pages are regenerated.

## Fixed eight-workflow campaign

[`physics_stage10_workflows.json`](../../tests/benchmarks/physics_stage10_workflows.json)
pins earlier source manifests and identifies complete selected source cells,
parameters, dependencies and reductions. Fresh results are in
[`physics_stage10_campaign_results.json`](../../tests/benchmarks/physics_stage10_campaign_results.json).

| Fixture | Scope | Independent acceptance |
|---|---|---|
| Gravitational tail | Selected 2607.12151 logarithmic Laplace identity; three parameter/log-power samples | Exact harmonic/polygamma reduction versus 80-digit quadrature; errors below 1e-55 |
| Small IBP/coefficient system | Authored four-equation rational analogue; no FIRE family replay | Exact RREF particular solution, rank 2/nullity 2, null-basis reconstruction, zero residual; p=0 checked separately |
| Magnon spectrum | Authored 6-site Q and S using 2412.02741's Q†Q+S†S structure | Exact spectrum with double eigenvalues, rank, 50-digit eigen residuals |
| Coupled RG stop event | Authored two-coupling beta flow | Initial values, event at t=1/2, off-grid dense derivative residuals, 30/50-digit refinement |
| Boundary mode | Authored Dirichlet mode analogue | Shooting eigenvalue versus pi², both boundaries, integral normalization |
| Curvature | Selected 2211.03203 g=2 observable reconstruction | Cutoffs 16/32/64/100, independent 30/50-digit quadrature refinement and finite-tail bound; infinite-series truncation remains uncertified |
| Vacuum | Selected 2403.07065 two-channel fixed-parameter slice | Exact admissible set, bounded fit, stationarity and feasibility; residual-fit stability only |
| Resonant periods | 2404.03456 first CY3 exponent family, z=3125x | Exact/log recurrence, rank 4, connection inverse, known monodromy, off-grid ODE residuals |

The original RG trajectory remains blocked because its source stop predicate is
already true at the initial state; this is not silently changed. Previous Stage 7
short-window full-gauge and labeled UV evidence remains available separately.
Original FIRE reductions, original supercharges and original rotating-qBTZ QNMs
remain blocked/unreproduced; their analogues are useful validations, not substitutes
for those reproduction claims. The period calculation does not reconstruct the
integral topological basis or all 14 source exponent families.

The source audit also found that `frobenius_sextic.nb` cell 7 currently defines a
third-order operator despite later five-period prose. Its pinned snapshot is
recorded but it is not treated as a verified rank-five sextic input.

## Performance and remaining slower cases

The authored Wolfbook notebook uses the existing kernel, never downloaded source
execution. Mathematica 15.0.1 `NDSolveValue` uses Extrapolation, full-order dense
interpolation, working precision `d+20`, goals `d+5`; all saved endpoints agree
with WolfSymb within `10^(-d+2)`. Default-method runs that failed and extrapolated
past their integration domain are discarded. Constant matrices additionally have
`MatrixExp` timings, which are the stronger baseline for those cases.

WolfSymb timings include path validation, full certified transport, gauge mapping,
accuracy checks, condition diagnostics and result construction. Scalar solved-answer
caches are cleared before every timed solve. Both use medians of five warm calls;
symbolic preparation is separate. Mathematica outputs are numerical estimates,
whereas WolfSymb returns enclosures; these contracts are not identical.

| System | Digits | WolfSymb ms | Mathematica NDSolve ms | Mathematica MatrixExp ms | Best-MM / WolfSymb |
|---|---:|---:|---:|---:|---:|
| oscillator | 30 | 0.087 | 79.262 | 0.072 | 0.82× |
| oscillator | 60 | 0.096 | 327.082 | 0.094 | 0.98× |
| period4 | 30 | 20.551 | 610.073 | — | 29.69× |
| period4 | 60 | 30.167 | 4241.765 | — | 140.61× |
| companion8 | 30 | 0.982 | 1100.008 | 0.386 | 0.39× |
| companion8 | 60 | 1.094 | 4849.570 | 0.521 | 0.48× |

The rational period system wins against the tested NDSolve baseline. Constant
systems are much faster than NDSolve but remain slower than MatrixExp; no universal
speed advantage is claimed. Profiling found most small constant-case time in
Python midpoint inversion and repeated enclosure conversion. Reusing Arb's
matrix exponential, fast condition diagnostics, and deduplicated value conversion
reduced the measured 8×8 case from about 4.7 ms to about 1.0 ms. No result cache,
relaxed enclosure target or GPU shortcut accounts for this reduction.

Constant companion stress at rank 8/16/32 took about 1.0/2.1/8.4 ms for certified
30-digit transport, with separate preparation 2.1/7.9/34.6 ms and inverse checks.
These are modest differential-system ranks, not a new thousand-dimensional matrix
benchmark or evidence of good symbolic uncoupling scaling for dense rational input.

Further justified optimization targets: native batched enclosure serialization,
native condition estimation, block decomposition before scalarization, and the
fast cyclic-vector construction from the cited literature. These are follow-ups,
not algorithms claimed to be implemented here. General symbolic parameters,
irregular/Stokes systems, broader DSolve rule compatibility and original package
workflows remain functional gaps. See the [credits](numerical-methods-credits.md).
