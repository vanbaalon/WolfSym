# N5f: native ordered ODE expressions and batched state Jacobians

28 October 2026. Baseline: N5e `9e6a67e`. This packet moves a bounded subset of
multiprecision Radau RHS/Jacobian expression evaluation into C++/FLINT arf.
It is a numerical execution change, not a new integration algorithm. Ordinary
callbacks, Taylor integration and machine-precision solvers retain their paths.

## Profile and dispatch decision

A warm eight-state, 17-stage coupled control attributed about 0.178 of 0.289
profiled solve seconds to native factor preparation, versus 0.041 seconds to RHS
wrappers/evaluation. Native LU and its inverse/conditioning audit remain the
largest cost. This packet addresses the smaller expression boundary without
weakening those checks. Structured stage reduction remains separate work.

An initial ungated experiment improved prepared nonlinear expression throughput,
but did not reliably improve small/affine full solves. Automatic RHS dispatch
therefore requires at least 32 DAG nodes and a variable square or reciprocal.
Preparation must support the complete graph. Native state-Jacobian preparation
is restricted to 4..256 states. These are conservative measured dispatch rules,
not a claim that every expression above the threshold is faster. The private
native evaluator supports smaller tapes for direct tests and measurements.

## Implementation contract

- Reuse existing expression DAG traversal and lowering, sharing nodes across
  outputs. Preserve operand order and round each sum/product operation to the
  original context precision; squares and reciprocals use matching rounded arf
  operations. Constants arrive as represented mpmath points through the existing
  dyadic bridge. There is no binary64 or decimal conversion, reassociation or JIT.
- The admitted graph contains inputs, finite real constants, ordered addition
  and multiplication, squares and reciprocals. Other integer powers, general
  powers and transcendental calls retain portable evaluation. For example a
  reciprocal RHS can be native while its derivative with exponent −2 falls back.
- Per-solve programs own their constants and instructions; evaluation scratch is
  local to each call. No trajectory or result cache is introduced. Limits are
  8192 nodes, 65536 edges, 1025 inputs, 4096 outputs, 54..4000 bits and nonzero
  magnitude between 2⁻¹⁰⁰⁰⁰⁰⁰ and 2¹⁰⁰⁰⁰⁰⁰. Programs use the existing CPython
  3.13+ / little-endian 64-bit native build boundary. They are released with the
  solve orchestration, rather than retained by returned dense segments.
- State Jacobians differentiate only structurally present state dependencies,
  batch their evaluation, then scatter into the existing diagonal/dense layout.
  They omit the time derivative column that the old general evaluator computed
  and discarded. Full-Newton stage-dependent refreshes use the same adapter.
- Invalid native preparation/arithmetic, changed precision/rounding and complex
  points return to the original evaluator. Initial singularities still fail;
  no invalid value is accepted as a solution. Unsupported whole graphs are not
  partially evaluated through a new mixed backend. Callback precision contracts,
  one-sided breakpoint times and RHS evaluation budgets remain in force.
- Cancellation is checked before evaluation and during native instruction/input
  loops. `implicit_diagnostics["native_expressions"]` reports rhs/jacobian
  prepared flags, evaluation counts and runtime fallback counts. Unsupported or
  deliberately gated preparation leaves prepared=False, rather than counting a
  runtime fallback. These diagnostics do not imply certified accuracy.

## Reproducible measurements

[Driver](../../tests/benchmarks/physics_n5f_evaluation.py) and
[raw receipt](../../tests/benchmarks/physics_n5f_results.json) retain source/native
hashes, timing samples, errors, solver counters and output hashes. Frozen N5e
solve code uses the same native extension and public data classes. One warm-up
precedes three timed runs. Independent subprocesses run sequentially with a
60-second / 512-MiB RSS cap. All 24 cases passed; peak process RSS was 142.10 MiB.

The prepared vector workload evaluates xᵢ²+t xᵢ+1/(1+xᵢ²) for all components
64 times. Both sides are warm; native preparation time is recorded separately.
Every output matches the portable represented arithmetic bit for bit. The 1024
case is an expression vector, not a 1024-state coupled implicit solve.

| Outputs / digits | Portable ms / 64 calls | Native ms / 64 calls | Speedup |
|---|---:|---:|---:|
| 16 / 30 | 3.535 | 0.722 | 4.89× |
| 128 / 50 | 28.924 | 6.689 | 4.32× |
| 1024 / 200 | 382.075 | 65.537 | 5.83× |

Full solves include symbolic system preparation, integration and 64 public
full-state outputs. Tableaux and ordinary numerical caches are warm; expression
programs are prepared anew for each solve. The linear family is the N5e coupled
triangular control; the nonlinear family consists of independent y′=−y−y²,
y(0)=1 equations. Their analytic oracle is exp(−t)/(2−exp(−t)). Intervals,
precision and error gates match N5e: [0,1/20], except [0,10⁻⁶] at 200 digits;
error below 10^(−d+6), tolerances 10^(−d+8), guard digits d+max(25,s+12).
All nine full-solve pairs have identical output hashes and step counts.

| Family / states / digits / stages | N5e s | N5f s | Speedup |
|---|---:|---:|---:|
| linear / 2 / 30 / 9 | 0.023894 | 0.024038 | 0.99× |
| linear / 4 / 30 / 17 | 0.054186 | 0.052987 | 1.02× |
| linear / 8 / 30 / 17 | 0.196152 | 0.193889 | 1.01× |
| linear / 20 / 30 / 9 | 0.960755 | 0.956518 | 1.00× |
| linear / 2 / 50 / 17 | 0.046274 | 0.048173 | 0.96× |
| linear / 2 / 100 / 33 | 0.300972 | 0.308638 | 0.98× |
| linear / 2 / 200 / 41 | 0.146937 | 0.147740 | 0.99× |
| nonlinear / 2 / 30 / 9 | 0.094745 | 0.094545 | 1.00× |
| nonlinear / 32 / 30 / 17 | 0.493773 | 0.452825 | 1.09× |

The prepared nonlinear vectors improve 4.32–5.83×. The 32-state nonlinear solve
improves 1.09×; other whole-solve medians range 0.96–1.02× and are effectively flat
at this sampling depth, including a measured 4% regression at 50 digits. Native
RHS dispatch is deliberately off for those small/affine cases. No blanket speedup
or improvement in factorization complexity is claimed. The larger coupled case
uses 20 states × 9 stages = 180 rows, within the unchanged 256-row limit.

## Fresh Mathematica controls

The existing Wolfbook kernel ran Mathematica 15.0.1, with no new or restarted
kernel. [Linear driver](../../tests/benchmarks/physics_n5f_radau.wl),
[linear receipt](../../tests/benchmarks/physics_n5f_mathematica_qualified.json),
[nonlinear driver](../../tests/benchmarks/physics_n5f_nonlinear.wl) and
[nonlinear receipt](../../tests/benchmarks/physics_n5f_nonlinear_mathematica_qualified.json)
retain reproducible sources and all failed controls. Each run has a 15-second /
512-MiB additional-memory cap, one warm-up and three measurements if the warm-up
passes. It computes the same 64 full-state outputs, with goals d−4 and the same
10^(−d+6) independent analytic accuracy gate. The goal values differ from our
local tolerances so that comparison is based on achieved accuracy.

| Family / states / digits / stages | Automatic s | Stiff extrapolation s |
|---|---:|---:|
| linear / 2 / 30 / 9 | 0.006670 | 0.034382 |
| linear / 4 / 30 / 17 | 0.010038 | 0.059396 |
| linear / 8 / 30 / 17 | 0.026083 | 0.109207 |
| linear / 20 / 30 / 9 | 0.054486 | 0.281175 |
| linear / 2 / 50 / 17 | failed | 0.289086 |
| linear / 2 / 100 / 33 | failed | 15 s limit |
| linear / 2 / 200 / 41 | failed | 15 s limit |
| nonlinear / 2 / 30 / 9 | 0.006568 | 0.037344 |
| nonlinear / 32 / 30 / 17 | 0.042389 | 0.564251 |

Mathematica Automatic remains faster on every accepted 30-digit control,
including the nonlinear family. The 32-state nonlinear N5f solve takes 0.453 s,
versus 0.0424 s Automatic and 0.564 s stiff extrapolation. At 50 digits our
0.0482 s remains faster than the accepted 0.289 s extrapolation control, but
that advantage comes from earlier stages: N5f adds no measured gain there.
Failed/limited 100/200-digit references supply no speed ratio. No claim is made
that these bounded failures establish an inability to solve the problems.

## Verification and remaining migration

The test suite covers exact represented operations through 1195 internal digits,
ordered cancellation, repeated outputs, malformed tapes, resource/range checks,
thread callers, native rejection, context changes, graph dispatch, state-only
Jacobian agreement, independent nonlinear IVPs, callback fallback, singular
initial points and evaluation budgets. The broader sequential [regression receipt](../../tests/benchmarks/physics_n5f_validation.json)
records 382 passing tests, with peak observed RSS below 173 MiB. Existing Newton, LU, stage, dense-output, event,
sensitivity, BVP and continuation checks remain required.

The native release build uses at most two compiler workers outside Dropbox.
The shared runtime binary is left untouched while other native edits are present;
rebuild to enable these native expression kernels there. Older extensions keep
the original numerical evaluator. Wolfbook remains separate and unbundled.

Next prioritize stage-system structure: direct guarded factor preparation still
dominates the coupled controls. The N5e literature register records stage-parallel
transforms/low-rank Sylvester corrections, with original-system residual and
conditioning gates. A whole native Newton trial and wider expression coverage
remain separate packets; this delivery does not remove Python orchestration.

## Attribution

Fredrik Johansson and FLINT contributors supply existing
[arf arithmetic](https://flintlib.org/doc/arf.html), tested with FLINT 3.6.0.
The N5a CPython public integer-byte APIs, mpmath representation and nanobind bridge
credits apply. The tape validation, automatic dispatch, state-Jacobian batching
and fallback integration are authored work using existing ordered DAG lowering.
No upstream source is copied, dependency added, or novel arithmetic method claimed.
See the [credit ledger](numerical-methods-credits.md#n5f-native-ode-expression-evaluation-28-october-2026).


## Follow-up

[N5g](physics-n5g-block-factors.md) addresses reducible factor preparation with
exact dependency blocks, retaining global conditioning and correction audits.
Irreducible stage reductions remain open; native expression coverage is unchanged.
