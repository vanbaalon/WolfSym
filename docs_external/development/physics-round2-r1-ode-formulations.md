# Round-two R1: usable ODE formulations

27 October 2026. Implementation baseline: `e226935`. **R1 implemented; R2 is next.**
This unit fills the formulation gaps identified in the
[notebook-body review](physics-numerics-round2-plan.md), then removes repeated
Taylor coefficient work. It changes no downloaded notebook and adds no dependency.

## Delivered behavior

`ndsolve` now accepts initial data anywhere in a finite ordered interval. An
interior start creates independent left/right integrations. The returned solution
retains `branches["left"]`, `branches["right"]`, `initial_time`, each branch's
termination reason/events, and the joined actual domain. Event directions follow
each branch's integration order. Work budgets apply separately to each branch;
combined counters are sums. An initial event belongs to both branch records.
Breakpoints are partitioned at the initial point. Restarting a joined solution
requires an explicit branch.

Requested outputs can include derivative aliases without duplicating differential
unknowns. `solution(t)` still returns the full first-order state vector;
`solution.outputs` follows the requested order. Stored derivative states are
selected directly. The highest available derivative uses the derivative of the
last state's dense representation. Converted `NDSolve` rules distinguish base
functions from derivative selections.

Explicit, acyclic definitions such as `V(t)=phi(t)^2` become algebraic observables.
They are evaluated on the solution rather than promoted to DAE unknowns. First
observable derivatives apply the chain rule to dense state derivatives. Domain and
input-precision checks apply to outputs and their NumericFunction adapters.

Highest derivatives may occur jointly linearly in a small nonsingular mass
matrix. The implementation:

1. Extracts the coefficient matrix and forcing, rejecting joint nonlinear terms.
2. Retains the unit/permutation case on the direct symbolic path.
3. Otherwise solves the original row-equilibrated matrix by partial-pivot LU at
   RHS evaluations, checks its infinity-norm conditioning and backward residual,
   and retains the original matrix even if symbolic cancellation simplifies it.
4. Uses the existing exact linear solver to prepare Taylor expressions for up to
   four state-dependent coefficient rows, or constant matrices. Transcendental
   forcing is substituted after the solve; unsupported coefficient fields use
   the existing arbitrary-precision callback/Taylor fallback.

The numerical mass-matrix bound is 16 differential functions, each of order 1–8.
Conditioning is measured on the row-scaled matrix; the rejection threshold is
`cond_inf >= 10^max(6,digits-3)`. This is a numerical guard, not a guarantee of
retaining every requested digit. Inverse columns are triangular solves for the
condition calculation; the RHS is solved with LU rather than an explicit inverse.
Singular initial matrices raise. A later detected mass-matrix failure returns a
partial solution on the last accepted domain.

A minimal example:

```python
from wolfsymb import *
t = symbol("t")
y = function("y", 1)
dy = diff(y(t), t)
s = ndsolve([(diff(y(t),t,2), -y(t)),
             (y(0), 1), (substitute(dy,{t:0}), 0)],
            [y(t), dy], (t,-1,1), digits=30)
s.outputs[0](-1)       # cos(1)
s.outputs[1](1)        # -sin(1)
s.branches["left"].reason
```

## Validation and scope

**193 tests passed** across ODEs/formulations, numerical workflows, quadrature,
acceleration, system acceleration, Mathematica conversion and bridge behavior.
Five affected reference pages also regenerated with no failing examples.
The reference builder's unrelated pre-existing `integrate_numeric` missing-link
warning is not changed by this unit.

New acceptance covers 15/30/50-digit interior oscillators, separate endpoint
reference runs, directional terminal events on both branches, initial events,
partial work budgets, breakpoints, explicit restart selection, derivative aliases
through third order, algebraic dependency chains, source-precision rejection,
parameterized events, complex coupling, transcendental coefficient fallback,
nonlinear/singular/ill-conditioned rejection, and cooperative cancellation.
Analytic series tests check Taylor prefix extension and independent state reuse.

The source-derived cosmology fixture uses the mathematical equations and exact
parameters of David Andriot's *Phantom matters*,
[arXiv:2505.10410v2](https://arxiv.org/abs/2505.10410v2), ancillary `Solutions.nb`,
virtual reader cell 3. It evolves H and a second-order scalar field from N=0 on
**[-1/4,1/4]**, tests both original coupled residuals, and compares five points
against an independent 70-working-digit refinement. The test bounds are 1e-9,
1e-24 and 1e-44 for the 15/30/50-digit residual/refinement checks. Separate
Mathematica comparisons use 80 working digits and 60-digit goals as reference.
The [body receipts](physics-numerics-round2-body-evidence.json) identify the
archived notebook and reviewed source cell by hashes.

This is **not** a reproduction of the full [-21,6] trajectory, plots, extrema or
fit. Singular DAEs/index reduction, implicit algebraic constraints, cyclic output
definitions, highest derivatives inside algebraic definitions/events, delays,
PDEs, general MP stiffness and guaranteed event isolation remain unsupported.
Mass-matrix checks and dense defects are sampled: a singularity between samples
can be missed. No certified global error or nonsingularity claim is made.
General compound-head conversion such as `s[[1]][x]` is unchanged; assign the
selected component to a name before calling it in converted code.

## Measured performance

Apple M5 Max, macOS 26.6.2, Python 3.14.6, Mathematica 15.0.1. Package versions,
frozen native/source SHA-256 values and individual samples are in the raw files.
No C++ rebuild was needed. Parent/new Python controls share the same frozen native
binary; this isolates Python changes from concurrent core work.

The engine comparison ran **Python A1 → Mathematica B1 → Mathematica B2 → Python A2**,
sequentially, five calls per block. Each call includes formulation lowering,
integration and three requested-output samples. Fixture construction and final
JSON/string serialization are outside timing. Warm statistics discard the first
sample of each block, leaving eight samples per engine/case. Mathematica uses
`NDSolveValue`, `InterpolationOrder->All`, machine `Automatic` or MP
`Extrapolation`; both engines use local controls of `10^(-digits+3)`.
Initial MP Automatic trials failed the strict error test and were discarded;
Extrapolation completed without solver messages. Both satisfy the corresponding common accuracy target at the sampled points;
actual errors differ and are shown below. This compares public NDSolve workflows,
not every possible hand-specialized Mathematica calculation. In particular,
WolfSymb recognizes the oscillator's exact finite linear closure.

| Case | Digits | WolfSymb warm median ms (range) | Mathematica warm median ms (range) | WolfSymb / Mathematica max sampled absolute error |
|---|---:|---:|---:|---:|
| Oscillator | 15 | 0.211 (0.196–0.289) | 0.475 (0.320–0.708) | 4.93e-16 / 7.26e-12 |
| Oscillator | 30 | 1.69 (1.51–2.74) | 52.7 (43.1–96.0) | 2.99e-31 / 7.50e-32 |
| Oscillator | 50 | 1.54 (1.50–1.71) | 177 (150–254) | 2.23e-51 / 1.31e-50 |
| Short cosmology | 15 | 3.41 (3.02–3.99) | 8.11 (6.10–11.6) | 3.16e-14 / 1.24e-11 |
| Short cosmology | 30 | 81.7 (81.2–82.7) | 130 (110–194) | 2.09e-30 / 9.25e-31 |
| Short cosmology | 50 | 226 (222–242) | 413 (357–741) | 2.26e-50 / 1.45e-49 |

The shared development machine had variable background load, particularly visible
in the Mathematica ranges. These are observations, not general speed guarantees.
Python's first machine oscillator call was **79 ms** and its first cosmology call
**106–109 ms**, including lazy dependency preparation. The Wolfram kernel was
already running and previously exercised; its first recorded calls are not
fresh-kernel cold-start measurements. No cold-start superiority is claimed.

The optimization extends the first 20 Taylor coefficients when a larger trial
order is required, instead of rebuilding the same prefix. Scratch state is local
to one step, yielded prefixes are independent snapshots, and no trajectory cache
is retained. Trial orders, arithmetic context, tolerance, defect checks and
step decisions are unchanged. An independent **recompute → reuse → reuse →
recompute** comparison with one BLAS/OpenMP thread measured:

| Short cosmology | Recomputed prefix | Reused prefix | Reduction |
|---|---:|---:|---:|
| 30 digits | 102.0 ms | 82.6 ms | 19.1% |
| 50 digits | 251.3 ms | 224.4 ms | 10.7% |

All returned samples, step counts and RHS evaluation counts were identical across
these modes. The benchmark's `--recompute-prefix` option reconstructs the old work
pattern using the same recurrence, avoiding a simultaneous algorithm change.

The **parent → new → new → parent** endpoint controls expose the cost of richer
formulation/output preparation. Oscillator medians changed 0.131→0.146 ms at
machine precision and 0.760→0.876 ms at 50 digits; nonlinear scalar controls changed
0.569→0.581 ms and 6.85→6.45 ms. The small absolute endpoint regressions are retained
in the record; this release is not uniformly faster than its parent.

## Reproduction and artifacts

- [Python fixtures/benchmark](../../tests/benchmarks/physics_round2_r1.py) and
  [authored Wolfram fixtures](../../tests/benchmarks/physics_round2_r1.wl).
- [Wolfbook execution record](../../tests/benchmarks/physics_round2_r1.wb).
  Reuse an existing kernel. Update the notebook's local `Get`/`Export` paths for a
  different checkout through Wolfbook cell tools. Never evaluate archived notebooks.
- [Comparison/error summary](../../tests/benchmarks/physics_round2_r1_comparison.json).
- Raw [Python A1](../../tests/benchmarks/physics_round2_r1_python_a1.json),
  [Mathematica B1](../../tests/benchmarks/physics_round2_r1_mathematica_b1.json),
  [Mathematica B2](../../tests/benchmarks/physics_round2_r1_mathematica_b2.json),
  [Python A2](../../tests/benchmarks/physics_round2_r1_python_a2.json).
- [Parent controls](../../tests/benchmarks/physics_round2_r1_parent_abba.json) and
  [prefix controls](../../tests/benchmarks/physics_round2_r1_prefix_abba.json), with
  the [sequential runner](../../tests/benchmarks/physics_round2_r1_abba.py).

From a checkout with the matching native extension/dependencies:

```sh
python tests/benchmarks/physics_round2_r1.py --output /tmp/r1.json --repeats 5
python tests/benchmarks/physics_round2_r1_abba.py --parent-pythonpath /path/to/frozen-parent/python
python -m pytest tests/unit/test_numerics_ode.py tests/unit/test_numerics_ode_formulations.py
```

## Credits and next work

The mathematical fixture credits Andriot above. Small partial-pivot LU and
conditioning checks follow established numerical-linear-algebra practice described
by Anderson et al., *LAPACK Users' Guide*, third edition (1999),
[linear-equation factorizations](https://netlib.org/lapack/lug/node38.html).
This is an original context-generic Python implementation, with no LAPACK source
copied. Existing SciPy, mpmath, exact linear-solve and Taylor recurrence credits
remain in the [numerical-method ledger](numerical-methods-credits.md). Prefix reuse
is an implementation optimization, not a new integration algorithm. No newly
reviewed package, GPU backend or third-party source was imported.

Next is **R2: numerical-observable optimization, linear fitting, and explicit
interpolation methods/integration**. General MP implicit stiffness and stronger
event isolation remain R3 work, rather than being inferred from these R1 results.
