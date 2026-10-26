# Stage 3 implementation and verification — 2026-10-26

Stage 3 implements exact matrix and sparse-array interfaces over the existing
linear engine. The supported coefficient field is `Q(i)(parameters)`; generic
results retain sufficient validity conditions. The work adds matrix entry points,
not a numerical rank or general eigensystem engine.

| Ticket | State | Implementation and evidence |
|---|---|---|
| PW-03.1 | verified | Immutable zero-default `SparseArray`, shape/context validation, explicit zero-based Python indices and one-based compatibility rules, first-duplicate-wins behavior, sparse serialization and bounded `Normal`. Tests prohibit dense conversion during sparse solve/rank/RREF/nullspace operations. |
| PW-03.2 | verified | `linear_solve(A,B)` adapts vector and multiple RHS inputs to existing `solve_linear`; modular, Dixon, interpolation and exact elimination remain available. Singular consistent systems select zero free coordinates; inconsistent systems reject. Unary `LinearSolve` builds a bounded reusable exact inverse operator. |
| PW-03.3 | verified | RREF and right-nullspace bases are reconstructed from native pivot/free solutions. Exact rank, rank/nullity, idempotent RREF and zero residuals are tested on rectangular and singular matrices. Native elimination exposes sufficient nonzero pivot conditions, including those hidden by homogeneous-solution cancellation. Rational parameter equalities specialize before evaluation. |
| PW-03.4 | verified | `coefficient_arrays` builds sparse tensors through total degree 30 with ordered variable slots, handles equations and independent symbolic coefficients, and distinguishes scalar from polynomial-list shapes. Repeated contraction reconstructs the original polynomial exactly. |
| PW-03.5 | verified | Sparse contraction/transpose, exact determinant/inverse, integer matrix powers and FLINT LLL are exposed. LLL verifies `B=U*A` and `det(U)=±1` natively. Unsupported cubic eigenvalue factors now produce `E_UNSUPPORTED_DOMAIN`; a structural-list retry no longer masks that diagnostic. |

## Public behavior and implementation

Python exports `SparseArray`, `linear_solve`, `LinearSolveFunction`, `row_reduce`,
`matrix_rank`, `null_space`, `coefficient_arrays`, `matrix_dot`,
`matrix_transpose`, `matrix_det`, `matrix_inverse`, `matrix_power` and
`lattice_reduce`. The new implementations are in
[matrices.py](../../python/wolfsymb/matrices.py); native additions are small
extensions to the existing linear and integer-relation modules.

Mathematica conversion and generated W-functions cover `LinearSolve`,
`NullSpace`, `MatrixRank`, `RowReduce`, `CoefficientArrays`, `SparseArray`,
`MatrixPower` and `LatticeReduce`. Existing `Dot`, `Transpose`, `Normal`, `Part`,
`Dimensions`, `Det` and `Inverse` compose with supported sparse/exact inputs.
The package contains 222 generated W-functions. Thirteen new reference pages,
runtime help records and an [exact-matrix guide](../reference/guide-exact-matrices.md)
document the Python/script forms, conditions, serialization and boundaries.

Examples of changed behavior:

- `LinearSolve[{{2,1},{1,2}},{1,0}]` returns `{2/3,-1/3}`.
- `NullSpace[{{1,1},{2,2}}]` returns `{{-1,1}}`; multiplying by the matrix gives zero.
- `MatrixRank[{{a,0},{0,1}}]` returns generic rank two with `a!=0`; under `a==0`
  it returns rank one. The condition is retained even though the generic
  homogeneous solution has no denominator.
- `CoefficientArrays` returns sparse tensors with nondecreasing variable slots.
  Contracting degree-d tensors d times reconstructs the degree-d polynomial.
- `MatrixPower[{{1,1},{0,1}},-5]` returns `{{1,-5},{0,1}}`.
- The irreducible cubic companion-matrix `Eigenvalues` audit now reports its
  linear/quadratic-factor limit explicitly. Higher-degree spectra remain Stage 6.

The sparse duplicate and coefficient-slot conventions follow the official
[SparseArray](https://reference.wolfram.com/language/ref/SparseArray.html) and
[CoefficientArrays](https://reference.wolfram.com/language/ref/CoefficientArrays.html)
documentation. Wolfbook supplied the CoefficientArrays documentation lookup;
no live Wolfram differential evaluation or notebook initialization was performed.

## Physics acceptance

Both fixtures are **authored physics analogues**, with provenance and independent
oracles in [physics_stage3_source.json](../../tests/fixtures/compatibility/physics_stage3_source.json).
Original downloaded notebooks and package/data dependencies were not executed or
modified. These fixtures establish usable operations for the observed workflows,
not compatibility with a full external reduction package.

The IBP-style fixture takes two linear relations among integral labels:

```text
(d-2) u + v = master
u + (d-3) v = 2 master
```

CoefficientArrays extracts the constant vector and coefficient matrix, then
LinearSolve expresses `u,v` in terms of the master. Independent two-by-two Cramer
formulas give
`u=(d-5)*master/((d-2)*(d-3)-1)` and
`v=(2*d-5)*master/((d-2)*(d-3)-1)`.
Exact substitution verifies both equations. At `master=1`, independent rational
checks give `(-1,3)`, `(0,1)` and `(2/19,9/19)` for `d=4,5,7` respectively.
The solver retains sufficient pivot exclusions as well as the determinant domain.
The relations were authored for this test; no physical integration-by-parts
identity is claimed to have been derived.

The symmetry fixture exchanges the first two of three coordinates. Its `+1`
eigenspace is independently `span{(1,1,0),(0,0,1)}`. Computing
`NullSpace(S-IdentityMatrix(3))` produces dimension two, and exact multiplication
verifies every basis vector is invariant under `S`. Basis normalization is not
required to match another system.

## Validation and reproducibility

The [Stage 3 fixture results](physics-stage3-results.json) and
[updated audit results](physics-stage3-audit-results.json) record the installed
extension, relevant Python/native source hashes, fixture provenance and budgets.
The Stage 3 manifest has **17 expectations: 11 validated computations and six
expected rejections**. The current audit has **27 expectations: 13 validated
computations and 14 expected rejections**. Expected rejections are not mathematical
successes. Earlier stage reports and baseline snapshots remain historical.

This stage rebuilt the editable native extension and the release C++ test target.
The workspace also contained unrelated native, special-function, integration and
layout work; those changes were preserved. The fixture hashes identify the tested
build, and the report does not attribute every binary difference solely to Stage 3.
Every fixture worker records its extension hash; the runner rejects mixed binaries.
Both final runs used SHA-256
`f3b2d48eb3e38470f2af1751b4669681f4c5e607419debea1ec63dd8f3e959e7`.
The post-run check matched this binary and every recorded Python/native source
hash. The native changes compiled successfully; no C++ rebuild was needed after
the subsequent Python-only boundary fixes.

The unchanged per-case budgets are 15 seconds wall time, ten seconds CPU and
1 GiB memory. Memory is sampled every 0.1 seconds and checked at exit on macOS;
Linux additionally enforces an address-space limit. Observed timings are not
performance guarantees.
The final Stage 3 cases took 3.03 seconds in total and reached a maximum reported RSS of
71.77 MiB. The updated audit took 4.79 seconds with a maximum RSS of 72.59 MiB.

Validation commands:

```sh
uv pip install -e '.[test]'
cmake --preset release
cmake --build --preset release
.build/native/release/wolfsymb_tests '[matrices]'

.venv/bin/pytest -q \
  tests/unit/test_matrices.py tests/unit/test_linear.py tests/unit/test_assumptions.py \
  tests/unit/test_convert.py tests/unit/test_mathematica_bridge.py \
  tests/unit/test_mathematica_compat.py tests/unit/test_compatibility_fixtures.py \
  tests/unit/test_errors.py tests/unit/test_simplify.py tests/unit/test_solve.py \
  tests/unit/test_domain_info.py tests/unit/test_calculus.py tests/unit/test_script.py \
  tests/unit/test_script_verbs.py tests/unit/test_scoping.py tests/unit/test_physics_scripts.py \
  tests/unit/test_geometry.py tests/unit/test_relations.py \
  tests/property/test_assumptions_modular.py tests/unit/test_reference_docs.py

.venv/bin/python tools/run_compatibility_fixtures.py \
  --manifest tests/fixtures/compatibility/cases-stage3.json \
  --output docs_external/development/physics-stage3-results.json
.venv/bin/python tools/run_compatibility_fixtures.py \
  --output docs_external/development/physics-stage3-audit-results.json
.venv/bin/python tools/make_mathematica_package.py --check
```

The new Python matrix suite has 57 tests. Native checks pass 16 assertions in two
test cases. Python tests also independently check LLL size reduction and the
Lovasz inequality with exact rational Gram-Schmidt, including separate lattice
preservation checks for dependent rows. All 13 new reference pages have executable
examples, and the generated package and scoped whitespace checks pass.
The regression/reference command above passed **387 tests in 50.48 seconds**.
A subsequent sparse `Length` composition correction and its added test passed
**89 final focused tests** across matrix, script, script-verb and bridge suites
in 1.80 seconds; both saved fixture runs were refreshed afterward.
All 17 Stage 3 and all 27 updated audit expectations were met, with a consistent
native binary in every worker of both runs.

A separate help/coverage run has **12 passes and two unrelated failures**:
missing help records for `layout_latex`/`line_break_latex`, and missing explicit
option examples for `hypergeom.legendre_to_hyper.regularized`,
`integrate.rational_forms`, `legendreP.type` and `legendreQ.type`. These existing or
concurrent gaps were not changed by this stage. No whole-repository green-test
claim is made.

## Remaining boundaries

- Exact matrix adapters use `Q(i)(parameters)`. Floating inputs, balls and other
  coefficient fields reject; no tolerance-based rank or numerical spectra are
  inferred. Existing metric-specific geometry routines remain separate.
- Generic conditions are sufficient pivot-domain exclusions, not minimal
  necessary conditions or a full stratification. Rational singleton facts
  specialize; unsupported exceptional domains require explicit specialization.
- Dense nonsingular rational square systems in auto mode now solve all RHS
  columns together through FLINT; other inputs retain one solve per column. The unary reusable operator caches an exact inverse for
  square nonsingular matrices up to order 64; it is not a shared native LU object.
- Sparse arrays support zero defaults and explicit coordinates. Pattern entries,
  delayed rules, implicit dimensions and full Mathematica sparse listability are
  unsupported. Shape axes are capped at 100000, rank at 32, explicit entries at
  200000, dense list slots at 100000 by default, and contraction multiply-adds at
  2000000. Fill can still be expensive; sparse output is not a promise of low cost.
- CoefficientArrays requires explicit distinct symbol variables, degree at most
  30, and the unsymmetrized convention. Symbolic coefficients independent of the
  variables are allowed; subsequent matrix solves still require their coefficient field.
- MatrixPower requires an integer exponent with absolute value at most 1000000.
  LLL accepts at most 64 rows, 128 columns and 4096-bit integer entries. One FLINT
  call is not cooperatively interruptible; worker budgets contain fixture runs.
- Sparse serialization is `wolfsymb-sparse/1`, with exact expression payloads.
  Reusable bridge operators serialize as explicit Wolfram Functions with
  ConditionalExpression when needed; interpreter caches are not serialized.
- General Eigensystem, higher-degree spectra and numerical matrix functions are
  not implemented by this stage. Stages 4–10 remain planned.

## Performance follow-up (26 October 2026)

The [Mathematica comparison and optimization report](physics-stage3-performance.md)
records frozen inputs, before/after measurements, exact checks and a WolfNum GPU
probe. Dense rational operations now bypass symbolic equation construction; sparse
numeric inputs skip unnecessary refinement. Functional verification remains
separate from the still-open goal of outperforming Mathematica on every workload.
