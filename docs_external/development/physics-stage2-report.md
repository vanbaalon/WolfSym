# Stage 2 implementation and verification — 2026-10-26

Stage 2's five tickets are verified within the conservative contracts below.
The relevant regression and reference-example suite passes **370 tests**.
All **13 Stage 2 fixture expectations** hold: **11 mathematically checked
calculations and two expected rejections**. The updated original fixture suite
meets all **27 expectations**: ten checked calculations, 16 expected rejections
and one retained runtime failure. Rejections and known failures are not
mathematical successes.

| Ticket | State | Implementation and evidence |
|---|---|---|
| PW-02.1 | verified | Immutable `Assumptions` combines native declarations, real/integer/complex membership, strict and non-strict signs, exclusions and exact rational intervals. `ask` returns true, false or unknown. Contradiction tests cover interval endpoints, excluded integers, opposing inequalities and impossible real-square/product signs. Unsupported predicates remain residual. |
| PW-02.2 | verified | Context-local scopes intersect before body evaluation and reset after exceptions. Persistent native `assume`, nested `assuming`, compatibility options, user-function caches and integration caches carry the relevant facts. Tests check zero under nonnegative assumptions, repeated cached calls under different signs, thread isolation and symbol identity. |
| PW-02.3 | verified | `refine` guards roots, absolute values, real/imaginary parts, conjugation and logarithm identities. `complex_expand` supplies its own real-variable default and accepts explicit complex symbols. Converted Re/Im/Conjugate use conservative helpers while the established native script convention is preserved. Tests cover branch guards and temporary-symbol collisions. |
| PW-02.4 | verified | Simplify, solve and integrate accept scoped facts and expose conditional reports. Compatibility conversion captures pointwise source denominators, negative-power exclusions and logarithm exclusions before cancellation. Solves discard disproved candidates and retain undecided conditions; unsupported exceptional coefficient domains reject explicitly. |
| PW-02.5 | verified | FullSimplify now has a distinct public function and documented search profile: 400 states, 96 candidates, patience 100. Conditional refinement precedes bounded search and is not discarded merely because an expression grows. Reports identify the profile. |

## Observable behavior

- `FullSimplify[Sqrt[x^2],x<0]` returns `-x`; real-only facts yield `Abs[x]`.
- Nonnegative facts retain the solution `x=0`; they are never promoted to strict
  positivity. Inconsistent supported assumptions raise `E_ASSUMPTION`.
- Nested assumptions are applied before evaluating the body. Their intersection
  is temporary, including when evaluation raises an error.
- Logarithm products split only when the required positive-real facts are proved.
  Unknown complex branches stay symbolic.
- `ComplexExpand` uses real variables by default, independently of ordinary
  Mathematica symbol defaults. Explicit complex variables split into real and
  imaginary components. Pattern specifications and unsupported options reject.
- Simplifying `(x^2-1)/(x-1)` through the compatibility bridge returns `x+1` with
  the retained source condition `x != 1` in metadata and a `W_REGION` diagnostic.
  An assumption forcing an excluded point raises `E_UNSUPPORTED_DOMAIN`.
- Python exposes `Assumptions`, `assuming`, `refine`, `complex_expand`,
  `full_simplify` and conditional `AssumedSolutions`. Script help, compatibility
  contracts, error descriptions and generated Mathematica wrappers are updated.

The audit found that the prior sign adapter treated nonnegative assumptions as
strictly positive, refined after body evaluation and aliased FullSimplify to the
ordinary simplifier. These behaviors are replaced and covered by regressions.
Mathematica semantics are referenced against the official
[Assuming](https://reference.wolfram.com/language/ref/Assuming.html),
[Refine](https://reference.wolfram.com/language/ref/Refine.html) and
[ComplexExpand](https://reference.wolfram.com/language/ref/ComplexExpand.html)
documentation; no live Wolfram differential run is claimed.

## Physics fixture

The authored equal-mass threshold analogue simplifies
`sqrt((s - 4*m^2)^2)` to `s - 4*m^2` under `m > 0 && s > 4*m^2`.
Here `m` is the mass and `s` the center-of-mass invariant. The opposite branch is
also tested. This checks the threshold factor, not a full phase-space integral.

Independent rational arithmetic gives differences `1`, `1` and `1/5` at
`(m,s) = (1,5), (3/2,10), (2,81/5)`. The principal real square root of each square
equals that positive difference. Tests additionally check Arb evaluations and
an exact symbolic residual. Inputs and provenance are in
[physics_stage2_source.json](../../tests/fixtures/compatibility/physics_stage2_source.json).
The fixture is an **authored physics analogue**, not a recovered original input
or a replay of a downloaded notebook. Original notebooks and dependencies are
untouched; package-dependent calculations still need their external definitions.

## Validation and reproducibility

The [Stage 2 results](physics-stage2-results.json) and
[updated audit](physics-stage2-audit-results.json) record source, manifest,
provenance, runner and native-extension hashes. Every worker records its binary
hash, and both runs report `binary_consistent: true`. The installed binary was:

`8cc18a948690aadc7ab4f93c8687f853661a3ec6e5e8cc37c9aa0d6fc0bd319c`

Stage 2 did not edit C++ or request a native rebuild. Unrelated native, layout,
special-function and integration work was present and changing in the shared
workspace. Recorded hashes identify the tested snapshot; before/after differences
are not attributed exclusively to Stage 2.
The installed binary remained stable at the post-run check. Concurrent edits to
`definite.py` continued after the recorded fixture snapshot, so its saved source
hash does not describe those later edits; they were neither reverted nor claimed
as part of this stage.

Each fixture retains the Stage 1 limits: 15 seconds wall time, ten seconds CPU and
1 GiB memory. On macOS memory is sampled every 0.1 seconds and checked at exit,
rather than enforced as an instantaneous cap. Observed timings are not guarantees.
The Stage 2 fixtures took 2.37 seconds in total with a maximum reported RSS of
71.23 MiB; the updated audit took 4.95 seconds with a maximum RSS of 71.20 MiB.
Historical Stage 1 reports and the baseline remain unchanged. Three formerly
rejected audit cases now compute: negative-root FullSimplify, Refine and
ComplexExpand. The cubic companion-matrix Eigenvalues case retains its known
runtime failure; its diagnostic repair is planned in Stage 3, with broader
numerical spectra in Stage 6.

Validation commands:

```sh
.venv/bin/pytest -q \
  tests/unit/test_assumptions.py tests/unit/test_convert.py \
  tests/unit/test_mathematica_bridge.py tests/unit/test_mathematica_compat.py \
  tests/unit/test_compatibility_fixtures.py tests/unit/test_errors.py \
  tests/unit/test_simplify.py tests/unit/test_solve.py tests/unit/test_domain_info.py \
  tests/unit/test_calculus.py tests/unit/test_gaps_integration.py \
  tests/unit/test_script.py tests/unit/test_script_verbs.py tests/unit/test_scoping.py \
  tests/unit/test_physics_scripts.py tests/property/test_assumptions_modular.py \
  tests/unit/test_reference_docs.py

.venv/bin/python tools/run_compatibility_fixtures.py \
  --manifest tests/fixtures/compatibility/cases-stage2.json \
  --output docs_external/development/physics-stage2-results.json
.venv/bin/python tools/run_compatibility_fixtures.py \
  --output docs_external/development/physics-stage2-audit-results.json
.venv/bin/python tools/make_mathematica_package.py --check
```

The regression command passed **370 tests in 54.03 seconds**, including all
58 assumptions tests and the full reference-example check. Its one existing
`W_IDENTIFIED` warning explicitly labels a numerically identified integral as
unproved. The generated Mathematica package check passed, as did the selected
new/updated help examples and the scoped whitespace check.

A separate broader help/coverage check had **11 passes and four failures** outside
Stage 2: missing help records for `legendreP`, `legendreQ`, `layout_latex` and
`line_break_latex`; missing script records/examples for the two Legendre functions;
and no explicit `integrate.rational_forms` option example. These concurrent or
pre-existing gaps were preserved. Stage 2's public entries have help records and
executable examples; the report does not claim the entire repository test suite
is green.

## Remaining scope and result policy

- Inference is deliberately incomplete. General quantifier elimination remains
  Stage 9. Unconsumed assumptions are retained; unknown does not mean false.
- ComplexExpand supports explicit complex symbols and supported algebraic and
  elementary forms. It does not promise expansion of every special function or
  branch-sensitive power. Symbol declarations are respected.
- Source exclusions are captured for pointwise compatibility operands. Nested
  binding/effectful expressions requiring scope-aware provenance reject with
  `E_MMA_COMPAT`. Restrictions already erased by construction of a Python DAG
  cannot be reconstructed. Domain reports retain existing unknown-domain notes.
- Definite integration rejects scoped facts about the integration variable
  because their validity over the whole interval has not been established.
  Parameter facts are supported. The existing `assume` integration-region
  argument remains distinct from the new `assumptions` keyword.
- Solve filters supported exact candidates and retains residual predicates per
  candidate. An assumption selecting an unsupported exceptional coefficient
  domain raises `E_UNSUPPORTED_DOMAIN`; specialize the input or use the existing
  case machinery. `AssumedSolutions.exact()` and its length describe candidates,
  not an unconditional solution count or a certified numerical solver.
- Reports carry values, assumptions, residual assumptions and required conditions;
  bridge metadata distinguishes source exclusions from discharged facts.
  `Assumptions.to_json()` is a JSON-compatible descriptive snapshot. Python report
  expressions use the existing expression serializer; executable contexts and
  caches are not serialized.
- FullSimplify is bounded heuristic search, with no global-minimum guarantee.
  Stages 3–10 and full notebook replay remain unimplemented by this stage.
