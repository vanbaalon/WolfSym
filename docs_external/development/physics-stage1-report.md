# Stage 1 implementation and verification — 2026-10-26

Stage 1's five tickets are verified within the stated compatibility scope.
The relevant regression suite passes **179 tests**. All **27 fixture expectations**
hold: **7 mathematically checked calculations, 19 expected rejections, and 1 known
runtime failure**. Rejections and the runtime failure are not mathematical successes.

| Ticket | State | Implementation and evidence |
|---|---|---|
| PW-01.1 | verified | Recorded pre-change Python/source/native-binary identity and the 21 original probes in `tests/fixtures/compatibility/baseline.json`; classified every probe in `cases.json`; recovered complete source cells 400/405 and dependencies in `physics_source.json`. Final hashes are in `physics-stage1-results.json`. |
| PW-01.2 | verified | Distinct bounded repeated replacement, fixed-point detection, cycle/nonconvergence errors, immediate/delayed RHS timing, evaluated rule left sides, pattern shadowing and local scope capture. Counter-based timing tests also fixed postfix increment/decrement's returned value. Native rule semantics remain unchanged. |
| PW-01.3 | verified | Removed global option dropping. Per-operation positions/contracts retain unsupported options in source trees and diagnostics. Principal value, conditions and numerical precision requests are either implemented for that operation or rejected. |
| PW-01.4 | verified | Corpus-derived System inventory, retained explicit symbol contexts, checked common higher-order function positions, package/held-form diagnostics, source-located supported/partial/unsupported reports, inert mode, and whole-request rejection before execution. User-defined functions remain usable. |
| PW-01.5 | verified | Reviewed fixtures run in fresh processes under wall/CPU/memory budgets, with separate parsing/conversion/execution/validation results. Added an automated regression test that runs the fixture manifest. Original archive notebooks are not executed or modified. |

## Observable behavior

- `x //. {x->y,y->z}` returns `z`; one-pass replacement still returns `y`.
- A plain replacement cycle raises `E_REPLACE_LIMIT` with `reason="cycle"`.
  Nonconvergent or stateful rules exhaust a bounded iteration budget with a
  separate `iteration_limit` diagnostic.
- `a=2;r=f[x_]->a*x;a=3;f[4]/.r` returns 8; the delayed version returns 12.
  Pattern names shadow existing values and nested local scopes retain bindings.
  Post-increment RHS tests distinguish immediate `{0,0}` from delayed `{0,1}`.
- `PrincipalValue->True` is retained in the conversion report and rejected for
  the unsupported integral contract. It is never erased to run a different integral.
- `N[Pi,50]` passes an explicit 50-digit check. `NSolve` with
  `WorkingPrecision->50` rejects the unsupported request.
- Unsupported System heads, package imports, held/timing constructs and semantic
  options return `E_MMA_COMPAT`. A rejected bridge request cannot mutate a
  supported prefix. Inert scripts also refuse execution under `--keep-going`.
- Python `convert_report`, CLI `convert --report [--inert]`, bridge diagnostics,
  runtime help, generated package documentation and the error index are updated.

See [compatibility contracts](../mathematica-compatibility.md) for the detailed
API, serialization policy, option limits and result-field meanings.

## Physics fixture

The double-box notebook `2312.00641/A2Zdbox.nb` contains a seven-index conversion
between FIRE-style `G[1,{indices}]` and LiteRed-style `j[wg1,indices]` labels,
followed by `misnl=mis//.f2l`. Complete relevant cell text, notebook SHA-256 and
external dependencies are preserved in the [provenance manifest](../../tests/fixtures/compatibility/physics_source.json).

The reduced fixture flattens the `G` index list to fit the current scalar DAG and
supplies two authored master-integral labels. Applying the rule to each label
independently gives the expected two-term expression. Execution matches that
expression, and subtracting it produces an exact zero residual.

This is a validated **basis-label transformation**. It is not a full FIRE/LiteRed
reduction, an integration-by-parts proof, or a replay of the original notebook.
Full execution still needs the packages, external rule tables and definitions.

## Results and reproducibility

The [machine-readable report](physics-stage1-results.json) records source, binary,
runner, manifest and provenance hashes. Of the original 21 audit probes, three
validate, 17 reject explicitly and one retains its existing runtime failure.
The six added acceptance tasks contribute four validated results and two expected
nonconvergence rejections.

The retained failure is the cubic companion-matrix `Eigenvalues` calculation:
`E_PYTHON`, with the previously observed non-iterable expression error. Its
conversion succeeds; execution fails; mathematical validation is unavailable.
It remains assigned to Stage 6 rather than being counted as repaired here.

The installed native extension changed between the frozen baseline and final run:

| Snapshot | SHA-256 |
|---|---|
| Baseline | `79de2d65dccc9aece885f7aa2407034a6a0189922999db3eac9d72624a5bc4d8` |
| Final fixtures | `01baf8bd82b84f580aaf776556f479d9c6a241c1142831b7d70bfae0e708d2c6` |

The final hash was checked again after the run and was stable. Stage 1 did not
edit C++ sources or request a rebuild; the binary change's cause was not established.
The original baseline is preserved, and this report does not attribute every
before/after runtime difference solely to the Stage 1 Python changes.

The final fixture run took approximately 4.95 seconds in total and reached a
maximum reported resident set of 73.55 MiB. Each case has a 15-second wall budget,
10-second CPU budget and 1-GiB memory budget. On macOS memory is sampled and checked
at exit, not enforced as a hard instantaneous cap. Timings are observations on
this environment, not performance guarantees.

Validation commands:

```sh
.venv/bin/pytest -q \
  tests/unit/test_convert.py tests/unit/test_mathematica_bridge.py \
  tests/unit/test_mathematica_compat.py tests/unit/test_compatibility_fixtures.py \
  tests/unit/test_errors.py tests/unit/test_script.py tests/unit/test_script_verbs.py \
  tests/unit/test_scoping.py tests/unit/test_physics_scripts.py

.venv/bin/python tools/run_compatibility_fixtures.py \
  --output docs_external/development/physics-stage1-results.json

.venv/bin/python tools/make_mathematica_package.py --check
.venv/bin/python tools/build_reference.py --check \
  convert_report replaceRepeated mathematicaCompatibility
```

The first command passed 179 tests. The fixture runner met all 27 expectations.
The generated package check and all three new help pages passed. The broader
reference-example test also passed. The combined broader help/reference run had
13 passing tests and two unrelated help-coverage failures: missing records for
the existing `layout_latex`/`line_break_latex` exports, and no explicit
`integrate.rational_forms` example in the existing help record. Those changes
were already present outside this task and were preserved.

## Remaining scope

Stages 2–10 remain planned. System-symbol recognition is bounded by the corpus
inventory and explicit contexts; it is not a complete dynamic Wolfram evaluator.
The existing converter still has input/domain limitations beyond this stage's
contracts. Pattern/delayed replacements use bounded iteration when external state
could change, and unsupported immediate rule value types reject explicitly.
General assumptions, package loading, numerical solvers and full notebook replay
are not claimed by this implementation.
