# Mathematica conversion contracts

Stage 1 distinguishes reading a program, translating its semantics, executing it,
and checking its mathematical result. A translated or unevaluated expression is
not evidence of a successful calculation.

```python
from wolfsymb.convert import convert_report

report = convert_report(
    "Integrate[1/x,{x,-1,1},PrincipalValue->True]",
    source="calculation.m",
)
assert report["status"] == "unsupported"
assert not report["executable"]
```

`wolfsymb convert --report calculation.m` emits JSON. Without `--report`, it emits
a `.ws` script. Unsupported source semantics produce exit status 1 and a script
that raises `E_MMA_COMPAT`. The whole request is rejected before executing any
supported prefix. This also applies to the persistent Mathematica bridge and to
converted scripts run with `--keep-going`.

`--inert` (Python: `mode="inert"`) retains the conversion evidence but always
refuses execution. Use `--report --inert` to inspect retained syntax. Inert mode
does not implement Wolfram held-expression evaluation.

## Reports

Schema `wolfsymb-mathematica-compatibility/1` contains:

| Field | Meaning |
|---|---|
| `status` | `supported`, `partial`, or `unsupported` conversion contract |
| `executable` | Whether this conversion may be run |
| `executed`, `validated` | Both false in conversion reports; conversion never evaluates |
| `statements` | Original source text and parsed input tree, conversion, parsing status, location |
| `diagnostics` | Semantic, option, dependency, presentation or syntax issues, including retained trees |
| `script` | Executable translation or rejecting guard |

Locations identify a complete cell range and a statement ordinal, not exact token
columns. Plain text line numbers refer to the source. For `.nb`, `line_basis` is
`extracted_cells`: the cell number and extracted text are the useful locations,
not raw notebook-file line numbers. The original archive notebooks are unchanged.

`supported` means the converter has a mapping for the request. It does not imply
that every input supported by Mathematica is supported by the target operation.
Execution can still reject an unsupported domain, as the recorded cubic-eigenvalue
fixture demonstrates with `E_UNSUPPORTED_DOMAIN` for irreducible degree above two.
`partial` includes symbolic user functions whose definitions are not proven by
static conversion and display features omitted with a diagnostic. Mathematical
validation requires a separate expected result, residual or accuracy check.

## Replacements

`ReplaceAll` performs one pass. `ReplaceRepeated` continues until the expression
is structurally unchanged. Thus `x //. {x->y,y->z}` returns `z`.

Converted `Rule` evaluates its left side and freezes its right side when created.
Converted `RuleDelayed` evaluates its right side for each match. Pattern variables
shadow enclosing values; local scopes are retained. For example:

```mathematica
a=2; r=f[x_]->a*x; a=3; f[4]/.r    (* 8 *)
a=2; r=f[x_]:>a*x; a=3; f[4]/.r    (* 12 *)
```

The emitted forms are `mmaRule`, `mmaRuleDelayed`, `mmaReplaceAll`, and
`replaceRepeated`. Native `.ws` rule syntax retains its existing semantics.
`replaceRepeated(expr, rules, limit)` defaults to 65,536 passes; converted
`MaxIterations` accepts an integer from 0 through 1,000,000. An exhausted budget
raises `E_REPLACE_LIMIT`, rather than returning an unfinished expression. Plain
rule cycles are detected early. Pattern/delayed rules use the budget, since a
repeated expression can coincide with changing external state. Lists of rule
lists run independently. Immediate pattern RHS values outside the supported
scalar/list representation are rejected explicitly.

The evaluation timing follows the distinctions in Wolfram's
[Rule](https://reference.wolfram.com/language/ref/Rule.html),
[RuleDelayed](https://reference.wolfram.com/language/ref/RuleDelayed.html), and
[ReplaceRepeated](https://reference.wolfram.com/language/ref/ReplaceRepeated.html)
documentation. WolfSymb's explicit failure on nonconvergence is its own contract.

## Options and unsupported semantics

There is no global option-discarding pass. Option positions and accepted meanings
are specified per operation. Rule data is preserved as data. Current accepted
calculation options include scoped `Assumptions` for `Simplify`, `FullSimplify`,
`Refine`, `Solve` and `Integrate`, and bounded `MaxIterations` for `ReplaceRepeated`.
Stage 2 supports sign, real/complex, integer and rational-interval facts; other
predicates remain explicit residual constraints. Nested scopes intersect before
evaluation and restore the parent scope afterward. Supported plot options are
translated; omitted presentation options produce partial diagnostics. Unsupported
calculation or delayed plot options reject conversion.

`PrincipalValue`, `GenerateConditions`, `WorkingPrecision`, `AccuracyGoal`, and
`PrecisionGoal` survive in the input tree and diagnostics when unsupported.
`N[Pi,50]` computes at the requested precision; `NSolve[...,WorkingPrecision->50]`
is explicitly rejected until the numerical solver implements that contract.

Recognized unsupported System function heads are rejected instead of becoming
generic symbolic functions. The shipped inventory contains the 584 System symbols
identified in the downloaded corpus, plus explicit additions in the converter.
It is not a complete Wolfram symbol database. Explicit System-context qualifiers are
retained by the reader; unsupported qualified heads are rejected even outside
the inventory. Common higher-order function positions are checked too. Static
recognition is not a general implementation of Wolfram's dynamic symbol resolution.
User-defined heads remain usable and receive partial diagnostics.

Package imports (`Get`, `Needs`, `ParallelNeeds`), unsupported held/evaluation
forms, attributes, and timing forms are reported explicitly. Stage 1 does not
implement a Wolfram package loader or its complete evaluation model. Compatibility
rule closures are process-local interpreter values; the JSON report serializes
source syntax and diagnostics, not executable closures or persistent kernel state.

Stage 2 adds `Refine`, a distinct bounded `FullSimplify` profile and `ComplexExpand`
with real defaults and explicit complex variables. Converted `Re`/`Im`/`Conjugate`
retain general complex semantics independently of native script conventions.
Source denominators and logarithm exclusions survive cancellation in the bridge's
`compatibility.domains` and the converter's `source_conditions`; `W_REGION` also
shows retained exclusions in script output. See the [assumptions guide](reference/guide-assumptions.md).

## Exact matrices and sparse arrays

Stage 3 maps `LinearSolve`, `RowReduce`, `MatrixRank`, `NullSpace`,
`CoefficientArrays`, `SparseArray`, `MatrixPower` and `LatticeReduce` to exact
interfaces. `LinearSolve` accepts vector and matrix right-hand sides; its unary
form constructs a reusable inverse operator for nonsingular square matrices of
order at most 64. Singular consistent systems with an explicit RHS choose zero
free coordinates. Inconsistent systems reject.

Matrix coefficients belong to `Q(i)(parameters)`. Generic rank, nullspace, RREF,
inverse and solve results expose sufficient nonzero-pivot conditions through
Python reports or `W_REGION` messages with a `conditions` payload. `Assuming`
scopes apply, and rational singleton parameter equalities specialize before
evaluation. This is not general parameter-space case splitting.

Sparse arrays require explicit index-list rules, dimensions and a zero default.
Mathematica/script indices are one-based; Python index tuples are zero-based.
First duplicate wins, including a first zero. Pattern rules, delayed rules,
automatic dimensions and nonzero defaults are unsupported. `Normal` bounds the
allocation; `Dot`, `Transpose`, matrix solvers and tensor contraction retain
sparse storage. Scalar sparse arithmetic is limited to documented operations.
The duplicate policy follows [SparseArray](https://reference.wolfram.com/language/ref/SparseArray.html).

`CoefficientArrays` returns sparse degree tensors, assigning each monomial to
nondecreasing variable slots. Repeated contraction reconstructs the polynomial,
as in the default [CoefficientArrays](https://reference.wolfram.com/language/ref/CoefficientArrays.html)
convention. Explicit symbol variables and degree at most 30 are supported;
`Symmetric` and pattern-variable specifications reject. Matrix `Method`,
`Tolerance`, `Modulus` and numerical precision options are not silently dropped.

`LatticeReduce` uses FLINT LLL for bounded exact integer inputs and verifies
lattice preservation. Python can also return its unimodular transformation.
`Eigenvalues` retains the exact linear/quadratic-factor restriction; unsupported
higher degrees now raise `E_UNSUPPORTED_DOMAIN` rather than an internal Python
error. General numerical spectra remain Stage 6.

See the [exact matrix guide](reference/guide-exact-matrices.md) for result shapes,
resource bounds, serialization and API examples.

## Reproducible fixtures

```sh
.venv/bin/python tools/run_compatibility_fixtures.py \
  --output docs_external/development/physics-stage3-audit-results.json
```

Each authored/reviewed task runs in a fresh process, with a 15-second wall budget,
10-second CPU budget and 1-GiB memory budget. CPU and wall limits are enforced;
resident memory is sampled every 0.1 seconds and checked at exit. Linux additionally
uses an address-space limit. Sampling is not a hard instantaneous memory cap on
macOS. These budgets contain reviewed regression calculations, not arbitrary code.

The result records source/binary hashes, fixture provenance, separate parsing,
conversion, execution and validation statuses, timings, and peak resident memory.
Exit 0 means all declared expectations hold, including expected rejections.
It does not mean all 27 tasks compute.

The current audit manifest incorporates Stages 2–3 improvements; earlier reports
and result snapshots remain historical. Select stage-specific manifests with
`--manifest tests/fixtures/compatibility/cases-stage2.json` or
`--manifest tests/fixtures/compatibility/cases-stage3.json`.

See the [Stage 1 report](development/physics-stage1-report.md),
[Stage 2 report](development/physics-stage2-report.md),
[Stage 3 report](development/physics-stage3-report.md),
[fixture manifest](../tests/fixtures/compatibility/cases.json), and
[original-cell provenance](../tests/fixtures/compatibility/physics_source.json).
