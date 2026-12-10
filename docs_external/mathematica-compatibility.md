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
forms and attributes are reported explicitly. `Timing` and `AbsoluteTiming` return
`{seconds, value}` (both wall-clock, an exact rational to the microsecond). Stage 1 does not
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
`Tolerance` and numerical precision options are not silently dropped; `Modulus`
is supported for the four solvers (next section).

`LatticeReduce` uses exact LLL for bounded exact integer inputs and verifies
lattice preservation: converted `LatticeReduce[m]` runs the classical δ = 3/4
algorithm (Mathematica's basis in most cases), Python `lattice_reduce` defaults to
FLINT's δ = 0.99 reduction (`method="textbook"` selects the classical one). Python can also return its unimodular transformation.
`Eigenvalues` retains the exact linear/quadratic-factor restriction; unsupported
higher degrees now raise `E_UNSUPPORTED_DOMAIN` rather than an internal Python
error. General numerical spectra remain Stage 6.

See the [exact matrix guide](reference/guide-exact-matrices.md) for result shapes,
resource bounds, serialization and API examples.

## Notebook constructs: associations, `Modulus`, series, tensors

Added for converted research notebooks (the A⁽³⁾ Virasoro–Shapiro bootstrap). The script functions are in the
[notebook compatibility guide](reference/guide-script-notebook-compat.md).

| Mathematica | Behaviour |
|---|---|
| `<|k -> v, ...|>`, `Association`, `Lookup` (with `Key[...]`), `AssociationThread`, `KeyValueMap`, `KeyExistsQ`, `KeySelect`, `Keys`, `Values` | Ordered tables with structural keys (`{1, 0}` is one key). `a[k]` looks up (`Missing["KeyAbsent", k]` if absent), `a[k] = v` updates, `f /@ a` maps values, `Normal[a]` gives rules, `Length[a]` counts, `c a` scales values. |
| `MatrixRank`, `NullSpace`, `RowReduce`, `LinearSolve` with `Modulus -> p` | Exact over GF(p) for a prime p < 2^63 (FLINT `nmod_mat` in C++); lists of rows or `SparseArray`; rational entries are reduced (a denominator divisible by p is an error); composite moduli reject. `NullSpace` lists the last free column first, as Mathematica. A 9270 × 1552 sparse system: about 2–6 s. |
| `PowerMod`, `ArrayRules` | `PowerMod[a, -1, p]` is the inverse; `ArrayRules` ends with `{_, ...} -> 0`. |
| `O[x]^n`, `O[x, x0]^n`, `SeriesCoefficient[series, n]`, `ser[[k]]`, `Head[ser]` | Truncated-series arithmetic as in Mathematica: products with exact factors keep the relative order; `Exp`, `Log`, `Sqrt`, `Sin`, `Cos`, `Sinh`, `Cosh` of a series without a pole; coefficients at or beyond the order are `Indeterminate`; parts follow `SeriesData[x, x0, {c...}, nmin, nmax, den]`. |
| `BernoulliB[n]`, `BernoulliB[n, x]`, `CoefficientRules`, `Exponent[p, x, List]`, `InterpolatingPolynomial` | Exact; `CoefficientRules` in decreasing lexicographic order (also `"DegreeLexicographic"`, `"DegreeReverseLexicographic"`). |
| `Outer`, `Transpose[t, perm]`, `Reverse[t, levels]`, `ReplacePart`, `UnitVector`, `DeleteDuplicatesBy`, `Extract`, `RotateLeft`/`RotateRight`, `TakeWhile`, `LengthWhile`, `ArrayQ`, `ArrayDepth`, `MapAt[f, l, {All, k}]`, `l[[a ;; b]]`, `l[[Sequence @@ idx]]`, `f[{##}] &` | Nested lists of any depth; `Outer` goes to the full depth of its lists. |
| `FindIntegerNullVector`, `Rationalize[x, dx]`, `LatticeReduce` | Integer relations by LLL (C++) at the precision of the input; the last non-zero entry is made positive. `Rationalize` with a tolerance works on exact rationals too (decimals are exact in conversion). `LatticeReduce` runs the classical exact LLL with δ = 3/4 and ties rounded to even, computed with integers only (Cohen, Algorithm 2.6.7; the basis of the rational Algorithm 2.6.3), about 0.5 s for a 79-row integer-relation lattice: the same basis as Mathematica 15 on 44 of 47 random lattices (the others differ in row order or sign; both are LLL-reduced). Mathematica itself now uses floating-point L² (Nguyen–Stehlé), so agreement in every case is not expected. |
| `HermiteDecomposition` | `{U, H}` with H the Hermite normal form (FLINT, Pernet–Stein), identical to Mathematica 15 on all 53 test matrices, and a unimodular U with `U.m == H`. U is not unique and matched Mathematica's in 23 of 53 cases. A 390 × 80 matrix takes 0.2 s, also when rank-deficient (Mathematica: 1.1–1.3 s). |
| `TrueQ`, `x =!= y`, `ToString[e, InputForm]`, definitions with `x_ : default` | As in Mathematica. |

Evaluation rules that converted notebooks rely on: in the bridge session an assignment to a name that no
`Module`, `With` or iterator binds is global (also inside `If`, `Do`, `AbsoluteTiming`); `{i, list}` iterates a
computed list; `f[a][b]` with `f[a]` returning a function or an association applies it; `f[{1, 0}] = v` stores a
value for a list argument; `Simplify` and the other algebraic operations act on both sides of a rule.

In the bridge an undefined head keeps list arguments (`f[{1, 2}]`, `Map[f, {{1, 2}}]` is `{f[{1, 2}]}`), and
short undefined heads (`f`, `av`) give no spelling warning.

Known limits: strings are not expression atoms, so an undefined head applied to a string (`av["F0"]`) is an
error (defined functions and association keys accept strings); numerical (ball)
arithmetic inside nested lists is partial; there is no binary transfer for the LibraryLink functions yet.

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
