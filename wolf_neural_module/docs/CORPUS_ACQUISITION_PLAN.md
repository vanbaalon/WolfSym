# Corpus acquisition strategy — CA-1.4

Updated 24 October 2026. Subordinate to NS-2 v2.1 and NS-AUDIT-1.
Targets below are experiment designs, not new training admissions. The static
book-practice pilot described below has been collected and checked.

The active next tranche is the [round-seven execution plan](PERFORMANCE_ROUND_7.md),
following the [literature/code audit](NEURAL_SIMPLIFIER_LITERATURE_AUDIT_AND_PLAN_2026-10-24.md).
Its measurement repair and bounded TRAIN failure/coverage pilot have run: 38
checked panels, 36 informative, with a small positive short-budget development
effect and an inconclusive one-second result. The next tranche should broaden
original mechanisms and student coverage. The pilot's proposed 50/25/25
teacher-CPU allocation was not attained by its row quotas; actual CPU shares
are recorded. The broader acquisition mixture and historical results below
retain their original scope.

**Make original computations the main training source. Capture expressions at
simplification call sites, then build checked transformation graphs. Use
external research expressions to measure transfer.** Prioritize useful checked
decisions per CPU hour and independent construction coverage.

The earlier [multi-step pilot](../reports/multistep_neural_pilot.json) used 436 training and
64 validation records from the original notebook-inspired constructions. Three
action-ranking fine-tunes improved prior networks on that small pilot
(4 wins / 41 ties / 0 losses), but have no advantage over Python B2
(1 / 43 / 1). Value guidance regressed. More data and better orchestration are
both hypotheses to test; a lower loss alone does not justify scaling.


## Round-three follow-up: broader decisions and converted research workloads

The [current experiment](../reports/latest/round3.json) has 326 TRAIN panels,
48 reused validation inputs from two construction mechanisms, and 44,210 audited
garden edges. Its three-seed native comparison gives 60 wins / 216 ties / 12 losses
across two budgets, with guidance around 9% of elapsed time. The descriptive
family interval includes zero. The next round must expand independent coverage
and informative multi-step supervision, alongside resolving the remaining losses.

### 1. Diagnose and freeze the next comparison

Keep the current v3 model, actions and deterministic B2 as controls. Classify
remaining failures by action ranking, variable/target choice, candidate truncation,
growth barriers, operation cost and verification. Use TRAIN diagnostics for
failure mining; validation families remain excluded from training, including
related constructions. No baseline or reference discovered on a held expression
is copied into a training record. Maintain the existing frozen-test reservation.

Choose one change per comparison: richer target/variable features, graph-derived
supervision, or scheduling. Retain three training seeds, equal total wall budgets,
checked anytime curves, censored time-to-baseline and inference/load accounting.
Resolved-only timing ratios are diagnostic; unsuccessful runs remain visible.

### 2. Convert notebook coverage into a workload inventory

On 24 October, a read-only inspection found 100 `.ws` files in the converter's
transient `n7/ws` output. Its summary reports 14,616 converted statements and
11 fully converted, clean-running notebooks. These are converter diagnostics,
not 14,616 eligible mathematical tasks or a verified execution dataset. Sources
are still being revised; register a frozen converter/source snapshot before
admission. No converted script was executed in this inspection.

| Observed source | Static `.ws` evidence | Candidate scalar workload |
|---|---|---|
| 2410.18177, three-denominator angular integrals | `collect(expand(...))`, linear solves for index-shift identities | Rational coefficients of the formal integral basis; do not admit the whole indexed/tensor expression |
| 2404.03456, CY4 construction | `simplify(dot(basischange, M0new, inverse(basischange)) ...)` | Supported rational matrix entries before simplification; unresolved `MatrixPower`/`MatrixExp` dependencies remain ineligible |
| 2509.09765, conformal-block implementation | Finite-level coefficient calculations and `simplify` calls | Resolved rational coefficients; transcendental calls and unsupported series remain excluded |
| 2412.08411, Jordanian-deformation calculation | Metric inversion and derivative-driven matrices | Scalar rational entries where actually eligible; do not replace trigonometric or derivative heads with arbitrary symbols |

The two 2406.15549 reduction `.ws` files were empty in this snapshot and supply
no examples yet. Successful text conversion, absence of printed errors, and
successful execution of a dependency chain are different statuses. In
`--keep-going` runs, later values depending on failed statements remain tainted.

The converter handoff should provide a manifest with paper ID, notebook hash,
cell/statement locator, `.ws` hash, converter and kernel revision, dependency and
execution status, and any loss/approximation marker. Pure arithmetic assignments
can be inspected statically. Dynamic intermediates require a separately bounded,
allowlisted, process-isolated run; no notebook-wide evaluation is required.
Capture eligible inputs at `simplify`, `full_simplify`, `cancel`, `together`,
`factor` and `collect` boundaries before their preprocessing, with goal, designated
variable, scalar domain, symbol map, written guards and producing-operation
provenance. Kernel construction can already erase guards, so retain source
metadata and reject ambiguous recovery rather than inventing conditions.

Notebook expressions remain external/evaluation-only. Aggregate structural
statistics may guide original computation generators. Newly authored generators
must have independent construction provenance and pass protected-family overlap
checks; renaming or changing coefficients of notebook formulas is not a new
independent training source. The inspected workflows are discovery/development
material. Audit prior motif usage before declaring any notebook an unseen holdout.

### 3. Broaden owned training data in measured tranches

First target 2,000 owned seeds spanning at least 60 audited TRAIN construction
families. Separately target 500 development-validation seeds across at least
30 independently held construction groups. These are proposed targets; related recipes
stay grouped, and shortages are reported. Existing 500-seed authored/computation
collections should be re-annotated under the current pinned kernel where eligible;
never rewrite their historical source pins or treat previously trained inputs
as unseen evaluation.

Use this initial teacher-compute allocation, recording actual CPU time rather
than merely seed counts:

| Allocation | Role |
|---|---|
| 50% | Fresh owned calculation intermediates: elimination/Schur complements, inverse/basis-change entries, rational derivatives, finite coefficient recurrences, interpolation and coordinate substitutions |
| 25% | TRAIN-only student failures, disagreement and uncertain decisions where a stronger checked teacher supplies useful continuation evidence |
| 15% | Targeted original factories filling measured structural gaps, using aggregate workload statistics rather than copied notebook expressions |
| 10% | Verified inverse-scramble and easy/stop controls, separately tagged and family-bound |

Most initial seeds should have 100–999 leaves; retain an explicitly reported
small-control group and a 1,000–10,000-leaf stress group. Do not pad leaf counts
with identities. Select calculation dimensions and genuine intermediate capture
points that naturally produce these sizes. Report multistep continuation depth,
temporary growth, operation/variable coverage, unresolved fraction, and unique
ancestry components in addition to total examples. First inspect a 50-seed sample
from new factories before scaling. A constructed horizon is not a proven minimum
solution depth; qualify it against bounded one-action and greedy controls.

Use the same SQLite/CBOR garden and tensor views. Derive additional decisions
from checked subexpressions, graph states and counterfactual branches, retaining
their original family and partition. Prefer informative sibling panels over
thousands of repeated ties. References remain optional seed metadata; search
supplies best-known endpoint and work-penalized continuation labels. Preserve
unknown actions and unresolved continuations, and keep exact, independent and
modular checks separate.

### 4. Widen external evaluation and stage representation changes

Start with 100 eligible scalar notebook expressions across at least 20
paper/workflow groups, capped at five per paper, selected before solver outcomes.
Report shortages rather than relaxing rational eligibility. Add external
rational workloads from the existing FUEL/FIRE and FiniteFlow artifact inventory,
and retain book exercises as small controls. Confirm source terms/provenance and
source-family separation before acquisition or any future training admission.
Maintain separate discovery and later untouched holdout pools; the original
D1-public and D1-real target sizes below remain longer-term gates.

Keep the current cheap conditional encoder as the control. Add cheap designated-
variable degree, coefficient-layout and target-context features if TRAIN probes
show relevant aliasing. Only then compare a small typed expression-DAG encoder
with permutation-invariant sum/product aggregation and target/variable-conditioned
heads. Match training work and actions, enforce float32/native parity, and keep
inference below the existing overhead gate. A larger architecture is not the
first response to an insufficient data or evaluation set.

Finish learned pending-frontier convergence into the parent after the bounded
B2 adapter, preserving action identity, domains, replay and no-model regressions.
Run the equal-budget garden-versus-inverse-scramble ablation before attributing
benefit to the more elaborate data engine. Retain all NS-2 scale/review and
promotion gates; no frozen test is used to choose these changes.

### Implementation checkpoint: owned inputs and converter boundary

The CA-1.4 implementation starts at commit `10ff61b`. It adds bounded disposable
screening processes, source/kernel pins, resumable SQLite staging, conservative
ancestry inheritance, protected-key-only reservations, and original calculation
constructors. Historical exports and source pins are unchanged. Default constructor
variant zero reproduces the old input; coefficient variants retain its ancestry.

Screening 5,520 proposals selected 1,576 TRAIN inputs and 500 development-validation
inputs. TRAIN covers 52 named recipes in 16 ancestry components; validation covers
31 named recipes in seven components. Three captures of one computation remain
one mechanism. The 2,000-TRAIN, 60-recipe and 30-held-group targets have **not**
been met. At most 10% of selected inputs are small controls; the remaining inputs
have 100–10,000 leaves. No solver result influences this selection.

An outcome-independent 400/100 tranche produced 8,368 states and 60,352 edges.
The full replay audit passed, including regeneration and independent endpoint
checks. `learning.graph_views` adds 747 TRAIN intermediate panels, references the
same expression garden, preserves the 100 held roots, and masks unexecuted moves.
Its continuation values are best known in the observed graph, not bounded-search
or global optima. Three width-zero conditional models train with the existing
float32 encoder and pass NumPy/MLX parity. Comparison results and release decisions
belong in the round-four receipt, not inferred from training loss.

The TRAIN-only representation probe found five identical-feature pairs and no
conflicting continuation labels in 1,147 panels. This does not establish that the
representation is sufficient. It leaves the proposed larger encoder behind its
diagnostic gate. No held labels were copied into training.

Natural-computation gardens supplied zero verified inverse construction paths
among their 400 TRAIN roots. Both ablation arms exclude these roots. Fifty
deliberately easy, original factor/expand controls provide verified reverse paths;
they are **one** mechanism, separately tagged. Their comparison cannot establish
a garden-data advantage on natural calculations.

The conservative static reader inspected the converter's 100 source files and
admitted zero inputs. Translation losses and unsupported definitions leave the
100-expression/20-workflow target open. Local snapshots, file hashes and rejection
reasons are retained. No converted script was executed. The snapshot's converter
revision is unknown discovery metadata; no unseen-paper claim is made.

The converter can capture dynamic rational intermediates using
`wolfsymb_neural.data.converted_capture.Boundary.record` **before preprocessing**:

```python
boundary.record(expression, conditions=written_nonzero_conditions, provenance={
    "paper": paper_id, "notebook_sha256": notebook_hash, "ws_sha256": script_hash,
    "locator": {"cell": cell_id, "statement": statement_id},
    "converter_revision": converter_revision, "kernel_revision": kernel.provenance(),
    "dependency_status": "resolved", "conversion_status": "exact",
    "execution_status": "bounded_allowlisted", "guards_status": "captured_before_normalization",
    "operation": "simplify", "producing_operation": "rational matrix-entry construction",
    "symbol_map": original_to_internal_symbol_names,
}, goal=Goal(measure="leaf_count"))
```

Each condition contains `kind="nonzero"`, `digest`, `expression`, and
`expression_cbor`; these must agree and share the expression context. Failed
dependencies, approximations and lost guards remain ineligible. The static reader
accepts only straight-line exact arithmetic and stops after an unknown statement;
it never treats a failed binding as a free symbol or invents an operation result.
Notebook captures remain evaluation-only. Record original notebook/cell mappings
in the handoff; the current discovery snapshot supplies only `.ws` line locators.

Reproduce with `scripts/owned_curriculum_campaign.py` (`prepare`, `graph`, `probe`,
`controls`, `inverse`, `audit`, `losses`) and the existing
`scripts/controller_campaign.py` (`train`, `compare`). Each worker uses one FLINT
thread; jobs are capped at one hour. `data.owned_staging` refuses changed resume
identities. Choose a new output for source changes, retaining old snapshots.
Learned parent-frontier convergence and the no-model integration gate remain
separate open work; the parent currently supports the bounded B2 adapter.

The [qualified round-four receipt](../reports/latest/round4.json) records the
resident-v2 results: 146/355/99 against B2, and 218/250/132 against the prior model
(wins/ties/losses). The B2 interval includes zero. Garden versus inverse supervision
on the matched easy controls gives 29/218/53; the required positive garden-data
interval is absent. The untrained model is worse than B2 under the corrected
protocol. No model is promoted and no natural-garden advantage is established.

The [resident-protocol audit](../reports/round4_resident_protocol_audit.json)
supersedes the earlier measurements. After a timeout, the old runner could charge
worker startup to the next nominally resident request. Every resident-v2 request
now begins with an explicitly warmed worker, with startup recorded separately;
the public cold-start API still includes startup. All affected comparisons were
rerun and their selected paths replayed. Mathematical data audits were unaffected.

Natural TRAIN roots have median 228.5 leaves; validation roots have median 471.
The observed minimum-cost paths within depth eight have multiple steps on
185/400 TRAIN inputs, reach depth five, and temporarily grow on eight inputs.
These are graph diagnostics, not global shortest paths. Five superseded local
pilot/model directories are archived under `local/archive/round4-diagnostics`;
the retained source and measurement receipts remain immutable.

## Next training batch: 500 candidate seeds

| Original computation source | Candidates | Capture point |
|---|---:|---|
| Parameterized linear algebra | 120 | Elimination updates, back-substitution, Schur complements and small inverse contractions; retain scalar coefficients |
| Interpolation and substitutions | 80 | Barycentric sums, rational-map compositions and coordinate substitutions with interacting denominators |
| Differentiation and coefficient calculations | 80 | Quotient-rule sums, rational derivatives, generating-function coefficients and bounded series computations |
| Polynomial and rational algorithms | 70 | Remainder/Bezout calculations, recurrence updates, residue sums and rational reconstruction identities |
| New authored mechanisms | 100 | Coverage gaps involving selected term merges, collection variables, numerator/denominator operations and temporary growth |
| Verified inverse-scramble controls | 50 | Compact original seeds with verified reverse construction paths, separately tagged |
| **Total** | **500** | **350 algorithmic intermediates, 100 targeted constructions, 50 controls** |

Implement these computations ourselves with original parameters. Retain their
resulting representation before global simplification, constructor, producing
operation and domain exclusions. Compact published answers expanded afterwards
are derived synthetic controls, rather than natural calculation intermediates.

A seed needs an expression, goal and domain conditions. References and preferred
paths are optional: teachers discover endpoints later. Preserve unresolved seeds
and easy/stop controls. Do not inflate counts with renamings, numerical coefficient
changes, inserted zero terms or hundreds of coefficients from one calculation.

Target at least 40 distinct construction families, at most 15 candidates each,
and report genuine shared ancestry separately. Named families, seed instances
and independent ancestry components are different counts. The next size targets
are 150 at 100–299 leaves, 200 at 300–999 and 150 at 1,000–10,000. Report shortages
instead of artificial padding. Inspect 20–50 representative computations before
scaling the factories, including whether kernel normalization erases difficulty.

For our own derivative constructions, retain the differentiation variable and
primitive provenance when available. This prepares a later antiderivative
curriculum; current labels and promotion gates remain simplification-only.

## Turn seeds into reusable supervision

Implementation checkpoint, 24 October: the independent
[500-computation-seed batch](SEARCH_SEEDS_SCHEMA.md) is complete (51 named
families, 150 / 200 / 150 by size). It is not the planned 350/100/50 mixture:
the inverse-scramble controls and targeted supplement remain open. Source rows
stay unassigned. The [derived engineering admission](../reports/search_seed_training_admission.json)
excludes 128 seeds through protected-test ancestry/equivalence components;
literal frozen-key non-overlap alone is insufficient. It reserves at least
three independent validation components, including earlier declared validation
relations, before considering teacher outcomes.

The current native 0.1.6 teacher pass ran on 372 eligible seeds: 350 checked
nonempty paths, 1,298 steps, maximum selected depth 16. Twenty-two unresolved
seeds remain observations rather than stop labels. The resulting dataset has
824 training / 460 validation decision states, 5,134 checked counterfactuals
and 305 modularly checked edges. Sixteen out-of-shape states are recorded as
feature exclusions. Current teacher paths include 35 wall-limited observations;
the original 60 diagnostics used native 0.1.3 and remain separate.

This is usable trajectory supervision, not a claim that the 64-state garden
and Phase C gates are complete. Every original construction is regenerated
under the annotation kernel with identical CBOR and construction guards before
replay. Both historical and current source/kernel identities are retained.
Terminal frames are excluded when stopping is unproved, and unexplored actions
remain masked. New models use the same small architecture and require an
equal-time baseline comparison; data volume alone is not promotion evidence.

Harvest inputs at simplification call sites, scalar intermediates and eligible
subexpressions from our computations, then states and counterfactual branches
from checked transformations. All retain the same construction ancestry.
Subtrees, renamings and later student-failure gardens cannot cross its partition.

Prioritize LeafCount for the current network. Store common-denominator queries
with factored polynomial parts as separate goal queries on the same mathematical
states; those labels require a separately compatible trained goal interface.

Start at 64 states per seed, configurable within 30–200. Use bounded B2/B3
teachers and small-catalogue B4 where exhaustive exploration is affordable.
Record action/state/depth limits and proposal truncation. Wall-limited runs
remain timing-dependent observations. Optimality or a shortest path is established
only inside a fully explored stated finite graph.

Label feasible continuations throughout the graph, using best-known normalized
terminal goal cost plus 0.01 per action, including the selected action, and
initial soft-target temperature 0.05. Retain censoring and mask unexecuted
alternatives. Count useful decisions rather than repeated or near-uniform targets.

Every admitted garden edge requires exact kernel equality. Independently check
query endpoints, and retain the deterministic 5% modular edge sample. These are
separate statuses; modular agreement is a bug detector. Inconclusive records stay
pending, and disagreements quarantine the affected family.

After the initial pass, allocate approximately 30% of the next teacher-compute
budget to student failures and uncertain decisions on TRAINING families. Prefer
cases where a stronger checked teacher improves the student, close competing
actions, temporary growth and poorly covered operation pairs. Maintain the base
mixture, controls and a sample of unresolved cases. This allocation is a starting
hypothesis, not an established optimal curriculum. Revisits add supervision, not
independent families.

## External acquisition priorities

Public and extracted private expressions remain evaluation-only under the
current policy. Changing an external source to training requires a separately
recorded decision and an unused, isolated source partition. Public availability
or a repository license alone does not establish artifact-specific reuse terms.

| Priority | Source | Concrete acquisition role |
|---|---|---|
| 1 | [FUEL / FIRE](https://arxiv.org/html/2304.13418v2) | Rational coefficient inputs from IBP/elimination: closest public workload match. Inventory original benchmark files and topology ancestry. Artifact terms remain unresolved |
| 2 | [SymPy rational tests](https://github.com/sympy/sympy/blob/master/sympy/simplify/tests/test_ratsimp.py) | Small regression and boundary controls; preserve issue ancestry. Exclude unsupported functions/constants and tests requiring polynomial-ideal or finite-field assumptions |
| 3 | [FiniteFlow](https://github.com/peraro/finiteflow) | Scout tutorials and analytic inputs associated with rational reconstruction. Finite-field samples and graph declarations alone are not simplification inputs; artifact inventory pending |
| 4 | [Ueda polybench](https://github.com/tueda/polybench) | GCD/factorization component workloads. Rational combinations would be explicitly derived synthetic fixtures, remaining evaluation-only under current policy |
| 5 | Existing hep-th notebook archive | Inspect already-held material from the 100 notebooks before collecting more. Eligible rational calculation outputs become external evaluation candidates, with paper/notebook/cell provenance |
| 6 | Authorized private research | D1-real evaluation only, restricted to `/Users/k0959535/Dropbox/IntegrabilityProjects`, balanced across projects |

FUEL's [paper](https://arxiv.org/html/2304.13418v2) describes nested rational sums
from linear-system calculations, and distinguishes its IBP workload from
polynomial-only benchmarks. This supports its priority; its preferred output
form is not identical to our minimum-LeafCount or factored-parts goals. Keep its
artificial high-power stress example in a separate origin class.

[FiniteFlow](https://github.com/peraro/finiteflow) reconstructs multivariate
rational functions and deliberately avoids large symbolic intermediates.
Its tutorials are a lead to inspect, not an already available large expression
corpus. Its [MIT license](https://github.com/peraro/finiteflow/blob/master/LICENSE.md)
is repository evidence; individual examples still need provenance review.
[Polybench](https://github.com/tueda/polybench) explicitly targets GCD and
factorization. Use a static adapter rather than its launcher, which can download
and invoke other algebra systems.

[SimpliPy](https://github.com/psaegert/simplipy) stays a secondary corpus lead
until rational eligibility and artifact terms are known.
[SRBench](https://cavalab.org/srbench/datasets/) targets numerical regression;
its formulas are a lower-priority source for exact rational simplification.
Broad web/PDF formula scraping and more notebook downloads have lower priority
than inspecting the existing archive and capturing computation intermediates.
Keep the existing exclusion of Symbolica artifacts without suitable permission;
use eligible original upstream fixtures instead. No contacting people is authorized.

## Acquisition and evaluation sequence

1. Inspect the small factory sample, then produce the 500-seed staging pool.
   Keep new records unassigned and unadmitted until the ancestry/overlap review.
2. In a separate discovery track, inspect metadata and terms for at most 50
   candidate files across FUEL, SymPy, FiniteFlow and polybench. Reuse existing
   receipts, pin revisions and select an explicit artifact allowlist before parsing.
3. Retain the external adapter pilot target: 100 eligible public inputs, ten
   calculation families and three independent upstream sources, at most 20 per
   workflow. Pilot families stay outside the later public holdout. Shared FUEL,
   FIRE or mirrored examples do not count as independent sources. Report shortages.
4. Freeze a separate 300-input D1-public holdout from unused source families:
   roughly 100 per leaf stratum, at least three independent upstreams, at most
   100 per source and 20 per workflow. D1-real retains the first 200 eligible
   unique expressions, at most 20 per notebook, distributed across authorized
   projects. Teacher success never determines evaluation eligibility.
5. Compare old data with the augmented mixture using equal training budgets,
   seeds 0/1/2, fixed architecture/actions and action-ranking inference control.
   Measure search quality against prior networks and B2 under shared wall ceilings.
   The earlier value-control experiment changed multiple factors; it is not a
   frozen data-only ablation. Keep all frozen tests closed during model selection.

## Books and exercise banks: an implemented practice track

Use structured, attributable exercise statements to test basic coverage and
output forms before larger research inputs. Books supply inputs; our deterministic
teacher supplies checked paths. A printed answer is neither required supervision
nor proof of a globally shortest path. Preserve worked-example statements,
standalone exercises and derived subtasks as different origin classes.

| Source | Useful material | Implementation / next step |
|---|---|---|
| [ORCCA, Portland Community College](https://github.com/PCCMathSAC/orcca) | Multiplication/division and addition/subtraction of rational expressions, complex fractions, factoring by grouping and special polynomials | Implemented static PreTeXt reader; **36 unique practice inputs**. CC BY 4.0 notice and required attribution retained |
| [Active Calculus, Matthew Boelkins](https://activecalculus.org/acs/) | Rational functions and partial fractions; later, antiderivative preparation | Implemented reader for static rational integrands: **seven inputs**. Integration variable retained; current task is simplification. Source says CC BY-SA without a version; version review remains pending |
| [OpenStax Intermediate Algebra 2e](https://openstax.org/books/intermediate-algebra-2e/pages/preface) | Chapter 7, especially rational arithmetic and complex fractions in §§7.1–7.3 | Metadata-only lead. Current publisher terms say CC BY-NC-SA 4.0 and require permission for ingestion into LLM/generative-AI offerings. No expressions acquired; do not assume older CC BY terms |
| [Judson, Abstract Algebra: Theory and Applications](https://github.com/twjudson/aata) | Polynomial division, GCD and factorization exercises | Advanced discovery lead; repository describes a GFDL text. Inspect artifact notices and restrict to Q-polynomial/rational tasks; finite fields, quotient rings and proof questions are outside current scope |
| [WeBWorK Open Problem Library](https://github.com/openwebwork/webwork-open-problem-library) | Large exercise inventory, often linked from the books | Discovery lead only: PG templates are programs. Do not execute them or inherit a blanket license from the containing book. A separately reviewed static adapter and per-problem notices would be required |

The implemented pilot is `local/textbook-practice-v1`, with source and check
hashes in [the receipt](../reports/textbook_practice_pilot.json). It contains
**43** structurally/domain-deduplicated inputs: **37 worked-example statements,
three exercises and three activity tasks**. By conversion role there are 31
arithmetic questions, five rational-function formulas and seven explicitly
derived rational integrands. All have fewer than 100 leaves; these are small
controls, not a contribution to the three large research size strata or the
next 500 owned training seeds. Chapter grouping is recorded, not claimed to
establish independent construction families.

`wolfsymb_neural.data.textbook_exercises` implements `collect`, `verify` and
`practice`. The source allowlist pins repository revisions and Git blob hashes;
receipts retain SHA-256, chapter paths, XML IDs/locators, statement bytes,
license notices and attribution. Static arithmetic conversion captures written
divisors before normalization. Unsupported/ambiguous notation, includes,
executable/randomized problems and answer/solution/hint content are excluded.
Given identities in a question are checked separately; they are not treated
as answer-key targets. Integral bodies are labeled derived simplification
tasks; integral evaluation and transcendental expressions are not implemented.

Collection is capped at 8 MiB per file, 64 MiB per job and one hour, with pinned
resume and atomic file checkpoints. Practice records full selected paths,
exact checks, replay and eight guarded independent rational evaluations,
checkpointing each case. It reports LeafCount and hard-form attainment separately.
Independent sampled evaluations are bug detectors, not certificates.

Keep the original book exercises and their variants **external/evaluation-only**.
The pilot is a diagnostic practice pool, with both training and frozen-evaluation
admission false. Before freezing any book-based holdout, audit overlap and
ancestry against existing registries, retain all related chapter/exercise
variants together, and reserve whole source groups. No zero-overlap or neural
benefit claim is made by collecting this pilot. Extending it follows the same
allowlist and rights review; do not pad to a requested count with renamings.

Prioritize harder static rational exercises from unused chapters and sources
after reviewing the pilot's failures. Track domains, relevant action pairs,
temporary growth and teacher effort. If exercise structure suggests a new
owned computation factory, implement the mathematical mechanism with original
parameters and provenance; copying or reparameterizing a book problem does not
turn it into owned training data. Retain the designated variable and source
task for a later antiderivative track without mixing calculus labels into the
current simplification curriculum.

## Eligibility, ancestry and extraction

Initial mathematics is exact scalar rational functions over Q. Preserve original
bytes/representation, context, symbol mapping and divisors before cancellation.
Record leaves, unique DAG nodes, variables, degrees, coefficient bits, denominator
sharing and intermediate swell. Do not replace unsupported functions with unrelated
scalar variables to claim eligibility.

The current encoder supports at most 512 unique DAG nodes and eight variables.
Larger valid expressions belong in a stress inventory rather than truncated graphs.
Large LeafCount can fit through shared subtrees. Prefer up to four variables where
natural because exhaustive renaming checks currently stop there. Missing canonical
or renaming checks remain pending rather than being reported as zero overlap.

Group construction/equivalence ancestry before splitting. Topic tags, inspiration
and actual mathematical ancestry are distinct metadata. Sharing an operation alone
does not establish shared formula ancestry. Existing conservative reservations
remain binding. Report connected components and keep related groups intact; never
break groups to fill quotas. Reserve validation components across size strata,
addressing the latest pilot's five held families in only two components.

Audit against both frozen synthetic registries, earlier authored collections and
garden states. Coverage-v2-r2 remains immutable at 1,500 train / 500 validation /
500 test. Real/public expressions, answers, subexpressions and equivalence-family
variants cannot seed training gardens. Aggregate structural statistics may inform
new original generators; copied expressions may not.

Parse external artifacts as restricted static arithmetic. Never execute downloaded
programs/tests or rerun source notebooks. Wolfram material uses Wolfbook's held-data
workflow with validated boxes and no release of held code. The existing archive
has supported held motif work; no extracted notebook expression is admitted to
training. Private discovery follows no links outside its authorized root and skips
`.mx` and online-only files. Pure-expression text precedes stored Wolfbook outputs,
then held notebook output cells.

## Resources and scale decisions

Keep datasets and content-addressed blobs local. Retain URLs, exact revisions,
artifact terms, hashes, origin class, family lineage and parser/check statuses.
Public pilot limits remain 8 MiB per text artifact and 64 MiB per job. The existing
notebook archive uses 5 MiB per file and 100 notebooks. Larger archives need a
separately bounded streaming adapter.

Use at most eight CPU workers, one FLINT thread each, jobs capped at one hour,
and checkpoints at least every five minutes. Preserve the 24 GiB MLX limit for
training. Resume requires identical sources, configuration and data identity.

For each source report files examined, eligible seeds, independent construction
groups, checked states/edges, useful multi-step and uphill paths, timeouts,
unsupported actions, unresolved checks and feature exclusions. Measure useful
checked decisions per CPU hour and stored GiB. Retain easy/stop controls and
outcome-unfiltered evaluation tables.

Scale sources when they add coverage and checked useful continuations at acceptable
cost. Scale training after validation search quality improves under equal total
time. Attribute failures to missing actions, weak decisions, feature limits or
runtime overhead. Keep negative results and source ablations. No model-size
increase is justified merely by falling loss or a growing expression count.

The engineering batch does not satisfy Phase C's four 100-example factory reviews,
5,000 accepted seed-family / 150k–400k pre-dedup-state targets, or inverse-scramble
comparison. Seed instances, construction groups and correlated graph states are
reported separately. Frozen ablations, independent D1-real reporting, cold-cache
Mathematica observations and no-model parent regressions remain release gates.

See [CORPUS_SOURCES.json](CORPUS_SOURCES.json) for source status. Historical receipts
retain their original meaning. The new authored admission is the user-authorized
derived split in [the admission receipt](../reports/multistep_training_admission.json);
original exports remain unassigned and unchanged.
