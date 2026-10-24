# Corpus acquisition strategy — CA-1.3

Updated 24 October 2026. Subordinate to NS-2 v2.1 and NS-AUDIT-1.
Targets below are experiment designs, not new training admissions. The static
book-practice pilot described below has been collected and checked.

**Make original computations the main training source. Capture expressions at
simplification call sites, then build checked transformation graphs. Use
external research expressions to measure transfer.** Prioritize useful checked
decisions per CPU hour and independent construction coverage.

The [latest pilot](../reports/multistep_neural_pilot.json) used 436 training and
64 validation records from the original notebook-inspired constructions. Three
action-ranking fine-tunes improved prior networks on that small pilot
(4 wins / 41 ties / 0 losses), but have no advantage over Python B2
(1 / 43 / 1). Value guidance regressed. More data and better orchestration are
both hypotheses to test; a lower loss alone does not justify scaling.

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
