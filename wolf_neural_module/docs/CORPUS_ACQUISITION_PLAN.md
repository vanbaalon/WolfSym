# Corpus acquisition plan — CA-1.1

Status: implementation plan, 23 October 2026. Subordinate to NS-2 v2.1 and
NS-AUDIT-1. This adds a public-source discovery track to Phase B; it does not
replace its frozen synthetic benchmark or Phase C's reviewed garden factories.
Online discovery is authorized. No public expressions have yet been admitted.
The acquisition mix also includes the user's requested 500 manually designed
synthetic examples. The first [engineering collection](AUTHORED_500.md) now has
50 individually assistant-authored seeds and 450 disclosed scripted variants,
all checked. Human review and partition admission remain pending.

## What makes an expression useful

Collect expressions at the point where a calculation actually needs
simplification: sums of rational coefficients, elimination updates, derivatives,
series coefficients, interpolation formulas and successive substitutions.
Preserve the original representation and the operation that produced it.
An already compact formula alone supplies neither a difficult input nor a search
trajectory. Artificially expanding it creates a synthetic task, which must be
labelled accordingly. Do not inflate a corpus with renamings, zero padding, or
thousands of coefficients from one calculation and count them as independent.

Initial eligibility remains exact scalar rational functions over Q, with
100–299, 300–999 and 1,000–10,000 leaves. Keep smaller expressions as separately
reported controls and larger expressions as a separate stress inventory; neither
fills a shortage in the primary strata. Preserve domain conditions and context.
Reject floating-point approximations, algebraic/transcendental constants,
functions, noncommuting symbols and unrecorded assumption-dependent identities.
Do not replace these objects with unrelated scalar variables to gain eligibility.

Measure variables, degree bounds, coefficient bits, denominator overlap,
tree leaves, unique DAG nodes, repeated-subtree fraction, construction size and
intermediate swell. Report these distributions alongside source/family counts.
Use both LeafCount and the common-denominator/factored-parts goal. Retain easy
inputs, unsuccessful searches and timeouts in the unfiltered evaluation sample;
teacher success must not determine evaluation membership.

## Four complementary collections

| Collection | Purpose | Acquisition and separation |
|---|---|---|
| Owned synthetic computations and ProofGarden | Training and validation supervision | Extend the existing 18/6 training/validation template assignments. Capture intermediate rational arithmetic from independently implemented elimination, interpolation, differentiation and series algorithms. Review the four difficulty factories before scaling; preserve the inverse-scramble control. |
| Authored-500, manually designed synthetic examples | Targeted coverage, development and a separate authored holdout | Design expression mechanisms deliberately, preserve author/construction provenance, and verify every claimed reference. Target 50 construction families with ten substantive examples each; split whole ancestry groups before model selection. Report this collection separately from naturally occurring research inputs. |
| D1-real, private research calculations | Evaluation only | Continue static extraction only within `/Users/k0959535/Dropbox/IntegrabilityProjects`. Freeze the first 200 eligible unique expressions across projects, maximum 20 per notebook. Report shortages. Stored Wolfbook outputs precede held `.nb` output cells. |
| D1-public, externally authored calculations | Separate external evaluation | Start with a bounded discovery/admission pilot. Keep public tasks out of training, model selection and garden seeds. Source-family assignment precedes inspecting solver results. Report public and private results separately. |

The existing coverage-v2 freeze already has 2,000 development and 500 test tasks.
It remains immutable. Public inputs do not silently replace those 500 tasks or
count toward the 5,000 independent garden-family gate. Aggregate statistics from
private research may inform new synthetic generators; expressions, answers and
equivalence-family variants may not enter training.

## Authored-500: a deliberately varied supplement

Add **500 authored examples**, supplementing the synthetic, private and public
collections. Record whether each example was written by the maintainer, the
assistant, or instantiated by a script from an authored recipe. Script-produced
variants are not described as 500 individually hand-written examples. A count
of 500 expressions is not a count of 500 independent mathematical families.
The current staged set has 500 distinct input structures, meets the size counts
below, and uses actual derivative calculations for its larger variants. It has
only 12 conservative ancestry components; the 50 independent-family target and
300/100/100 partition have not been established. See the
[50-seed review sheet](AUTHORED_SEED_REVIEW.md) and
[checkpoint evidence](../reports/authored_500.json).
The subsequent [garden/partition audit](CORPUS_PARTITIONING.md) adds external
ancestry aliases and garden reservations, reducing the partitionable grouping
to nine conservative components. It finds no exact-key garden overlap, but
reserves 60 records through test ancestry and 400 through conflicting historical
train/validation assignments. The 40 unreserved controls are not admitted data.

| Primary mechanism | Construction families | Examples | Intended coverage |
|---|---:|---:|---|
| Hidden cancellation | 8 | 80 | Polynomial common factors, cancellations across separated terms, nontrivial zero/constant endpoints |
| Denominator/subset choices | 8 | 80 | Shared and coprime denominators, partial merging, repeated poles, misleading whole-sum merges |
| Numerator/denominator representation | 7 | 70 | Factoring or expanding one component, cancellation after rebuilding, preserved exclusions |
| Variable/coefficient collection | 6 | 60 | Different collection variables, rational coefficient blocks, sparse versus dense representations |
| Partial fractions | 6 | 60 | Repeated linear factors, irreducible rational factors, multivariate rational coefficients within supported bounds |
| Calculation intermediates | 6 | 60 | Authored differentiation, elimination and series calculations, retaining the operation and original source |
| Search and goal tradeoffs | 5 | 50 | Temporary growth, multi-step improvements, compact versus required-form endpoints |
| Controls and boundary cases | 4 | 40 | Already useful forms, signs, exact rational constants, repeated subexpressions and unchanged best-known results |
| **Total** | **50** | **500** | |

These buckets describe primary coverage, not disjoint mathematical identities.
Related constructions across buckets belong to the same ancestry group. Within
each family, vary structure: denominator sharing, nesting, degree, repeated
subexpressions, coefficient signs and available transformation paths. Mere
renamings or coefficient substitutions are augmentations, not a substitute for
the intended mix. Include cases that resist our present action catalogue; retain
their outcomes instead of rewriting them until a baseline succeeds.

Cross-cutting size targets are **100 small controls below 100 leaves**, **150 at
100–299**, **150 at 300–999**, and **100 at 1,000–10,000**. The small controls do
not fill the primary benchmark's size quotas. Large cases must come from a
meaningful construction; do not pad them to hit a leaf threshold. If a quota
cannot be met without padding or unsupported mathematics, report the shortage.

Start by authoring **one example for each proposed family (50 examples)** and
review its mechanism, domain and retained representation. Then fill the
remaining 450 slots. Each record retains raw input, exact symbol/context map,
domain exclusions before simplification, author/origin, recipe and ancestry ID,
intended phenomenon, size, goals, and any proposed simpler reference or path.
Core automatic normalization may erase a proposed difficulty; classify such
cases as controls or duplicates rather than claiming a hard input survived.

Every claimed input/reference pair receives exact kernel equality and an
independent endpoint check. Replay and check every supplied action path.
Record a reference as best-known or construction-derived; do not claim global
minimum LeafCount from a hand-written answer. Keep unresolved mathematical
checks pending, and quarantine disagreements. Cases without a supplied answer
can remain evaluation inputs, with checked teacher results added separately.

The intended split is **300 training / 100 validation / 100 authored holdout**,
initially 30/10/10 proposed families. Audit whole construction ancestry,
equivalence and renaming overlap against both existing synthetic freezes and
garden seeds before admitting any split. Existing frozen test lineages cannot
be reintroduced as training under new authored names. Assign a related group
as a whole; if isolation prevents these counts, retain the audited smaller split
or replace the proposed family with a new construction. Do not break ancestry
groups to satisfy numerical quotas. Freeze authored holdout membership before
model selection, keep it out of training and report its results separately.

Only admitted training examples may seed additional gardens. The 500-expression
collection and its 50 proposed families do not replace Phase C's four separate
100-example factory reviews, 5,000-family gate or inverse-scramble comparison.

## Online sources, in priority order

The accompanying [source catalogue](CORPUS_SOURCES.json) records discovery
status and evidence URLs. A repository license is evidence to investigate, not
an assertion that every third-party fixture has that license. Pin revisions,
read file-specific notices and retain attribution before importing artifacts.

1. **FUEL / FIRE rational coefficients.** The authors describe standalone
   rational-expression input files and IBP workloads; this directly matches our
   domain. The [paper](https://arxiv.org/html/2304.13418v2) distinguishes ordinary
   coefficient streams from an artificial high-power stress example. The
   [repository README](https://gitlab.com/feynmanintegrals/fuel/-/raw/main/README.md)
   identifies `benchmarks/test.cpp`. Inspect benchmark metadata first, identify
   original input files and their generating reduction families, and measure
   eligible sizes. Dataset reuse terms are unresolved: discovery only until
   artifact-specific permission is established. A paper's open-access license
   does not establish a dataset license.
2. **Ueda's polybench.** This is the
   [multivariate polynomial arithmetic project](https://github.com/tueda/polybench),
   with GCD/factorization workloads and an
   [MIT license](https://github.com/tueda/polybench/blob/main/LICENSE).
   Inspect generator/problem definitions. Polynomial fixtures test parts of our
   search; rational combinations built from them are derived synthetic tasks,
   not naturally occurring rational inputs. Trace their upstream ancestry and
   check overlap with our existing constructions. Do not run the supplied
   benchmark launcher, which can download and invoke other algebra systems.
3. **SymPy rational regression examples.** Inspect static expressions and
   issue provenance in
   [rational simplification tests](https://github.com/sympy/sympy/blob/master/sympy/simplify/tests/test_ratsimp.py)
   and related polynomial tests. The repository's
   [license](https://github.com/sympy/sympy/blob/master/LICENSE) has BSD terms and
   additional notices. Useful for signs, constants, denominator structure and
   past failure cases; often too small for primary strata. Treat input/expected
   output pairs as untrusted mathematical claims and independently verify them.
4. **SimpliPy benchmark corpora.** The
   [author repository](https://github.com/psaegert/simplipy) contains a benchmark
   corpus directory and uses an
   [MIT license](https://github.com/psaegert/simplipy/blob/main/LICENSE).
   Inspect corpus manifests and external-data notices before expressions.
   This is a useful simplification-specific lead, but rational eligibility,
   artifact availability, inherited licenses and construction independence still
   need auditing. Do not equate a repository's reported corpus size with ours.
5. **SRBench / Feynman formulas.** The
   [dataset description](https://cavalab.org/srbench/datasets/) concerns numerical
   regression, including known formulas. The
   [framework](https://github.com/cavalab/srbench) is GPL-3.0; individual data have
   their own provenance. Compact formulas may inspire rational controls, but
   numerical observations do not supply exact simplification targets. This is
   lower priority than actual rational arithmetic intermediates.
6. **arXiv hep-th notebook attachments.** The user's subsequent request adds a
   local archive of **100 original `.nb` files from 84 papers**, with primary or
   cross-listed hep-th membership verified against saved arXiv API metadata.
   The [archive index](../local/arxiv-hep-th-notebooks/INDEX.md) and
   [acquisition receipt](../reports/arxiv_notebooks.json) retain versioned source
   URLs, authors, categories, sizes, retrieval dates and SHA-256 hashes.
   Download at most two notebooks per paper, cap each at 5 MiB and the collection
   at 100 notebooks (500 MiB maximum). Requests are serial, at least 3.1 seconds
   apart, with resumable checkpoints after each attachment. The completed
   notebooks occupy 85.05 MiB; nine oversized attachments were skipped.
   The files remain unevaluated, with zero extracted or admitted expressions.
   Review attachment-specific reuse terms and use the Wolfbook held-data
   workflow before any expression extraction or admission. A paper's license
   link alone does not establish the attachment's code/data license.

**Excluded pending suitable terms:** do not acquire Symbolica code, benchmark
artifacts or derived outputs for this corpus under its currently published
[source-available license](https://github.com/symbolica-dev/symbolica/blob/main/License.md),
whose AI/data provisions restrict such uses without permission. Independently
obtain shared upstream fixtures from their original source where suitable terms
exist. No contact with authors or other people is part of this implementation.

## Admission pipeline to implement

1. **Discover metadata.** Record source URL, project, upstream dataset,
   immutable revision, artifact path, expected size and license evidence. Stage
   downloads locally under `local/corpus-public/`; no private content is uploaded.
   Use an explicit artifact allowlist, maximum 8 MiB per text artifact and 64 MiB
   per pilot job. The separately requested arXiv notebook collection uses the
   5 MiB per-file and 100-file bounds above. Large source archives need a
   separately bounded streaming adapter; this collection fetched direct `.nb`
   attachments only.
   Record unresolved sources as unresolved, rather than bypassing them.
2. **Capture original bytes.** Save content hashes, retrieval date, attribution
   and immutable license evidence before parsing. Keep outputs separate from
   inputs. Never execute downloaded programs, test files or notebooks. Parse
   only a restricted arithmetic AST; Python fixtures need a literal-expression
   adapter, not `eval`, imports or running their tests. Wolfram formats use the
   Wolfbook held-data workflow; validate boxes and reject executable/dynamic or
   ambiguous constructs. Never release held notebook expressions or rerun them.
3. **Normalize syntax, retain semantics.** Record dialect, exact symbol map,
   original bytes/hash, converted CBOR hash, source classification and domain
   conditions before cancellation. Distinguish natural intermediate, published
   simplified answer, generated fixture, and unknown. Unknown inputs are not
   evidence of natural swell. Use bounded parser subprocesses with failure
   receipts; keep unsupported content out of the admitted set.
4. **Group before splitting.** Group by project, calculation/topology,
   generator ancestry, source notebook and equivalence family. Include original
   upstream sources shared between repositories. Compare against both synthetic
   freezes, garden seeds and earlier public admissions. Use exact rational
   keys and exhaustive symbol-permutation keys where currently supported
   (up to four unassumed symbols). Larger cases need a bounded equivalence
   adapter; unresolved overlap checks remain unadmitted. Structural hashes alone
   are insufficient. Keep related families and renamings in one partition;
   cross-collection overlaps become regression controls, not new holdout cases.
5. **Verify without using answers as labels.** Parsing/domain validation and
   input identity checks precede running solvers. Every claimed reference or
   transformation receives exact kernel equality and an independent endpoint
   check. Modular samples remain bug detectors. Inconclusive checks stay pending;
   disagreement quarantines the family. Evaluation inputs need no successful
   teacher path to qualify. Any later garden derived from allowed synthetic
   training inputs retains all existing edge/endpoint/modular admission rules.
6. **Freeze and evaluate.** Select eligible inputs by a versioned, deterministic
   source/family round-robin and hash ordering, before model selection. Store
   immutable manifests, family memberships, source/conversion/kernel hashes,
   rejection counts and shortages. Public holdout expressions/answers remain
   evaluation-only; loaders must reject their use as synthetic/garden seeds.

## Pilot and scale gates

First inventory the five candidate sources above using metadata requests only.
Audit licenses and formats on FUEL and polybench first; if either is unavailable,
record that outcome and continue to the next suitable source. The initial pilot
targets **100 eligible public inputs from at least ten calculation families and
three independent upstream sources**, capped at 20 per workflow. These are
adapter/development examples, permanently excluded from the later frozen public
holdout. Review provenance, domain preservation and parsing on every pilot input.
Report how many files were examined and why each rejected category failed.

After the pilot, target a separate **300-expression frozen D1-public holdout**,
approximately 100 per leaf stratum, from previously unused source families and
at least three independent upstream sources; cap each source at 100 expressions
and each workflow at 20. These are acquisition targets, not claims of available
data. Freeze before model selection; unopened holdout material is evaluated
only after validation decisions. If source independence or eligibility cannot
be achieved, publish a shortage and retain a smaller explicitly scoped set.
Do not pad with derivatives, renamings or expanded versions of pilot examples.

For training, proceed with the already approved **5,000 accepted synthetic seed
families / 150k–400k pre-dedup states**, only after the four factories each pass
their 100-example review. Capture both sides of real algorithmic construction
steps in our own generators, not just inverse simplification scrambles. Start
at 64 states/seed, with eight workers, one FLINT thread each, jobs at most one
hour, and checkpoints at least every five minutes. Keep incomplete, timing-bound
teacher observations separate from admitted deterministic graphs.

Before reporting results, publish tables by source, family, size, goal and
origin class, including unchanged inputs, timeouts, checker failures and complete
end-to-end time. Use the NS-2 cold-cache Mathematica schedule and clustered paired
intervals; checkpoint loading is separate. Public availability does not imply
pretraining novelty, so describe this as source-separated task evaluation, not
a guarantee against every model's historical exposure.

## Delivery order and current evidence

1. **Done:** online source research and a revision-pinned metadata-only inventory
   of FUEL, polybench and SimpliPy; this plan and versioned source catalogue.
   [Discovery receipts](../reports/corpus_discovery.json) include request hashes
   and artifact paths. No online expression admitted, executed or trained.
2. **Next:** complete artifact/license receipts; implement a bounded
   static FUEL-text or polybench-fixture adapter, depending on verified terms,
   with rejection logs, interrupted resume and evaluation-only loader tests.
3. **Engineering batch built:** 50 assistant-authored seeds and 450 checked
   variants, with the planned size mix. Full garden key scanning and restricted
   partition manifests are now implemented. Complete human/construction review,
   resolve historical reservations, diversify ancestry, and assign only audited
   whole-group partitions.
   No authored record is admitted to training or an independent holdout yet.
4. Complete the public pilot and the pending stored Wolfbook/held-notebook
   adapters. Private discovery remains within its authorized root.
5. Review difficulty factories, audit equivalence/source-family isolation and
   freeze D1-public. Begin Phase C scale only after its own review gates pass.

The corpus effort runs alongside the remaining Phase A deadline/regression work.
It does not require a model and must precede claims that a trained policy
generalizes beyond our existing templates.
