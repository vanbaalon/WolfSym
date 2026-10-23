# Garden overlap and restricted partition manifests

This implements the next admission step for the authored collection. It indexes
all stored garden states, joins related candidate records, and validates
whole-component partition proposals. It neither admits training data nor
recertifies historical garden graphs.

## Current evidence

The read-only scan of `local/garden-engineering-v1` indexes **5,111 / 5,111
states across 100 families**, with no unresolved or corrupt nodes. It finds
**zero exact rational/renaming-key matches** against the 500 authored candidates.
The two frozen synthetic indexes also have zero exact-key matches. The garden's
writer kernel differs from the current research kernel; this result is a new
key scan of historical data, not a new 141,402-edge replay or release certificate.

The [restricted manifest](../reports/authored_partitions_v1.json) additionally
joins construction ancestry and alias relationships across registry versions,
candidate equivalences, common seed provenance and garden-family matches.
It produces **nine conservative components**, compared with twelve in the
earlier within-collection audit. Numerical record counts do not create new
independent families.

| Reservation | Candidate records | Permitted proposal roles |
|---|---:|---|
| Existing frozen test ancestry | 60 | Regression, excluded, unassigned |
| Conflicting train/validation lineage reservations | 400 | Regression, excluded, unassigned |
| No external reservation found | 40 | Train, validation, test, regression, excluded, unassigned |

The last row is the same 40 controls available for alternative proposals, not
three disjoint groups of 40. These are conservative constraints across both
historical frozen registries and the old garden assignments. A lineage conflict
does not assert exact expression overlap, actual model exposure, or a trained
model's leakage. No model has been trained. It means the current evidence cannot
justify using that group as an independent new train/validation/test family.

All 500 remain unassigned. The proposed 300/100/100 authored split cannot be
made under these reservations. New independent constructions, or documented
review of overly broad ancestry claims, are needed; the implementation does not
silently relax the policy to hit a numerical quota.

## Indexing without modifying source gardens

The scanner never opens an original garden through `GardenStore`, whose
constructor initializes/migrates database state. It copies stable database and
WAL bytes before SQLite opens them, checks for concurrent source changes,
and materializes a compact local metadata snapshot. SQLite sidecars and
recovery happen only on the temporary local copy. Original blobs are read and
checked against their uncompressed content hashes, with a 4 MiB bound.

Every stored state is inspected, including non-root states. State IDs must bind
their original expression and recorded conditions; CBOR must round-trip; domain
guard digests and declared endpoint check metadata must be consistent. The
scanner computes current-kernel rational keys and exhaustive renaming keys
within the existing four-symbol limit. Domain exclusions are retained in state
identity but deliberately ignored for conservative leakage grouping. These
operations do not replay garden edges or replace their independent checks.

Successful node results are cached with source/snapshot, algorithm and kernel
identities. Owning canonical expressions bound the in-process cache. Timeouts
and unsupported work remain unresolved, never unique fallback keys. Corruption
quarantines the local index. Every node has a durable attempt receipt; one
writer commits results. Jobs use at most eight workers, one FLINT thread each,
and at most one hour. Worker-count changes do not alter completed results.

On reuse, the scanner rechecks source database/WAL receipts and blob contents.
Changed source or changed kernel/code requires a new index directory. An
incomplete index never establishes absence of overlap: the manifest marks the
scan inconclusive and blocks train/validation/test proposals globally.

## Manifest and proposal enforcement

The manifest binds candidate record hashes, frozen manifest/shard hashes,
garden index IDs and the partition-policy source hash. Its connected components
cannot be divided by a proposal. Reservations propagate transitively across a
component, including when the restriction originated from another record or a
garden state.

- Existing test relatives are regression-only for this new collection; they
  cannot be renamed into training or an independent new holdout.
- A single existing train or validation reservation permits only that same
  role, regression or exclusion. Conflicting reservations permit regression
  or exclusion.
- Unreserved components may be proposed for any role, subject to the remaining
  admission gates. An incomplete scan permits only regression or exclusion.
- `unassigned` remains available everywhere. No assignment is made implicitly.

A proposal binds a specific manifest ID and names every component once.
`check-proposal` reconstructs restrictions from the recorded source paths
before validating the proposal. Editing and re-signing serialized permissions
does not bypass that comparison. A structurally valid proposal is still not
training admission: human/construction review, historical garden provenance and
the unimplemented corpus-release path remain explicit blockers. The training
record accessor refuses all proposals until that separate gate exists.

## Reproduction

Use the pinned research environment that generated the recorded keys. From the
parent repository:

```sh
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.data.partition_manifest index-garden \
  wolf_neural_module/local/garden-engineering-v1 wolf_neural_module/local/garden-overlap-index-v1 \
  --workers 8 --seconds 300
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.data.partition_manifest build \
  wolf_neural_module/local/authored-500-candidate-v4 \
  --corpus wolf_neural_module/local/benchmark-candidate-v3 wolf_neural_module/local/benchmark-coverage-v2-r2 \
  --garden-index wolf_neural_module/local/garden-overlap-index-v1 \
  --output wolf_neural_module/local/new-partition-manifest.json
wolf_neural_module/local/venv/bin/python -m wolfsymb_neural.data.partition_manifest check-proposal \
  wolf_neural_module/reports/authored_partitions_v1.json wolf_neural_module/local/authored-partition-proposal-v1.json
wolf_neural_module/local/venv/bin/python wolf_neural_module/scripts/partition_checkpoint.py
```

Manifest output uses exclusive creation. Existing evidence is preserved; choose
a fresh output name for another policy revision. The checked draft proposal
keeps all 500 unassigned and reports `release_ready=false`.

The additional agent's new collection is a separate input. This adapter currently
loads the original authored schema/seed registry; extending it to a new format
must retain provenance checks and must not merge or reassign data automatically.
