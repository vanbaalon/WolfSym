# Ordinary expression construction: diagnosis and improvements

26 October 2026. Ordinary `matrix_dot(A, B, compact=False)` results now take
about **2.3–4.3 times less time** than the previous recorded run on this corpus.
The result is still a nested Python list of actual `Expr` values. Small-integer
products remain slower than Mathematica even when its result is explicitly
unpacked. The larger-integer and rational cases have lower observed medians.
These are shared-machine measurements, not controlled universal speedup claims.

## What Mathematica actually constructs

Displaying a list does not establish its internal representation. In Mathematica
15.0.1 on this machine, all five small-integer `Dot` cases produce packed arrays,
even though the imported inputs are unpacked. **`Normal[result]` remains packed.**
``Developer`FromPackedArray[result]`` produces an explicitly unpacked list, with
exactly equal values. For the 512×512 case:

| Representation | PackedArrayQ | ByteCount |
|---|---|---:|
| Input A | False | 6,426,880 |
| Dot result | True | 2,097,304 |
| Normal[Dot result] | True | 2,097,304 |
| Explicitly unpacked result | False | 6,426,880 |

This was checked in the existing Wolfbook kernel and saved in
[the benchmark notebook](../../tests/benchmarks/physics_stage3.wb). No rendering,
printing, checksumming or text serialization is inside either system's timed calls.
Thus the old comparison did not time either system “writing out” the expression.
The new comparison includes explicit unpacking on the Mathematica side.

## Why ordinary WolfSymb output was expensive

Source inspection and sampling found substantial work outside multiplication:

- Numeric construction allocated a candidate `NumberNode` before checking whether
  the context already contained the same value. Even a successful lookup incurred
  allocation/destruction of the candidate.
- Small integers used the general expression hash table and full numeric equality,
  involving pointer chasing and rational/Gaussian-number machinery.
- Every result position created a separate nanobind/Python wrapper, even for an
  integer already appearing elsewhere in the same result.
- `normal()` copied compact data to a temporary FLINT rational matrix before
  constructing expressions, adding a full pass and allocation.

The improvements are in [numeric interning](../../cpp/expr/number.cpp),
[the integer index](../../cpp/expr/integer_table.hpp), and
[matrix materialization](../../bindings/matrices.hpp):

1. Probe with a stack numeric value; allocate a node only when the value is absent.
2. Use a contiguous, open-addressed weak index for machine-integer atoms. Context
   shard locks, canonical node identity, structural hashes and reference-counted
   lifetime remain unchanged. Backward-shift deletion avoids tombstone buildup.
3. Reuse immutable integer wrappers within a result through a bounded direct-mapped
   cache, and construct ordinary wrappers through nanobind's public instance API.
   Collisions only reduce reuse. No wrappers or result matrices are cached across calls.
4. Materialize compact data directly without the temporary FLINT copy. Borrowed
   packed rational values are copied into scalars; owned native results can transfer
   their rational storage.

The integer index retains capacity after deletion, as the previous hash table did,
but does not keep expression nodes alive. Generic rational/Gaussian atoms still
use the general interning table. The stack-probe improvement benefits numeric
construction outside matrices too; this report does not claim a measured speedup
for every symbolic workload.

A suspected shard/bucket collision problem was **ruled out**: this build uses
prime bucket counts, and the diagnostic observed a maximum chain of seven with
65,540 nodes. The general hash policy was left unchanged. See
[the diagnostic](../../tests/benchmarks/physics_stage3_normal_bucket_before.json).

## Full ordinary-list products

Warm medians in milliseconds. “Previous WS” is the preserved forced-list result
from the [compact-storage report](physics-stage3-dot-performance.md), before these
ordinary-expression changes. “Current WS” always passes `compact=False`.

| Case | Previous WS | Current WS | MMA default Dot | MMA Dot + explicit unpack |
|---|---:|---:|---:|---:|
| dot-48 | 0.505 | 0.210 | 0.044 | 0.066 |
| dot-128 | 4.174 | 1.419 | 0.326 | 0.534 |
| dot-256 | 20.552 | 6.414 | 1.185 | 2.011 |
| dot-512 | 128.977 | 29.764 | 5.159 | 8.149 |
| dot-1024 | 611.888 | 226.177 | 22.764 | 36.248 |
| dot-128-40bit | 6.201 | 2.647 | 5.634 | 5.536 |
| dot-256-40bit | 30.190 | 12.389 | 33.588 | 33.404 |
| dot-32-170bit | 0.850 | 0.376 | 0.501 | 0.454 |
| dot-32-rational | 0.307 | 0.136 | 1.374 | 1.408 |

The last four Mathematica products are already unpacked; their two columns measure
essentially the same operation and differ through timing noise. All **nine**
cross-system comparisons match every scalar via count and SHA-256, and Mathematica
also verifies `SameQ` before/after unpacking. WolfSymb verifies that ordinary product
and `normal()` outputs agree and that every returned entry is an `Expr`.

Five warm batches are calibrated to at least 50 ms or 100 repetitions, with
first-call timings stored separately. Inputs are constructed outside the timer;
packing them for each product remains inside. Warm product batches retain the
first result, so already-existing canonical nodes can be reused. Python also holds
the independently checked `normal()` result during its product measurements.
Transient result destruction is included. This is a repeated-call benchmark,
not an estimate of a completely fresh process for every operation.

Python and Mathematica benchmark runs were sequential, with no build or test run
started by this task alongside them. Other machine activity was not controlled.
Mathematica was markedly faster here than in the earlier report, so historical
before/after ratios include load variation as well as code changes. FLINT uses
four threads; Accelerate and Mathematica retain their default thread policies.

## Materialization alone and remaining costs

These calls start with a computed compact product. The first WS column retains
one previously materialized result throughout measurement; the second retains
none, forcing nodes absent from the inputs to be created and released repeatedly.

| Case | WS normal, retained result ms | WS normal, no retained result ms | MMA explicit unpack ms |
|---|---:|---:|---:|
| dot-128 | 1.216 | 1.700 | 0.189 |
| dot-256 | 4.416 | 5.833 | 0.780 |
| dot-512 | 19.927 | 24.837 | 3.163 |
| dot-1024 | 223.332 | 285.004 | 12.377 |

These are separate timings, not additive components of the preceding table.
Materialization remains the main obstacle on large small-integer outputs. The
512×512 result contains 86,665 distinct integers and now uses 144,885 Python
wrappers instead of 262,144. The 1024×1024 corpus case uses a wider random input
range and has 1,034,987 distinct values: the local cache can save very few wrappers.
Each wrapper alone is 32 bytes on this Python build, before native expression
nodes, list slots, interning tables and binding bookkeeping. This change in value
distribution matters when interpreting scaling across the two sizes.

A final 3-second sample of repeated 512×512 `normal()` calls, with one result
retained, still shows numeric lookup/hash/reference handling, binding instance
creation and Python teardown. It is a qualitative profile, not an isolated
per-stage wall-clock decomposition. We do not infer Mathematica's private node
layout from its timing or ByteCount. The measured fact is that explicitly
unpacking its native array is much cheaper than constructing our Python `Expr`
object graph.

Further work should measure a native expression-list representation and cheaper
machine-integer scalar storage. Those are broader representation changes with
identity, context and lifetime implications. This patch preserves the existing
ordinary Python-list/Expr contract and does not claim to close that remaining gap.

The automatic compact threshold remains **256 entries**. A fresh
[size sweep](../../tests/benchmarks/physics_stage3_normal_threshold.json), after the
ordinary-expression changes, still finds compact output faster below that size;
at 16×16, one-shot compact output takes 0.0040 ms versus 0.0321 ms for ordinary lists.
The threshold is a conservative readability choice, not a universal optimum.

## Validation and reproduction

- 359 selected Python regression tests pass across matrices, core expressions,
  polynomials, algebra, number theory, contexts/assumptions, scripts and Mathematica
  compatibility. A final run against the subsequently installed build passes all
  359 in 21.58 seconds; its extension hash is unchanged before/after the run, as
  recorded in [the validation artifact](../../tests/benchmarks/physics_stage3_normal_validation.json).
- 19 selected C++ cases pass, with 307,841 assertions. New tests cover canonical
  numeric identity/hash/lifetime, 50,000 collision/deletion operations against an
  independent map oracle, and overlapping integer/rational construction and
  destruction in eight threads.
- Matrix tests cover full exact integer/Fraction oracles, compact materialization,
  ordinary wrapper identity and independent list-slot mutation, GC lifetime,
  contexts, cancellation and fallback cases.
- Benchmark artifacts record source and installed-extension hashes. The recorded
  sources still match this implementation. The shared workspace subsequently
  replaced the installed extension; timing results belong to the recorded build,
  not automatically to every later build. The later threshold sweep records its
  own extension hash.

Run `uv run --no-sync python tests/benchmarks/physics_stage3_normal.py run`, evaluate
[physics_stage3_normal.wl](../../tests/benchmarks/physics_stage3_normal.wl) through
Wolfbook on the existing benchmark kernel, then run the Python command with
`compare` instead of `run`. The Python runner uses separate workers per case.
The [frozen inputs](../../tests/benchmarks/physics_stage3_dot_inputs.json),
[Python results and hashes](../../tests/benchmarks/physics_stage3_normal_after.json),
[Mathematica results](../../tests/benchmarks/physics_stage3_normal_mathematica.json),
[comparison](../../tests/benchmarks/physics_stage3_normal_comparison.json), and
[final raw sample](../../tests/benchmarks/physics_stage3_normal_sample.txt) are retained.
