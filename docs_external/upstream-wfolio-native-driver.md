# WFolio → WolfSymb: standalone native kernel driver request

Priority: P0 integration contract, proposed 25 October 2026. This is an implementation request for the core agent, not a claim that the interface exists.

## Why

A user reported a Python process crash while evaluating in WFolio. The local notebook service survived. Existing receipts are insufficient to identify that original crash's cause; a native crash in a Python-hosted extension can look like a Python crash. WFolio now tests process-failure isolation and retains exit signals and native stderr. Removing Python does not by itself remove native failure modes, so the native core must remain in a separate supervised process.

Desired evaluation path:

`browser → WFolio scheduler → standalone WolfSymb native executable → typed artifacts`

The scheduler may remain Python. Symbolic evaluation and script parsing in the native driver must not import Python or embed libpython. Keep the existing Python API as an independent client.

## Existing core assets to reuse

- `wolfsymb_core` C++ static library in CMakeLists.txt.
- `cpp/io/kernel.hpp`: `run_text` and `run_facet` with expression/series/limit/numeric result variants.
- `cpp/io/lower.hpp`: parsing, symbol resolution, LaTeX and text projections.
- `cpp/io/cbor.hpp`: versioned expression serialization with contexts.
- `cpp/expr/ops.hpp`: derivative and structural operations.
- `cpp/numeric/eval.hpp`: Arb results and explicit certification state.

`run_text` is a useful entry point but does not implement the full Python `.ws` interpreter, notebook sessions or graphics constructors. Do not advertise full script equivalence from a small operation dispatcher.

## Minimum executable contract

Provide an independently built `wolfsymb-kernel` executable, stdin/stdout framed messages (or a private Unix socket), with separate stderr. Startup handshake must include protocol version, build identity, serialization schema, supported operations/dialects/result types, and resource/interruption support. Python must not be required to read the handshake.

Requests have a unique request_id, explicit method, deadline/budgets, typed inputs, output names and context. Responses retain request_id and emit started, zero or more output/diagnostic messages, and exactly one complete/error terminal event. Native stderr must never corrupt the protocol stream. Bound frame sizes and nesting before allocation.

Required methods:

1. `capabilities` and `health` without running document source.
2. `evaluate`: FacetIR operation/expression input with native evaluation and typed output.
3. `execute`: `.ws` source only when the native interpreter has explicit tested coverage; otherwise return UnsupportedDialect. Do not silently treat unsupported operations as unevaluated functions.
4. `reset`: a clean explicit session. Workbench should support one request per fresh process; Scratch may opt into a persistent session.
5. `interrupt`: cooperative cancellation where available, with hard process-group termination as the client fallback. No automatic replay after a crash.

Supported artifact envelopes should carry:

- Exact scalar numerator/denominator as strings.
- Expression CBOR bytes plus schema, context identity, plain text and LaTeX.
- Numeric balls with real/imag midpoint, radius, precision and certified flag.
- Bounded JSON datasets; explicit structured series/limit values.
- Validated `wolfsymb.visual/*` figure specifications when graphics generation is available; cached browser rendering must stay kernel-independent.
- Structured failures: code, message, source span, unsupported capability and partial-result policy.

Include the native binary/library hash, kernel build version, protocol/schema version and relevant native configuration in computation identity. No Python package scan should be needed for native-only execution. Changes to Python fallbacks must still be identified if a separately selected Python-backed operation is used.

## Rollout and acceptance

First cover exact expressions, arithmetic, diff (including high order), expand/together/cancel/factor, series/limit and Arb evaluation using the existing native entry points. Explicitly report unimplemented symbolic heuristics and graphics/script operations. Retain the Python driver for those declared features until ported.

Cross-check native-driver CBOR/context/LaTeX and numeric precision against the installed core API. Test fresh Workbench and persistent Scratch, deterministic dependency hand-off, cancellation of a native loop, truncated/bad frames, oversized outputs, SIGKILL/native abort, native stderr, and clean restart with no replay. Kill one kernel while another runs and while the browser saves: source and other sessions must survive.

Benchmark cold launch separately from warmed request latency. Measure decode/evaluate/serialize and click-to-visible output separately; use changed expressions to avoid reporting cache hits as computation speed.

## WFolio work already delivered

- Four unused native-Python workers remain ready; independent process startup is the default, forkserver optional.
- Exit code/signal/PID and bounded native stderr are retained after failure.
- Failed Scratch sessions are discarded and restart on the next explicit evaluation.
- Previous artifacts and the HTTP editor service survive forced process exits.
- Honest adapter capability reports distinguish the current isolated Python binding from a future standalone native implementation.

The standalone native executable remains upstream work. This document does not authorize replacing core algorithms with notebook-side approximations.


Update: request-scoped native abort is now implemented in `core/abort.hpp` (`AbortController`, `AbortScope`), integrated with parallel CancelToken inheritance and exposed as Python `abort_scope` / `abort`. Reuse this cancellation mechanism in the standalone native executable; do not add another process-global cancellation flag. See `docs_external/abort-and-continue.md`.
