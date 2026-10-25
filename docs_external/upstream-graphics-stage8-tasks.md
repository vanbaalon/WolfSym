# Stage 8 core integration handoff

Status: graphics adapters implemented using the available APIs. These follow-ups
extend coverage; they do not block the existing offline Stage 8 viewers.

## Existing APIs used — do not reimplement

- `api.digest`, `stats`, `subexpr`, `Expr.args`, `serialize` / `deserialize`:
  stable native DAG identities, exact slot paths, assumptions/context and CBOR.
- `TensorExpr.terms/free`, tensor head slots, groups and identities, index spaces,
  subspaces, variance, metrics, deltas, curvature and derivative ancestry.
- `canonicalize_indices`, `tensor_reduce(..., certify=True)` and
  `tensor.check_certificate`: prepared forms and actual certificate checks.
- `simplify(..., report=True)` and `apply_action`: action/path/cost/condition
  records and exact replay. Generic core `trust` strings are not substituted for
  an independent certificate check in the graphics layer.
- `NCElement.to_expr()` exposes ordered `ncmul` words. This is available today;
  it is not a complete portable algebra-declaration/trace export.

## Requested follow-ups

1. **Public versioned tensor serialization / declaration identity API.**
   Graphics currently serializes the existing public Python declarations into a
   bounded transport and reconstructs shared registries for certificate replay.
   A core-owned immutable tensor transport would avoid duplicating the shape of
   `terms/free`, derivatives and space/head declarations. Preserve distinct
   same-name spaces/heads, subspaces, typed zeros, ordered slots and nested
   dimension-certificate descriptors. Prefer stable declaration IDs and a
   portable checker entry point; never recover identity from printed names.

2. **Versioned noncommutative algebra declaration and reduction trace export.**
   The existing `NCElement.to_expr()` and expression bridge retain normal-form
   word order. Please expose a complete safe snapshot of algebra families,
   coefficient domain, Ore data, relations/exchange templates and conventions,
   plus individual normalization/rewrite events with matched word positions,
   signs, before/after identities and available evidence. Existing `.rules()`
   and `.exchange_templates()` are useful but are not a full trace or complete
   portable algebra schema. A window confluence check must remain distinct from
   a proof for all indexed families.

3. **Per-step strategy telemetry, without changing existing report behavior.**
   `simplify(report=True)` already supplies actions, paths, result expressions,
   costs, global conditions and search status. Optional per-action elapsed time,
   local conditions, rejected candidates/reasons and parent/search-state IDs
   would enrich the timeline. Missing timings are shown as unavailable now;
   do not supply estimates as if measured. Learned-policy scores, when added,
   must remain heuristic search preferences, not truth probabilities.

4. **Explicit binder/head semantics for future custom-call diagrams.**
   The native serialized expression is already preserved losslessly. For
   semantic binder highlighting beyond typed tensor contractions, expose bound
   argument positions, scopes, alpha-renaming rules and native occurrence IDs
   for supported heads. Graphics should not infer these from a head name such
   as `integral` or from repeated printed symbols.

## Reference implementation and acceptance

- `python/wolfsymb/viz/algebra.py`: adapters, exact source round trips, native
  action replay, certificate records and Python `recheck_diagram`.
- `graphics/src/algebra-*.ts`: restricted viewer, deterministic layouts and
  portable inspection/collapse/step state.
- `examples/graphics_algebra.py`: ten offline reference views, including an
  accepted and a deliberately rejected certificate.
- `tests/unit/test_viz_algebra.py`: same-name declarations, source paths,
  typed zeros, derivative ancestry, dimension witnesses, tampering, replay and
  portable schema checks.

The browser remains a viewer of exported verification records. It does not run
a symbolic kernel, authenticate hand-edited JSON or claim graph isomorphism is
a tensor proof. Optional browser checker/WASM work belongs to the later numerical
services stage and needs an independent trust boundary.
