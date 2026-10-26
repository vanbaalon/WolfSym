# Algebra, tensor networks and recorded proofs

The algebra views (Stage 8) draw expression DAGs, typed tensor-port diagrams, structural rewrite
comparisons, recorded proof histories and strategy timelines. The figures run
in standalone offline HTML, use vector LaTeX labels, and export the current
view to SVG/PNG and portable JSON/HTML. The toolbar retains three camera
buttons. Selection, subtree collapse, step choice, camera and timeline mode
survive undo, saved state and composed-document export.
Every function named here has a reference page with its options and executed examples: see the [plotting reference](reference/guide-visualization.md).

The reference generator is [`graphics_algebra.py`](../examples/graphics_algebra.py).
Its ten reference pages and this guide's images are actual browser captures:

```sh
.venv/bin/python examples/graphics_algebra.py --output algebra-gallery --images docs_external/images
```

`--vector-previews` makes SVG gallery cards without Chromium. It cannot be
combined with `--images`. PNG/source hashes live beside the images and in the
gallery's `thumbnails/manifest.json`. The browser needs no Python process,
network connection or symbolic kernel after the figure is created.

## Expression DAGs and source inspection

```python
from wolfsymb import symbols, sin, cos, viz
x, y = symbols('x y')
shared = x + y
figure = viz.expression_graph((sin(shared) + cos(shared))**2)
figure.save('expression.html')
restored = viz.diagram_source(figure)
```

![Shared expression DAG with argument-slot labels](images/stage8-dag.png)

Nodes share the core's stable expression digest, rather than a printed-name
comparison. The common `x+y` subtree is drawn once; a badge gives its incoming
edge count. Edges retain their exact `Expr.args` slot numbers. Each node has a
native expression hash, context identity and exact source path. Assumptions,
exact numbers, head definitions and argument order travel in the existing
versioned native CBOR representation. These describe the retained native L0
expression; an earlier input form discarded by core canonicalization cannot
be recovered by the viewer.

Select a node to open its LaTeX formula and source details. Double-click it or
press **Space** to collapse/expand its descendants. Shared descendants remain
visible if another expanded parent reaches them. Arrow keys navigate nodes;
Enter inspects. **View → Diagram** provides a node selector, collapse/expand,
clear-selection and fit controls. Wheel/pinch zoom, pan and the three camera
buttons retain their existing behavior. Fit restores the diagram camera.

SVG carries source metadata and stable graph/node attributes as well as the
vector drawing. `diagram_source` restores mathematics from the source payload;
changing a drawing's layout or selection does not alter that mathematics.

## Typed tensor networks

```python
from wolfsymb.tensor import index_space, tensor_head
L = index_space('L', dim=4)
a, b = L.indices('a b')
T = tensor_head('T', [L, L])
V = tensor_head('V', [L])
network = viz.tensor_network(T(a, -b) * V(b))
network.save('contraction.html')
```

![A typed contraction and its remaining free leg](images/stage8-tensor.png)

Every factor retains its source term/factor position. Ordered ports retain the
slot, actual index space, original index name, variance and contraction binding.
The source payload separately retains each head's declared slot spaces, including
parent/subspace relationships. Upper/lower variance is shown by arrows and port
colors; it never follows a screen position. An edge joins a specific pair of
ports through a term-local binding identity. Different terms never share a
binder merely because they print the same index name. Free indices have
external legs, and typed zeros retain their free signature and ports.

Select a factor, port or edge to inspect its source and highlight its incident
connections. The source includes scalar coefficients, dimensions, metric/delta
and curvature references, head symmetries, multi-term identities and covariant
derivative ancestry. Different spaces or heads with identical printed names
retain distinct declaration identities within the serialized source.

```python
# A new set of native declarations is reconstructed by default.
restored = viz.diagram_source(network)
# Reuse original Python identities when continuing work in the original space:
restored_in_L = viz.diagram_source(network, spaces={'s:0': L},
                                  heads={'h:0': T, 'h:1': V})
```

The registry keys are visible in the tensor source record. They are declaration
identities, not printed-name guesses. The current core's `TensorExpr` factors
commute; their original presentation order is retained in the diagram.

## Prepared canonical forms and signed slot permutations

```python
from wolfsymb.tensor import antisymmetric
A = tensor_head('A', [L, L], antisymmetric(2))
W = tensor_head('W', [L])
signed = viz.tensor_network(A(a, b) * V(-a) * W(-b), symmetry=(0, 0))
c = L.indices('c')
contracted = viz.tensor_network(T(a, -b) * L.metric(b, c), canonical=True)
```

![Declared slot permutation, retaining its coefficient sign](images/stage8-symmetries.png)

![Original network with a prepared core canonical form](images/stage8-canonical.png)

The compact View/Step row switches between original and prepared states.
`canonical=True` computes the alternate form through the existing core
`canonicalize_indices`. `symmetry=(term, factor)` prepares the selected head's
declared permutations, with the corresponding coefficient signs. The browser
selects these exact states; it does not silently reorder ports or run a symbolic
transformation. Arbitrary slot permutations are not assumed to be symmetries.

## Structural comparisons and proof records

```python
from wolfsymb import log
comparison = viz.rewrite_diff(log(x*y), log(x) + log(y),
                             rule='Branch-sensitive recorded pair')
```

![A branch-sensitive comparison remains explicitly unverified](images/stage8-rewrite.png)

Before/after views highlight changed nodes in red/green and retain shared nodes.
Matching includes exact expression/context identities; tensor comparison also
retains spaces, dimensions, slot definitions, variance and term-local binding
structure. Dummy-label renamings can be identified without changing the retained
original labels. This is a structural comparison, not a tensor-isomorphism or
mathematical-equivalence proof.

`rewrite_step` accepts no user-provided `trust=True` or `verified=True` flag.
The supported check paths are:

| Display | What actually happened |
|---|---|
| Core certificate checked at export | `wolfsymb.tensor.check_certificate` accepted the native tensor identity-instance witness. |
| Native action replay matched | `wolfsymb.apply_action` replayed the supplied action and its exact output digest matched the recorded result. This is distinct from an independently checked tensor certificate. |
| Core check rejected | A supported check rejected the witness or recorded output. |
| Unverified recorded step | No supported check was requested; visual similarity establishes nothing. |

```python
from wolfsymb.tensor import riemann_tensor, tensor_reduce
p, q, r, s = L.indices('p q r s')
R = riemann_tensor(L)
before = R(p, q, r, s) * R(-p, -r, -q, -s)
result = tensor_reduce(before, certify=True)
step = viz.rewrite_step(before, result['value'], rule='Bianchi reduction',
                        certificate=result['certificate'])
proof = viz.proof_history([step])
proof.save('certificate.html')
assert viz.recheck_diagram(proof) == [True]
```

![A tensor certificate accepted by the existing core checker](images/stage8-certificate.png)

![The same comparison with a modified certificate is rejected](images/stage8-rejected.png)

The exported witness uses one shared declaration registry for its endpoints and
identity instances. Python rechecking binds it to the retained source endpoints and
regenerates the existing core's exact identity instances, including nested
dimension-dependent descriptors. Separately serialized printed names are not
used to unite index spaces. Source-payload checksums detect accidental changes;
they are not digital signatures.

The offline browser displays an **exported verification record**. It does not
rerun a checker, authenticate an imported JSON author's claims, or promote a
layout, heuristic score or snapshot into a proof. For a newly received or edited
artifact, use `viz.recheck_diagram` in Python. It returns `None` for an unchecked
step, and a Boolean for a recorded supported check. The native core's existing
resource/time limits can surround expensive preparation or rechecking.

## Proof histories and native strategy traces

```python
from wolfsymb import expand, factor, leaf_count, simplify
initial = (x+1)*(x+2)
expanded = expand(initial)
steps = [
    viz.rewrite_step(initial, expanded, rule='Expand product',
                     action={'op': 'expand', 'path': []},
                     cost_before=leaf_count(initial),
                     cost_after=leaf_count(expanded)),
    viz.rewrite_step(expanded, factor(expanded), rule='Factor polynomial',
                     action={'op': 'factor', 'path': []},
                     cost_before=leaf_count(expanded),
                     cost_after=leaf_count(factor(expanded))),
]
history = viz.proof_history(steps)
source = (x**2-1)/(x-1)
trace = viz.strategy_trace(source, simplify(source, report=True))
```

![A native replay history with before/after source diagrams](images/stage8-proof-history.png)

![Recorded simplification costs and the retained nonzero-domain condition](images/stage8-strategy.png)

Proof histories require a continuous chain of source endpoints. The Step row
scrubs its before/after comparisons. **Graphs / Timeline** changes the view;
timeline cards also select steps. Existing `simplify(..., report=True)` records
supply actions, matched paths, costs and domain conditions. They are replayed
against the core; a generic `trust='certified'` string is not copied into the
certificate status. Native string-only actions without a replay adapter remain
unverified.

Timelines retain temporary cost increases. If numeric costs were supplied,
the chart says **Recorded search cost**; otherwise it shows graph node counts.
`elapsed_ms` is optional. Missing timings say **Time not recorded**; they are
never synthesized from step index or file-generation duration. Simplifier
conditions are retained as factors assumed nonzero. They remain attached to the
steps and exports even when the reduced formula has dropped a denominator.

## Composition and portable state

```python
combined = viz.grid([figure, network], columns=1, width=1132, height=1350,
                    names=['Expression', 'Tensor'])
combined.save('algebra-document.html')
```

![Independent source diagrams in one composed document](images/stage8-comparison.png)

Each panel keeps its own selected node, collapse state, camera and active frame.
The shared View menu exposes the active panel's controls. Panel sizes must be at
least **640 × 420 pixels**. Semantic diagrams compose with `grid` and `inset`;
`overlay` explicitly rejects them, since merging source identities and binders
would need a separate mathematical contract.

The optional `algebra` version-1 extension lives on existing VisualSpec v2
leaves. V3 documents carry those leaves. Existing figures and APIs remain
readable. PNG is an actual browser capture of the current vector view; SVG
preserves paths, vector glyphs and source metadata. Prepared JSON/HTML snapshots
preserve the selected state and the bounded replay journal. Restoring a snapshot
never evaluates source text or invokes a symbolic transformation.

## Limits and next integrations

| Item | Bound |
|---|---|
| Source specification | Existing 1 MB limit, including history |
| Native expression source | 4096 tree occurrences, maximum argument depth 48 |
| A graph | At most 256 nodes and 1024 edges |
| Whole diagram | At most 65 graphs/frames, 2048 nodes and 8192 edges |
| A source payload | At most 256 KB |
| Tensor source | 16 displayed terms, 64 factors per term, 32 spaces and 64 heads |
| A tensor head | 16 slots and 128 explicitly recorded symmetries |
| Prepared symmetry frames | At most 16 permutations of one factor |
| Recorded steps | At most 64; tensor witness at most 64 identity instances |
| Replay journal | Existing 64-entry / 128 KB bound |

Layouts are deterministic layered DAGs and term/port rows with routed curves.
They preserve identities rather than optimize every edge crossing. Large dense
graphs may need collapsing and zooming; layout and comparison do not certify
mathematical equivalence. Source-limit errors request a smaller subexpression
rather than silently omit mathematical nodes.

The current native model supports ordinary `Expr` and `TensorExpr`.
`NCElement.to_expr()` already exposes ordered `ncmul` arguments for an expression
view, but a portable complete noncommutative algebra declaration and reduction
trace still need a dedicated adapter. Tensor parity is not invented when the
core head has no parity declaration. The exact native source is retained for
binder-like calls; the viewer does not infer binding semantics for arbitrary
user heads. ProofGarden search graphs and learned-policy overlays remain an
optional follow-up. Per-action simplifier timings are currently unavailable.
Confirmed integration work is recorded in
[`upstream-graphics-stage8-tasks.md`](upstream-graphics-stage8-tasks.md).
