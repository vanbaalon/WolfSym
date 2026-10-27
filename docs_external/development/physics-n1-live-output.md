# N1: bounded live output

27 October 2026. Implemented on the `e45d835` planning baseline, then integrated
with concurrent committed work. [User guide](../live-calculations.md),
[API reference](../reference/live.canvas.md),
[credits](numerical-methods-credits.md#n1-live-output-implementation-27-october-2026).

This packet delivers output from a running ordinary function. It does not deliver
N2 controls, `LiveRun`, worker ownership or N3 steppable numerical jobs. The
Python producer and Wolfbook watcher are explicitly started by their caller.

## Implementation and host evidence

`python/wolfsymb/live/` contains the canvas, owned snapshots, bounded batches,
null/text/atomic-file sinks, browser mount/update/dispose adapter and read-only
`WolfLiveWatch` bridge. The `.ws` facade and generated help/editor entries expose
nine camel-case functions. Construction starts no process, thread or kernel.

The host experiment used an existing Wolfbook 2.10.1 kernel and one finite Python
producer running the authored velocity-Verlet oscillator with a visual delay.
The [raw host receipt](../../tests/benchmarks/results/physics-n1-host.json) records:

- Operation `98cebe2a-e702-4692-b86c-72879e50d567`, cell `W1sZmlsZQ`.
- While the cell was **running**: `sequence=346 status=running` in `WBPrint`.
- At completion: `sequence=404 status=completed`, six retained slots, no messages.
- Same cell/output mechanism throughout. Installed extension source confirms
  `WBPrint` replaces the per-cell output block (`replaceOutputItems`). This is
  stronger than checking only the final cell output, but not a two-way control test.

The temporary notebook and generated images remain in the isolated checkout;
the receipt records its source and provenance. The guide provides portable
reproduction commands instead of committing a notebook with local absolute paths.
Wolfbook clears `WBPrint` on the next cell. JSON and HTML exports retain the result.
The bridge renders sampled curves, not arbitrary WolfViz Figure specs; those are
retained for HTML. An earlier probe invalidated its cell ID after an edit and
was rerun with the current ID; it is not counted as successful evidence.

## Correctness and resources

Thirty focused tests passed: 13 live-output tests plus existing script and VS Code
extension tests. They cover owned data, rejected updates leaving state unchanged,
finite/machine coordinate checks, MP provenance, Unicode byte accounting,
coalescing, time gating, terminal delivery and retry after sink failure, updates
arriving during sink I/O, independent run IDs, concurrent bounded appends,
exception status, atomic files, script execution and unchanged function results.

The browser check uses real WolfViz and Chromium. It verifies stable progress/SVG
nodes, stale-frame and cross-run rejection, slot-kind stability, literal rendering
of markup, subnormal coordinates, figure replacement, no remount for an unchanged
figure, preserved leaf camera ranges and idempotent disposal. It exposed and fixed
a replacement bug: an element with an existing shadow root cannot be reused as a
new WolfViz mount. A fresh child mount fixes this while retaining the outer slot.
The final renderer was visually inspected.

[Browser receipt](../../tests/benchmarks/results/physics-n1-browser.json): 100 frames
with 1,000 retained curve points took approximately 0.2 ms median and 0.4 ms p95
for synchronous `update()` calls. These are **DOM-update timings**, not end-to-end
paint, filesystem, kernel or numerical execution latency. Figure settling is
checked separately; figure replacement cost is not included in this curve timing.

[Producer receipt](../../tests/benchmarks/results/physics-n1-output.json): macOS
ARM64, Python 3.14.6, five sequential timing repeats (three for the batch test).
The oscillator arithmetic and final values are identical with and without output.

| Case | Median | Interpretation |
|---|---:|---|
| 200,000-step oscillator, reporting disabled | 11.39 ms | Same reporting-boundary branch |
| 20 unconditional reports, null sink | 11.50 ms | About 0.10 ms extra in this run |
| 200 boundaries, `ready`-gated reports | 11.14 ms | Within short-run timing noise; no speedup claim |
| 200 unconditional reports, null sink | 25.26 ms | About 122% overhead: too frequent for this cheap loop |
| 20 reports, atomic file sink | 11.93 ms | About 0.53 ms extra; 10 Hz delivery limit, forced final snapshot |
| 100,000 display points in 100-point batches | 0.263 s | Serializes a bounded 1,000-point window per batch |

Earlier local repetitions put 20-report overhead at roughly 5–12%; these very
short loops are noisy. This does not establish a universal 5% observer guarantee.
Use `ready` **before preparing** diagnostics, batch curve points and choose a
reporting boundary appropriate to the numerical cost. `flush` alone limits I/O,
not the cost of constructing state. A null sink still retains snapshots; passing
no canvas is the genuinely disabled path. No Mathematica numerical speed claim
is attached to this output-only packet.

After 400,000 then 500,000 cumulative points in the memory
probe, the window remains 1,000 points. Traced current allocations after each
of the two measured 100,000-point blocks are both 128,332 bytes; traced peak is
270,156 bytes. Serialized retained-state accounting is 10,595 bytes, with full
process peak RSS about 91 MiB. This is evidence of bounded retained display state,
not a guarantee bounding caller allocations or arbitrary renderer RSS. No producer
or browser process from the check is left running; the shared existing kernel is
not stopped or restarted.

## Validation limits and reproduction

The new reference page has zero failing examples. The broader script-help check
still reports seven missing examples already present in the baseline:
`dsolveLinear`, `findInstance`, `findMaximum`, `linearSystemSeries`,
`linearSystemValue`, `multistartMinimum`, `stieltjesGamma`. Rechecking the
`e45d835` help index with the original script names produces the identical list.
The reference builder also reports the existing unresolved `integrate_numeric`
related link. New N1 aliases each have executed script examples.

From a checkout with the tested Python extension and existing graphics test tools:

```sh
python -m pytest -q tests/unit/test_live_output.py tests/unit/test_script.py tests/unit/test_vscode_extension.py
python tools/build_reference.py --check live.canvas
python tests/benchmarks/physics_n1_output.py
python examples/live_calculation.py --snapshot /tmp/physics-n1-live.json --html /tmp/physics-n1-live.html
NODE_PATH="$PWD/graphics/node_modules" node tests/benchmarks/physics_n1_browser.cjs /tmp/physics-n1-live.json /tmp/physics-n1-browser.png
```

The tests do not install packages or start Wolfram kernels. Host reproduction is
separate and uses the guide's watcher in an existing kernel. Numerical code in
downloaded notebooks is never evaluated.

The next packet is N2: explicit worker ownership, command delivery during busy
computation, revisioned controls and acknowledgements, and shutdown/reconnect
behavior. The file watcher proves only the read-only N1 output path. Nested
panels, persistent callbacks and arbitrary in-process stack pause/resume remain
unsupported.
