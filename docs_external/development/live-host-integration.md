# Live host integration: remaining adapters

27 October 2026. N2's bidirectional host is the explicit standard-library
loopback bridge in `wolfsymb.live.host`. It reuses the N1 renderer and has real
browser/worker tests. This is a transport adapter, not a new plotting framework
or a claim of native notebook support.

## Distribution boundary and private adapter lab

The user explicitly requires that Wolfbook **not be released bundled with
WolfSymb** while the latter needs more testing. Keep engine/runtime releases
independent. No automatic install, extension-pack dependency or runtime bundle
should be added to Wolfbook for this work.

A standalone [development-only companion adapter](../../tools/live-run-adapter-lab/README.md)
now attaches to an explicit local N2 run and opens a panel beside a `.wb` editor.
Its package can move unchanged to a private repository. It has no Wolfbook
extension dependency, Python/native engine, backend launcher or remotely loaded
renderer code. It uses the versioned snapshot/command contract through a local
capability retained only by the extension host. Packaging and publishing scripts
are deliberately blocked; no VSIX was built or installed.

Eleven Node tests pass, plus a Chromium test against an actual N2 backend for
attach, pause, an atomic edit, resume and stop. The VS Code message API is
simulated in that original browser harness. The N3a failure suite additionally
checks malformed/truncated/oversized replies, freezing on disconnect and command
abort during disposal. A separate native suite now passes
in VS Code 1.142.0 on macOS ARM64, using real webviews and N2 workers in a private
profile ([receipt](../../tools/live-run-adapter-lab/test/native-receipt.json)).
It checks shared panels, run isolation and disposal, and verifies worker/host/editor
cleanup. **Released Wolfbook compatibility is still unvalidated**: no Wolfbook
extension or Wolfram kernel was loaded by the native suite. The broader matrix
remains in the [release gates](../../tools/live-run-adapter-lab/RELEASE-GATES.md), alongside soak,
crash/reconnect, accessibility and numerical-runtime qualification. This panel
is not an inline `.wb` cell adapter and does not change any notebook or kernel.
A future inline integration should use a small generic host interface without
importing or shipping WolfSymb itself. Release still requires explicit approval.

## Wolfbook extension work

The installed Wolfbook 2.10.1 `WBPrint` path provides replacement output only.
Do not route controls through a Wolfram evaluation queued behind a busy watcher.
A native implementation needs an extension-owned renderer messaging bridge:

1. Register a live-run output renderer and keep its view identity stable.
2. Resolve a run capability in the extension, not from arbitrary cell text.
3. Forward bounded commands independently of notebook kernel evaluation. Preserve
   run ID, command ID, expected revision and accepted/applied acknowledgements.
4. Feed full snapshots or explicitly revisioned patches to the renderer. Reopen
   saved notebooks as frozen views, requiring an explicit reconnect action.
5. Forward view attachment, heartbeat, disposal and rerun events. A removed last
   view must cancel after the declared grace, while another view preserves the run.
6. Test controls with a busy worker and busy Wolfram cell, reruns, disconnection,
   two views, crashes and rejected/stale commands. Do not restart the shared kernel.

The [VS Code notebook API](https://code.visualstudio.com/api/extension-guides/notebook)
is the primary reference for renderer-to-extension messaging. Standard notebook
HTML or a custom MIME object alone does not establish that channel. No installed
Wolfbook extension file was modified for N2.

## Optional Jupyter adapter

An [anywidget AFM](https://anywidget.dev/en/afm/) adapter could bind the same model
and renderer to view lifecycle and comm messages. Current AFM documentation includes
cleanup/abort signaling for view lifetime. Check the actual host version before
using newer facilities. The [ipywidgets async guide](https://ipywidgets.readthedocs.io/en/8.1.2/examples/Widget%20Asynchronous.html)
explains why ordinary busy kernel evaluation blocks widget messages. Keep compute
in the owned worker, with parent-side dispatch available; do not assume `async`
alone makes arbitrary native computation interruptible.

Neither anywidget nor a Jupyter kernel is a dependency of N2. These are open host
integration tasks, not completed acceptance tests. The browser bridge intentionally
sets `frame-ancestors 'none'`; embedding it into notebook output is not a substitute
for the native capability/lifecycle adapter.
