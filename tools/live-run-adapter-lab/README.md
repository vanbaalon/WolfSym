# Live Run Adapter Lab — private development prototype

A standalone VS Code companion extension for testing live calculations beside a
Wolfbook notebook. **It is not part of Wolfbook, and it is not ready for release.**

The package is self-contained: copy this directory to a separate private repository
if desired. It has no extension dependencies, extension pack, npm runtime packages,
Python engine, native libraries, Wolfbook source or WolfSymb renderer bundle. Its
only connection to a backend is the explicitly supplied live-run protocol URL.
Nothing here starts Python, runs Wolfram code, edits notebook cells or installs
another extension. Existing Wolfbook installations and release pipelines are unchanged.

## Boundaries

```text
Wolfbook (.wb editor, unchanged)   Private companion panel
                                            |
                                  VS Code message channel
                                            |
                                 extension-side transport
                                            |
                                explicit loopback capability
                                            |
                              separately installed/tested runtime
```

The first adapter understands the `wolfsymb.live-run/1` snapshot/command contract
implemented by N2. This is protocol coupling, not a bundled engine or a dependency
on Wolfbook internals. Another backend must implement that contract or negotiate
a future adapter version. Unsupported schema versions fail closed.

The panel supports progress, text, metrics, sampled curves, sliders, numeric fields,
selectors and buttons. **Apply edits** sends related changes atomically. Pause,
resume and stop target the attached run. Full portable figures stay in the runtime's
HTML export; tables currently have a plain JSON view. This is a companion panel,
not an inline `.wb` cell renderer.

The extension keeps the capability URL in memory. It is not included in webview
HTML, logs, notebook files, settings or restoration state. The webview has no
network access and cannot submit new endpoints or source code. Closing a panel
detaches that view; the runtime decides whether its last-view grace then stops
computation. Four panels maximum, one outstanding command per connection, one
polling loop and bounded request/response sizes. No automatic reconnect or backend
startup occurs when a window is reopened.

## Isolated development host

Open **this directory** as a VS Code workspace. Use an Extension Development Host
with separate user and extension directories, for example on macOS:

```sh
code --new-window \
  --user-data-dir "$HOME/Library/Caches/LiveRunAdapterLab/profile" \
  --extensions-dir "$HOME/Library/Caches/LiveRunAdapterLab/extensions" \
  --extensionDevelopmentPath "$PWD" \
  "$PWD"
```

This command is a manual development launch, not an install/publish command. The
normal VS Code profile and installed Wolfbook are unaffected. If testing alongside
Wolfbook, install the existing released Wolfbook separately **in this isolated
profile**. Do not add this adapter to Wolfbook's manifest, extension pack, build,
auto-installer or Marketplace release.

Start the runtime separately with the tested Python environment, for example:

```sh
python examples/live_widget.py
```

In the development host, invoke **Live Run Lab: Attach to Local Run** and paste the
printed URL. The password-style prompt avoids displaying the capability. Local
trusted desktop workspaces are the current scope; remote/SSH/WSL and browser VS
Code have not been validated. Panel closure is independent of `.wb` cell reruns;
automatic cell-lifetime coupling remains future host integration work.

## Tests and release boundary

```sh
npm test
# Optional: with an explicitly started finite N2 fixture and existing Playwright:
NODE_PATH=/path/to/existing/graphics/node_modules \
  node test/browser.cjs /tmp/live-adapter-url
```

Node tests cover endpoint restrictions, schema/run identity, no redirects,
capability-safe errors, command bounds and forwarding, single polling ownership,
stale frames, command concurrency, disposal and extension lifecycle wiring using
a fake VS Code API. The Chromium harness exercises actual N2 HTTP commands and
UI interactions with a simulated VS Code message channel. **Neither test is a
native VS Code/Wolfbook integration test.** The initial receipt is in
`test/browser-receipt.json`; the native host remains an open gate.

`private: true` prevents npm publication. `vscode:prepublish`, `package` and
`publish` scripts deliberately fail. No VSIX is built or installed by the tests.
These guards are not a substitute for review: do not bypass them. See
[RELEASE-GATES.md](RELEASE-GATES.md). A future release, if wanted, must be separately
approved and independently versioned; it must not silently bundle the runtime or
change Wolfbook's release policy.

Original adapter implementation; no external source copied. Microsoft's
[Webview API](https://code.visualstudio.com/api/extension-guides/webview) informs
message passing, CSP and disposal; its
[extension-testing documentation](https://code.visualstudio.com/api/working-with-extensions/testing-extension)
defines the distinction between unit tests and Extension Development Host tests.
The N2 transport/worker supplies the backend; it is a separately tested component.
