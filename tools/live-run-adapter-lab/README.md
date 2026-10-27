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
native VS Code/Wolfbook integration test.** The initial Chromium receipt is historical at
`test/browser-receipt.json`. A separate **actual native host** suite now passes
on VS Code 1.142.0 / macOS ARM64 (`test/native-receipt.json`). Released Wolfbook
compatibility, other platforms and the broader lifecycle/soak matrix remain open.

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

## Actual Extension Development Host tests

The native runner uses an already installed Code executable and a separately
prepared Python environment containing the N2 runtime. It downloads and installs
nothing. It creates private temporary user-data, extensions and workspace
folders outside the repository; the normal VS Code profile is untouched.

```sh
node test/run-native.cjs \
  "/Applications/Visual Studio Code.app/Contents/MacOS/Code" \
  /absolute/path/to/test-python \
  /absolute/path/to/receipt-directory
```

The Python executable must import the tested N2 runtime. A wrapper setting its
`PYTHONPATH` is supported. The explicit fixture starts two bounded workers, and
the runner owns their parent and the separate editor process. Deadlines and
cleanup cover both normal completion and a failed editor launch. Private logs
are retained in the printed temporary directory on failure; do not publish its
capability files or reuse its profile.

The suite loads the real extension through `--extensionTestsPath` and uses the
real VS Code webview resource/CSP/message path. A test-owned nonce script clicks
the production DOM controls; there is no test command or eval hook in the panel.
It checks pause/edit/resume, stable control DOM, two views of one run, isolation
between two runs, immediate open/dispose cycles and repeated `closeAll`.
Wolfbook is deliberately absent from this first native test, so this is **not**
yet evidence for busy Wolfram cells or inline notebook integration.

Activation exposes a private development API, `attachLocalRun(url)`, `closeAll()`
and `activeCount`, for explicit capability-based testing/future integration.
It is not a stable or released API. The user command still prompts for the URL;
it accepts no capability through notebook text or command arguments.

Lifecycle fixes from this packet: the extension keeps one cleanup subscription
rather than retaining every disposed panel; repeat close calls await the same
in-flight detach attempt. Unit tests exercise 30 disposal cycles, trust/capacity
checks and rejection after deactivation. These are regression tests, not a
long-duration memory qualification. Packaging/publishing remain blocked.


Additional N3a failure checks: run
`node --test tools/live-run-adapter-lab/test/*.test.cjs` from the repository root.
The 11 tests cover malformed, oversized and truncated transport replies, retaining
a frozen last snapshot after failure, and aborting a command during disposal.
These are Node transport tests; they do not extend the native receipt to Wolfbook
compatibility or complete the long-duration lifecycle/release matrix.
