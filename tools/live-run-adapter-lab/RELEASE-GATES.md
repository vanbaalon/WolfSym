# Release gates — not approved for distribution

The user explicitly requested isolation while WolfSymb receives more testing.
Keep this package development-only and outside the Wolfbook release path.
Completing this list does not automatically authorize publication.

- [x] Standalone package, no Wolfbook dependency/patch or bundled Python/native engine.
- [x] Explicit connection; no engine installation/startup or automatic reconnect.
- [x] Capability remains extension-side; no remote code loading or webview networking.
- [x] Unit/transport tests and real-backend Chromium protocol/UI smoke.
- [x] Packaging/publishing guards enabled; no VSIX produced or installed.
- [x] Actual Extension Development Host smoke in a separate profile: VS Code 1.142.0,
      macOS ARM64, real N2 workers and webview controls. See test/native-receipt.json.
- [ ] Released Wolfbook compatibility: open/busy/idle notebook, editor close/rerun,
      window reload, renderer crash and extension deactivation.
- [ ] Decide/test explicit panel-to-cell ownership before adding inline cells.
- [ ] Full multi-view lifecycle matrix (native two-run/peer-close/basic disposal
      cases pass); remaining hidden/suspended views,
      lost heartbeat, reconnect races, commands during shutdown and resource caps.
- [ ] Full failure matrix (Node malformed/oversized/truncated/frozen-view and
      command-abort checks pass); repeated IDs, protocol/version
      incompatibility, rejected edits, backend crash and rollback to a frozen view.
- [ ] Long-duration memory/worker-count soak and idle CPU/polling measurements.
- [ ] Keyboard/screen-reader/high-contrast/zoom tests in actual VS Code themes.
- [ ] Local platform support matrix and explicit remote-workspace behavior.
- [ ] Independent WolfSymb numerical correctness/performance release qualification.
- [ ] Review capability handling, dependencies, license/credits and packaging contents.
- [ ] Explicit approval of a separate adapter release and its versioned protocol.

Future Wolfbook integration should expose a small generic live-view interface,
not import WolfSymb or ship its engine. The private companion remains useful for
protocol and UI testing before that interface is stable.
