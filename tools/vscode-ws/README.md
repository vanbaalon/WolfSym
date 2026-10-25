# WolfSymb scripts for VS Code

Editor support for `.ws` scripts: syntax highlighting plus, from the help plan phase H4:

- **Hover** on a builtin or special form: usage forms with meanings, summary, first example, link to the reference page.
- **Completion** of all builtins (detail = summary, documentation = the same card); inserts `name($1)`.
- **Signature help** (triggered by `(` and `,`): the usage forms of the innermost call around the cursor, with the active argument.
- **Diagnostics** from `python -m wolfsymb check --json` on open, save and (debounced, 600 ms) while typing: parse errors and
  `W_SPELL` typo warnings with "did you mean". Codes link to `docs_external/errors/<code>.md` when the workspace has it.
- **WolfSymb: Run script** (`wolfsymb.run`): saves the file, runs `python -m wolfsymb run --json`, prints every statement to the
  "WolfSymb" output channel and marks failed statements at the reported line and column.

## Settings

| Setting | Default | Meaning |
|---|---|---|
| `wolfsymb.pythonPath` | `python3` | Python with the `wolfsymb` package. While this is the default, `<workspace>/.venv/bin/python` is used when it exists. |
| `wolfsymb.checkOnType` | `true` | Check while typing; when off, only on open and save. |

## Files

- `extension.js` is the extension (CommonJS, no build step, no dependencies); `lib.js` holds the logic without the editor API.
- `data/builtins.json`, `syntaxes/`, `package.json` and `language-configuration.json` are generated:
  `python tools/make_vscode_grammar.py` (also run by `just docs`). Do not edit them by hand.
- Tests: `node --test tools/vscode-ws/test/lib.test.js`, and `pytest tests/unit/test_vscode_extension.py`.

## Install locally

Open the repository folder in VS Code (so the `.venv` and `docs_external` are found), then either

```sh
ln -s "$PWD/tools/vscode-ws" ~/.vscode/extensions/wolfsymb-ws     # or copy the folder; reload the window
```

or, when `vsce` is available, `cd tools/vscode-ws && npx vsce package` and `code --install-extension wolfsymb-ws-0.1.0.vsix`.
