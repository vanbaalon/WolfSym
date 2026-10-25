# WolfSymb for AI agents

Everything an agent needs is generated from the same records as the human reference
(`python/wolfsymb/_help.json`, built by `tools/build_reference.py`).

## Four ways in

- **Digest** (`docs_external/llms.txt`, `wolfsymb digest`): under 40 KB, one line per function
  (`signature — summary`) grouped by guide. Put it in the context; fetch details on demand.
- **Full cards**: `wolfsymb help NAME --json` (one record: usage, options, returns, error codes, examples with
  real outputs); `wolfsymb help '*pattern*'` lists names; Mathematica names work.
- **API index**: `wolfsymb describe-api [--json] [-o api.json]` writes schema `wolfsymb-api/1`: every function with
  a JSON Schema of its parameters (positional ones from the Python signature, documented options with defaults and
  text), surfaces (`python`, `script`), examples, error codes, aliases, status and trust; plus the script builtin
  table, the error registry (with classes), the warning messages and the introspection functions.
- **MCP server**: `wolfsymb mcp` (or `python -m wolfsymb mcp`), JSON-RPC 2.0 over stdio, no extra packages.

## Registering the MCP server

Any MCP client takes a command and arguments, for example in `.mcp.json` or Claude Code's `claude mcp add`:

```json
{"mcpServers": {"wolfsymb": {"command": "/path/to/.venv/bin/wolfsymb", "args": ["mcp"]}}}
```

or `"command": "python", "args": ["-m", "wolfsymb", "mcp"]` (with the environment where wolfsymb is installed).

| Tool | Arguments | Result |
|---|---|---|
| `search` | `query` (words or glob), `limit` | ranked names with summaries and usage forms |
| `spec` | `name` | the full record, parameter JSON Schema, surfaces; unknown name: `isError` with `did_you_mean` |
| `run` | `script`, `seconds` (default 30), `strict` | per-statement records `{line, statement, ok, output, messages, error}`, a summary, captured stdout |
| `check` | `script` or `expression` | script diagnostics (line, column, code, `did_you_mean`), or `describe` of the parsed expression |
| `explain` | `code` (`E_ARITY`, `W_SPELL`, `General::spell1`) | meaning, causes, fixes |

Results carry `content` (text), `structuredContent` (the same data as JSON) and `isError`. `run` executes every
statement even when one fails, enforces the time limit (an exceeded budget is an `E_BUDGET_TIME` record, not a crash),
and does not keep state between calls.

## Errors and recovery

Every error is a payload `{code, class, message, where, hint, did_you_mean, doc, data}` (same in Python
`err.to_dict()`, `wolfsymb run --json`, `wolfsymb help NAME --json` failures and the MCP tools).
The recovery pattern:

1. Read `did_you_mean`: a misspelt function (`integrat`) lists `integrate`; retry with it.
2. Read `hint`: the accepted forms, the valid options, or the assumption to add.
3. Call `explain(code)` for the causes and fixes, and `spec(name)` for the contract of the function involved.
4. Use `check` to validate the corrected script before running it.

Inspect big values with `describe`, `stats`, `poly_info` and `domain_info` instead of printing them.
