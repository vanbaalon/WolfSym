# The `wolfsymb` command

Installing the package (`uv pip install -e .`) puts a `wolfsymb` command on the path; `python -m wolfsymb`
is the same program. It runs `.ws` scripts and gives access to help, the converter, the Mathematica
session and the agent interface. Exit codes: 0 success, 1 a failed check, statement or lookup, 2 a usage
error or an error that stopped a script.

| Command | What it does |
|---|---|
| [`wolfsymb run FILE.ws ...`](#run) | runs scripts (also `wolfsymb FILE.ws`) |
| [`wolfsymb check FILE.ws ...`](#check) | parse errors and likely typos, without running |
| [`wolfsymb repl`](#repl) | an interactive session with `?name` help |
| [`wolfsymb help NAME`](#help-and-explain) | usage cards, full pages, name and text search |
| [`wolfsymb explain CODE`](#help-and-explain) | what an error or message code means |
| [`wolfsymb convert FILE.m`](#convert) | Mathematica code or a `.nb` notebook to a `.ws` script |
| [`wolfsymb mathematica-server`](#mathematica-server) | the session behind the Mathematica package |
| [`wolfsymb session list`, `wolfsymb session PID OP`](#session) | the side channel of running sessions: where, pause, inspect, evaluate beside a call |
| [`wolfsymb job ...`](#job) | long computations as detached jobs: submit, status, events, peek, pause, resume, cancel, extend, result, estimate, handoff |
| [`wolfsymb monitor`](#session) | a short overview of running sessions; status file and profile switches |
| [`wolfsymb describe-api`, `digest`, `mcp`](#agent-interface) | the API index, the compact digest, the MCP server |

## run

```sh
wolfsymb run derivation.ws                 # or: wolfsymb derivation.ws, python -m wolfsymb derivation.ws
wolfsymb run --keep-going --trace a.ws b.ws
wolfsymb run --json derivation.ws > records.jsonl
```

| Flag | Effect |
|---|---|
| `--keep-going` | continue past failing statements (each failure is reported; the run fails at the end) |
| `--trace` | print the time of every statement |
| `--json` | one JSON record per statement, then a summary line (below); failing statements do not stop the run |
| `--md` | write `FILE.md` next to the script: a document with typeset results |
| `--figures` | publish the figures the script creates into `FILE-figures/` (portable HTML/SVG) |
| `--names` | print the table of names and clashes after the run |
| `--strict` | name clashes are errors; definitions must declare `@ uses(...)` or `@ isolated` (or start the file with `# strict`) |
| `--help` | the script language summary and the list of built-in functions |

Several files run in separate processes (definitions are per process). Each `check(...)` statement is
counted; the last line is a summary such as `== a.ws: 3 checks passed, 1 warnings (0.4 s)`.

With `--json` every statement gives `{"line", "statement", "ok", "output", "messages", "error"}`; `error` is
the [error payload](help-and-errors.md#the-error-payload) and `messages` the warnings raised by that
statement. The last line is `{"summary": {"file", "statements", "checks_passed", "checks_failed", "errors",
"messages", "seconds"}}`. Exit code 1 when a check or a statement failed.

```text
{"line": 2, "statement": "g := ellipticPi(1, 2, 3, 4)", "ok": false, "output": "", "error": {"code": "E_ARITY", "class": "ScriptError", "message": "ArityError: 'ellipticPi' takes 2 argument(s), got 4", "where": {"file": "e.ws", "line": 2, "statement": "g := ellipticPi(1, 2, 3, 4)"}, "hint": null, "did_you_mean": [], "doc": "docs_external/errors/E_ARITY.md", "data": {}}}
{"summary": {"file": "e.ws", "statements": 4, "checks_passed": 0, "checks_failed": 0, "errors": 1, "messages": 1, "seconds": 0.005}}
```

Plain runs print errors with the file, line, statement and a caret under the column:

```text
error: p.ws:2: cannot parse: b := (a + 2
  expected ')' at offset 11
  in: b := (a + 2
                 ^
```

The script language itself is described in the [scripts guide](reference/guide-scripts.md) and the
[language reference](reference/guide-script-language.md).

## check

```sh
wolfsymb check derivation.ws
wolfsymb check --json derivation.ws        # one JSON diagnostic per line
cat draft.ws | wolfsymb check -            # the script on stdin (editors check unsaved buffers so)
```

Static checks without evaluation: parse errors (`E_PARSE`, with line and column) and names that are
probably typos of built-ins (`W_SPELL`, with `did_you_mean`). Text output is
`file:line:column: severity CODE: message`; JSON records add `end_column`, `hint` and `did_you_mean`.
Exit code 1 when there is an error (warnings alone give 0). The VS Code extension uses `check --json` for its diagnostics.

## repl

```sh
wolfsymb repl [--strict]
```

Statements are read as in a `.ws` file (a statement continues while brackets are open or the line ends
with an operator or a comma); results are printed and an error is reported without ending the session.
Names persist; history is kept in `~/.wolfsymb_history` and Tab completes built-in and session names.

| Line | Shows |
|---|---|
| `?integrate` | the usage card |
| `??integrate` | the full page |
| `?*elliptic*` | the matching names with summaries |
| `?? branch cut` | full-text search |
| `:names`, `:help`, `:quit` | the names table, the REPL help, leave (also end of input) |

`?` starts a help line only at the beginning of a line; inside expressions `?x` is FacetIR pattern syntax.

## help and explain

```sh
wolfsymb help integrate                    # usage card
wolfsymb help integrate --full             # everything: details, options, conventions, errors, examples
wolfsymb help Integrate --json             # the record as JSON (Mathematica names resolve)
wolfsymb help '*elliptic*'                 # matching names (--json for a list of {name, summary})
wolfsymb help --search "branch cut"        # ranked full-text search (--json available)
wolfsymb explain E_NOT_ELEMENTARY          # meaning, causes, fixes; W_* codes and tags like General::spell1 too
wolfsymb explain E_ARITY --json
```

An unknown name prints the nearest names and exits with 1. `wolfsymb help` without a name prints the script
language summary and the list of built-ins (as `wolfsymb run --help`). The same views exist in Python, scripts and the REPL: see
[help and errors](help-and-errors.md).

## convert

```sh
wolfsymb convert notes.m > notes.ws
wolfsymb convert --isolate notebook.nb > notebook.ws
```

Translates Mathematica code (`.m`, `.wl`, or the input cells of a `.nb` notebook, read without Mathematica)
to a `.ws` script and writes it to standard output. Statements that cannot be translated are kept as
`# not converted (reason): ...` comments. With `--isolate` the converted definitions declare what they read
(`@ uses(...)` or `@ isolated`), as `run --strict` requires. The name table is in [WolfSymb in Mathematica](mathematica.md#translation-table).

## zeta-tables

The MZV reduction tables, one file per weight in `~/.cache/wolfsymb` (`$WOLFSYMB_CACHE_DIR`), built once per
machine and loaded lazily (memory-mapped, parsed per word):

```
wolfsymb zeta-tables status              # cached weights, files, sizes, the cap, the build policy
wolfsymb zeta-tables build 19            # build up to weight 19; progress lines, every hardware thread
wolfsymb zeta-tables manifest [FILE]     # SHA-256 manifest of the cached tables
wolfsymb zeta-tables verify FILE         # check tables copied from another machine
```

Sizes grow about 2.8× per weight: weight 18 is 100 MB of text, 19 about 280 MB, 20 about 780 MB (about 5×
smaller with zstd), so weights 19 and 20 are an optional add-on. See [η functions and MZVs](eta-conventions.md).

## mathematica-server

```sh
wolfsymb mathematica-server
```

The JSON-lines session used by `mathematica/WolfSymb.wl`: one request per line on standard input, one reply
per line. The protocol is described in [WolfSymb in Mathematica](mathematica.md#the-session).

## job

```sh
wolfsymb job submit long.ws --seconds 3600 --memory 8GB --on-budget pause --key run-40   # prints job:N
wolfsymb job estimate long.ws                         # time ranges per statement (calibrated / rough / unknown)
wolfsymb job status job:3                             # state, statement k of n, budget used, alerts
wolfsymb job events job:3 --since 10 --mode stream    # JSON events (milestones by default)
wolfsymb job peek job:3                               # values so far with handles, kernel progress
wolfsymb job pause job:3 ; wolfsymb job resume job:3  # resume also restarts a crashed job from its checkpoint
wolfsymb job extend job:3 --seconds 1800
wolfsymb job cancel job:3
wolfsymb job wait job:3 --seconds 600 ; wolfsymb job result job:3
wolfsymb job handoff job:3 --format ws                # the job as a replayable script with its results
wolfsymb job list
```

A job runs in a detached worker process (`wolfsymb job-worker DIR`, started by `submit` and `resume`), so it
continues after the shell exits. Output is JSON; see [jobs](agents.md#jobs-long-computations-that-outlive-the-connection)
for the states, the budget rules and the alerts.

## session

```sh
wolfsymb session list                                 # running sessions: busy or idle, where, memory
wolfsymb session PID where                            # statement, user functions, operations, C++ call
wolfsymb session PID pause                            # at the next statement, function call or evaluation step
wolfsymb session PID resume
wolfsymb session PID cancel                           # the session keeps its definitions and memo values
wolfsymb session PID profile on                       # sample from now on, also the running call
wolfsymb session PID monitor --interval 2             # rewrite <control dir>/PID.status.json
wolfsymb session PID definitions
wolfsymb session PID memo rho                         # arguments already computed, with sizes
wolfsymb session PID describe 'QmackRules[26]'        # kind, terms, leaf count, bytes, symbols, preview
wolfsymb session PID terms 'QmackRules[26]' --offset 0 --limit 5
wolfsymb session PID value 'rho[26, 1, 6, tsubL[26]]' --max-chars 2000
wolfsymb session PID compare 'a' 'b'                  # terms only in a, only in b, a - b == 0?
wolfsymb session PID eval 'Length[QmackRules[26]]'    # Mathematica input beside the running call
wolfsymb session PID checkpoint state.pkl             # save now; WolfSymbRestore reads it
wolfsymb session PID tool spec name=Integrate         # the agent tools: search, spec, check, explain, run
wolfsymb session PID ops                              # all operations; --json prints raw answers
```

Every `wolfsymb mathematica-server` registers in a private control directory (`WOLFSYMB_CONTROL_DIR`, default
`<tmp>/wolfsymb-<uid>`) and listens on a Unix socket `PID.sock` there; a session that has no socket (an older
server, or a directory path longer than the 100-byte socket limit) is reached through command files instead.
These operations work while the session's own client, a Mathematica kernel, is blocked in a long call, and they
are the MCP tool `session` and `WolfSymbSession[op, <|...|>]` in Mathematica. Evaluations on the side channel see
the session's definitions and values; they are meant for reading (they may add memo values, they never pause).
`pause` checks a flag at each statement, user-function call and evaluation step (measured cost about 0.5%); a
single long kernel operation finishes before the pause takes effect. `wolfsymb monitor` is the older short form
(`--profile on|off`, `--status-file`, `--cancel`, `--watch SECONDS`).

## Agent interface

```sh
wolfsymb describe-api -o api.json          # schema wolfsymb-api/1 (JSON on stdout without -o)
wolfsymb digest -o llms.txt                # the compact digest, under 40 KB
wolfsymb mcp                               # MCP server over stdio (JSON-RPC 2.0)
```

See [WolfSymb for AI agents](agents.md).
