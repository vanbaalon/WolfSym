# Help, errors and messages

Every function has one reference record: usage forms with their meanings, options with types, defaults and
text, details, conventions, error codes, related functions and examples whose outputs were produced by
running them. The records are written in `docs_external/reference/source/*.py` and compiled by
`tools/build_reference.py` into the [reference pages](reference/index.md) and into `python/wolfsymb/_help.json`,
which ships with the package. Every help view below reads that index, so help works offline and agrees with
the pages.

## Finding and reading help

| Where | Usage card | Full page | Names | Text search |
|---|---|---|---|---|
| Python | `help("integrate")` | `help("integrate", full=True)`, `info("integrate")` | `names("*elliptic*")` | `search("branch cut")` |
| `.ws` scripts | `help(integrate)` | `info(integrate)` | `names("*elliptic*")` | `search("branch cut")` |
| REPL (`wolfsymb repl`) | `?integrate` | `??integrate` | `?*elliptic*` | `?? branch cut` |
| Command line | `wolfsymb help integrate` | `wolfsymb help integrate --full` | `wolfsymb help '*elliptic*'` | `wolfsymb help --search "branch cut"` |
| Mathematica package | `WolfSymbHelp["Integrate"]` | `WolfSymbHelp["Integrate", True]` | `WolfSymbFunctions[]` | |
| MCP server (agents) | `spec` tool | `spec` tool | `search` tool | `search` tool |

```python
from wolfsymb import *

help("ellipticPi")             # forms, main options, one example
print(names("carlsonR*"))      # ['carlsonRC', 'carlsonRD', 'carlsonRF', 'carlsonRG', 'carlsonRJ']
print(search("partial fractions", 2))
e = info("integrate")          # a HelpEntry: .summary, .usage, .options, .examples, .to_json()
print(e.summary)
print(options("integrate")["assume"]["doc"][:60])
print(guide())                 # the guides: name: title
```

- **Names resolve generously.** Lookup is case-insensitive and goes through aliases: Mathematica names
  (`help("Integrate")`), script names (`trigExpand` for `trig_expand`) and siblings documented on one page
  (`besselY` is on the page of `besselJ`). An unknown name lists the nearest names.
- **Search** ranks exact names and aliases first, then matches in summaries, usage, guide sections, details
  and options, with word stems, a few synonyms (`ode`, `logarithm`, `antiderivative`, `taylor`) and typo
  tolerance.
- **`info`** returns a `HelpEntry`; in a notebook (Jupyter, Wolfbook) it renders as the full page in
  Markdown, `to_json()` gives the record. In IPython, `integrate?` shows the docstring, which every export
  has.
- **`guide(name)`** lists a guide's sections with every function and its summary; the guides are the
  reference's [guide pages](reference/index.md#guides).
- **VS Code.** The `.ws` extension (`tools/vscode-ws`) shows the usage card on hover, completes every
  built-in with its summary, shows signature help while typing arguments, and marks parse errors and
  likely typos from `wolfsymb check --json`; see its README.
- **WFolio.** WFolio's help browser shows the same records and search; see the WFolio documentation
  (help browser).

The reference pages themselves are grouped by area: start at the [reference index](reference/index.md).
Everything on the command line is listed in [the `wolfsymb` command](cli.md).

## The error payload

Every WolfSymb error is a `WolfSymbError` subclass with a stable `.code` (`E_*`) and a payload,
`err.to_dict()`:

| Field | Meaning |
|---|---|
| `code` | the stable code, e.g. `E_USAGE`; match on it (or the class), never on the message |
| `class` | the Python class, e.g. `UsageError` |
| `message` | one sentence naming the function and the offending value |
| `where` | `function`, `argument`, and for scripts `file`, `line`, `column`, `statement` |
| `hint` | what to do: the accepted forms, the valid options, the assumption to add |
| `did_you_mean` | the nearest names for a misspelt function or option |
| `doc` | the error page, `docs_external/errors/<code>.md` |
| `data` | machine-readable details (the bad option, the given and accepted arity, a proof, ...) |

```python
import wolfsymb as w

x = w.symbol("x")
try:
    w.integrate(x, x, asume="x > 0")            # a misspelt option
except w.errors.WolfSymbError as err:
    payload = err.to_dict()
print(payload["code"], payload["did_you_mean"])  # E_USAGE ['assume']
print(payload["hint"])                           # integrate accepts: f, x, a, b, backend, digits, assume, special
print(w.explain(payload["code"]))                # meaning, causes, fixes, page
```

- `str(err)` adds the hint and the suggestions to the message. Each class also derives from the closest
  built-in exception (`ZeroDivisionError`, `ValueError`, `TypeError`, ...), so existing `except` clauses keep
  working. The class list is on the [errors](reference/errors.md) reference page.
- Budget errors (`BudgetExceeded` and its subclasses) carry `err.partial`, a valid but incompletely reduced
  result when there is one.
- `NonElementaryError` (`E_NOT_ELEMENTARY`) carries the proof that an antiderivative is not elementary in
  `err.data["proof"]`.
- `OperationAborted` (`E_ABORTED`) is a deliberate stop and derives from `KeyboardInterrupt`; see
  [abort and continuation](abort-and-continue.md).
- Exported functions check their calls: an unknown option or a wrong number of arguments is a `UsageError`
  (`E_USAGE`) whose hint lists the valid options or the usage forms.

All codes with their meaning, causes, fixes and an example that triggers them:
[error and message codes](errors/index.md). `explain(code)` prints the same text; `wolfsymb explain CODE`
and the MCP `explain` tool too.

## Errors in scripts

Script errors (`ScriptError`, a `WolfSymbError`) keep the code of the underlying error (`E_ARITY`, `E_PARSE`,
`E_UNKNOWN_FUNCTION`, ...) and add the file, line, column, the statement and a caret:

```text
error: p.ws:2: cannot parse: b := (a + 2
  expected ')' at offset 11
  in: b := (a + 2
                 ^
```

A name that is not defined but is close to a built-in stays a symbolic function and raises the message
`W_SPELL` once per name (`integrat` → did you mean `integrate`; Mathematica spellings such as `Integrate`
too). `wolfsymb check` finds parse errors and these typos without running the script, and
`wolfsymb run --json` reports every statement with its payload; see [the `wolfsymb` command](cli.md#run).

## Messages (warnings)

Some results come with something you should know without being errors: a Cauchy principal value, a closed
form identified numerically, a value without certified enclosure, a likely typo. These are messages:
`WolfSymbWarning` objects with a stable code (`W_*`), raised through Python's `warnings` module.

```python
import warnings
import wolfsymb as w
from wolfsymb import messages

t = w.symbol("t")
with messages.collect() as seen:                 # collect instead of warning
    w.integrate(w.cos(t)/(t - 1), t, -w.oo, w.oo)
print([m.code for m in seen])                    # ['W_PRINCIPAL']

with messages.quiet("W_PRINCIPAL"):              # silence one code inside a block
    w.integrate(w.cos(t)/(t - 1), t, -w.oo, w.oo)

messages.off("General::spell1")                  # Mathematica tags are aliases: this is W_SPELL
messages.on("W_SPELL")
print(w.explain("W_IDENTIFIED"))
```

- Codes are plain (`W_SPELL`, `W_PRINCIPAL`, `W_IDENTIFIED`, `W_HEURISTIC`, ...); Mathematica tags are
  accepted wherever a code is (`General::spell1`, `Integrate::idiv`, `N::meprec`). The table is in
  [error and message codes](errors/index.md#messages-warnings).
- `messages.off(code)` is global; `messages.quiet(code, ...)` is scoped (all codes without arguments);
  `messages.collect()` gathers them as objects with `.to_dict()` payloads. Python's
  `warnings.filterwarnings` and pytest's `-W` apply as well.
- Scripts print each message once per statement with its code (`warning: a.ws:3: W_SPELL: ...`);
  `run --json` lists them in the statement record; the Mathematica package prints them as `WolfSymb::msg`.

## How results are qualified

Help records state a function's `trust` and conventions, and results say how they were obtained:

- exact results are computed by exact algorithms (L0 normal form, polynomial arithmetic over Q(i));
- definite integrals are checked against certified quadrature, and closed forms found by integer-relation
  search are reported with `W_IDENTIFIED` (a candidate, not a proof);
- numerical values from `evaluate(..., backend="arb")` are certified enclosures (`Ball`); heuristic values
  are marked `W_HEURISTIC`;
- `equivalent` answers `True`, `False` or `Unknown`, never a guess.

The conventions (branch cuts, principal values, the elliptic parameter m = k², the difference between the
L0 normal form and `simplify`) are in [semantics](semantics.md).
