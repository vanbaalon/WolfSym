"""Writes the table of W-functions (WIntegrate, WSimplify, ...) into mathematica/WolfSymb.wl.

    .venv/bin/python tools/make_mathematica_package.py [--check]

The table is wolfsymb.mathematica_bridge.wfunctions(): Mathematica heads that the Mathematica-to-.ws
converter maps to a WolfSymb built-in. The package defines W<name> for those that exist in System`.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "mathematica" / "WolfSymb.wl"
BEGIN = "(* BEGIN GENERATED W-FUNCTIONS (tools/make_mathematica_package.py) *)"
END = "(* END GENERATED W-FUNCTIONS *)"


def table() -> str:
    sys.path.insert(0, str(ROOT / "python"))
    from wolfsymb.mathematica_bridge import wfunctions
    rows = [f'{{"{m}", "{w}"}}' for m, w in wfunctions()]
    lines, line = [], "$wfunctions = {"
    for i, r in enumerate(rows):
        piece = r + (", " if i < len(rows) - 1 else "};")
        if len(line) + len(piece) > 110:
            lines.append(line.rstrip())
            line = "  "
        line += piece
    lines.append(line)
    return "\n".join(lines)


def render(text: str) -> str:
    pattern = re.compile(re.escape(BEGIN) + r".*?" + re.escape(END), re.S)
    return pattern.sub(lambda _: f"{BEGIN}\n{table()}\n{END}", text)


TABLE = ROOT / "docs_external" / "mathematica.md"

# Rows whose conversion is not a plain renaming: (script column, summary).
SPECIAL_ROWS = {
    "DSolve": ("dsolve / dsolveLinear", "scalar equations retain dsolve; selected homogeneous first-order rational function-list systems return a certified solution/basis object, not replacement rules."),
    "ArcCot": ("atan", "the inverse cotangent, converted to `atan(1/x)`."),
    "ArcTan": ("atan, atan2", "`ArcTan[z]` is `atan(z)`; `ArcTan[x, y]` is `atan2(y, x)`, the angle of the point (x, y)."),
    "ListLinePlot": ("listPlot", "the points, drawn by `listPlot`."),
    "Limit": ("lim", "the limit of f as x approaches a, by `lim[x -> a](f)`."),
    "D": ("diff", "the derivative, by `diff[x](f)`; `D[f, {x, n}]` is the n-th derivative."),
    "Print": ("show", "prints its arguments (the same as `print`)."),
}


def _summary(record: dict, script: str) -> str:
    """The meaning of `script` on its reference page: the usage line that names it (pages document siblings
    together, e.g. sec, csc and cot), else the page's summary; one sentence."""
    usage = record.get("usage") or []
    pick = None
    for call, desc in usage:
        if re.search(r"(^|[\s,.(])" + re.escape(script) + r"\s*[(\[]", call):
            pick = desc
            break
    if pick is None:                           # ceiling is documented as ceil
        for call, desc in usage:
            head = re.match(r"\s*([A-Za-z0-9]+)", call)
            if head and len(head.group(1)) >= 4 and script.startswith(head.group(1)) and head.group(1) != script:
                pick = desc
                break
    if pick and re.match(r"(their|its)\b", pick) and usage and usage[0][1] != pick:    # "airyAiPrime: their derivatives"
        pick = usage[0][1].rstrip(".") + ": " + pick
    text = pick or record.get("summary") or (usage[0][1] if usage else "")
    text = re.split(r"(?<=[a-z0-9)`])\.\s+(?=[A-Z`])", text.strip())[0]
    return text.rstrip(".") + "." if text else ""


def translation_page() -> str:
    """docs_external/mathematica.md: the package and the Mathematica <-> WolfSymb name table."""
    from wolfsymb.mathematica_bridge import wfunctions
    from wolfsymb.reference import help_record
    import wolfsymb
    rows = []
    for m, w in wfunctions():
        r = help_record(w) or help_record(m) or {}
        snake = re.sub(r"(?<!^)(?=[A-Z])", "_", w).lower()
        py = next((n for n in (w, snake) if n in wolfsymb.__all__), "")
        script, summary = SPECIAL_ROWS.get(m, (w, _summary(r, w)))
        summary = summary.replace("|", "\\|")
        rows.append(f"| `{m}` | `W{m}` | `{script}` | {f'`{py}`' if py else ''} | {summary} |")
    head = [
        "# WolfSymb in Mathematica",
        "",
        "`mathematica/WolfSymb.wl` makes WolfSymb a Mathematica package. Each `W`-function is the Mathematica",
        "function of that name computed by WolfSymb: arguments are evaluated by Mathematica, the call is",
        "translated to WolfSymb (the Mathematica-to-.ws converter), evaluated in one persistent WolfSymb",
        "session and read back as a Mathematica expression.",
        "",
        "```wolfram",
        'Get["/path/to/WolfSymb/mathematica/WolfSymb.wl"]',
        "WIntegrate[x^2, {x, 0, 1}]                       (* 1/3 *)",
        "WSimplify[Sqrt[x^2], Assumptions -> x > 0]         (* x *)",
        "WSum[1/k^2, {k, 1, Infinity}]                      (* Pi^2/6 *)",
        "WSeries[Exp[x], {x, 0, 3}]                         (* SeriesData *)",
        "WPlot[Sin[x], {x, 0, 2 Pi}, PlotLabel -> \"sine\"]   (* an offline interactive WolfSymb figure *)",
        "WolfSymb[f[x_] := x^3; D[f[y], y]]                 (* any expression, held, evaluated by WolfSymb *)",
        'WolfSymbHelp["Integrate"]                          (* the WolfSymb usage card *)',
        "```",
        "",
        "## The session",
        "",
        "- The package starts `python -m wolfsymb mathematica-server` with `$WolfSymbPython` (default: the",
        "  `.venv` next to the package, else `python3`) on first use; `WolfSymbStart[python]` starts it with another",
        "  Python and `WolfSymbStop[]` ends it (definitions made in it are lost).",
        "- One persistent WolfSymb script interpreter serves every call: definitions made through `WolfSymb[...]`",
        "  (`WolfSymb[f[x_] := x^3]`) stay available to later calls. Symbols that are not WolfSymb identifiers",
        "  (`Module` variables `x$123`, other contexts) travel under temporary names and are mapped back.",
        "  Mathematica's own definitions of a symbol are substituted by Mathematica before the call,",
        "  as for any function.",
        "- `WolfSymb[expr]` holds `expr` and evaluates the whole of it in WolfSymb; `WolfSymb[\"text\"]` sends",
        "  InputForm text. `WolfSymbFunctions[]` lists the W-functions as {Mathematica name, WolfSymb name} pairs.",
        "- `WolfSymbHelp[\"name\"]` is the usage card of a function (Mathematica or WolfSymb name, the same records",
        "  as `help` in Python, see [help and errors](help-and-errors.md)); `WolfSymbHelp[\"name\", True]` the full page.",
        "- The server protocol (for other front ends): one JSON request per line on stdin,",
        "  `{\"id\": 1, \"op\": \"eval\", \"input\": \"Integrate[x^2, x]\"}`, answered by",
        "  `{\"id\": 1, \"ok\": true, \"output\": \"x^3/3\", \"messages\": [...], \"printed\": \"...\"}` or",
        "  `{\"ok\": false, \"error\": <payload>}`. An eval reply also has `\"heads\"` (calls in the result whose head is not",
        "  a built-in) and `\"undefined\"` (those the session has no definition for); a request with `\"heartbeat\": s`",
        "  gets `{\"id\", \"event\": \"progress\", ...}` and `{\"id\", \"event\": \"print\", \"text\"}` lines while it runs;",
        "  `stats` and `cancel` (`\"target\": id`) are answered at once, also during a request (`\"event\": \"stats\"`,",
        "  `\"cancel\"`). Other ops are `definitions`, `defined` (`names`), `save` and `restore` (`path`), `check`",
        "  (`input`), `analog` (`names`, `system`), `help` (`name`, `full`), `names`, `ping` and `quit`, and",
        "  the η/MZV ops listed in `python/wolfsymb/mathematica_bridge.py` (`eta_small`, `eta_taylor_array`,",
        "  `eta_laurent`, `eta_plan`, `zeta_reduce`, `eta_stats`, …).",
        "- `WolfSymbVersion[]` is the WolfSymb version: the LibraryLink library's when it is built, else the session's",
        "  (`WolfSymbVersion[\"All\"]` gives both).",
        "",
        "### Results the session leaves unevaluated",
        "",
        "A result comes back as text and is parsed held. If it contains a call of a function that the WolfSymb session",
        "did not evaluate (it has no definition there, or its definitions do not apply) but that this Mathematica",
        "session defines, releasing it would compute that function in Mathematica, possibly for hours. The package",
        "then prints `WolfSymb::uneval` with the function's name before releasing it. With `\"Strict\" -> True`",
        "(`WolfSymb[\"rho[26, 1]\", \"Strict\" -> True]`, or `$WolfSymbStrict = True` for every call) the result is",
        "`$Failed` with `WolfSymb::strict` instead. Inert heads (`G[...]`, `HPL[...]`, functions defined nowhere) are",
        "returned as they are.",
        "",
        "### Definitions, memo tables and restarts",
        "",
        "```wolfram",
        "WolfSymbLoad[\"defs.wl\"]          (* send a file of definitions; the value of its last expression *)",
        "WolfSymbDefinedQ[rho]            (* True when the session defines rho; also {f, g, ...} or names *)",
        "WolfSymbDefinitions[]            (* {<|\"Name\", \"Kind\", \"Rules\", \"Memo\"|>, ...} *)",
        "WolfSymbSave[\"session.pkl\"]      (* definitions, values and memo tables, to a file *)",
        "WolfSymbRestore[\"session.pkl\"]   (* into a new session, after a restart or a crash *)",
        "```",
        "",
        "- Memoised definitions `f[n_] := f[n] = ...` keep their values in the session as Mathematica does: they",
        "  survive later assignments, and calls with list arguments (`f[26, {T1 -> -28}]`) are stored too.",
        "- Definitions with head restrictions (`f[n_Integer] := ...`) apply only to arguments with that head.",
        "- `WolfSymbSave` writes a Python pickle; `WolfSymbRestore` reads only files you wrote yourself.",
        "- `WolfSymbTransfer[{rho}]` takes the definitions this Mathematica session has for `rho` and for every user",
        "  function it uses (`DownValues`, `SubValues`, `OwnValues`, memo values such as `QmackRules[26] = ...`), converts",
        "  them and sends them to the session: `<|\"Symbols\", \"Definitions\", \"MemoValues\", \"Issues\", \"Sent\", \"Defined\"|>`.",
        "  `\"Issues\"` lists what does not translate (unsupported functions, functions defined nowhere, attributes and",
        "  up-values). Options `\"Send\" -> False` (report only), `\"Script\" -> \"file.ws\"` (also write the converted WolfSymb",
        "  script), `\"Source\" -> \"file.wl\"`, `\"Dependencies\"`, `\"MemoValues\"`.",
        "- `WolfSymbRestart[]` starts a fresh session process with the same definitions, values and memo tables",
        "  (through `WolfSymbSave`/`WolfSymbRestore` and a temporary file).",
        "- The whole input of a call is converted before anything runs. If a part of it is unsupported, nothing is",
        "  executed and the error says so, naming the assignments that were not made (`pc = ...; Unsupported[pc]`",
        "  leaves `pc` without a value). A later call that uses such a name gets the message `W_REJECTED_ASSIGNMENT`.",
        "",
        "### Large results: the WXF transport",
        "",
        "- Results come back as InputForm text, except lists and arrays of 2000 or more integers, which travel as",
        "  WXF (Wolfram's binary format) and arrive as packed arrays: 300,000 integers in 0.26 s instead of 0.92 s,",
        "  a 500 x 500 matrix in 0.19 s instead of 0.55 s. Symbolic results stay text, which Mathematica parses as",
        "  fast as it reads WXF. `$WolfSymbTransport = \"WXF\"` sends every result as WXF, `\"Text\"` none.",
        "- WXF replies over 1 MB go through a temporary file. The package sends its `Names[\"System`*\"]` when the",
        "  session starts, so that user symbols land in `$Context` as they do from text.",
        "",
        "### Long calls: progress, Print and cancelling",
        "",
        "- `WolfSymbSession[\"pause\"]` (or `wolfsymb session PID pause` from a shell while a call runs) also",
        "  pauses a long kernel loop at its next check; `\"resume\"` continues it. `WolfSymbSession[\"eval\", ...]`",
        "  is read-only: what it binds or memoizes stays in its copy of the session.",
        "- During a call the session reports progress every `$WolfSymbHeartbeat` seconds (default 10; 0 turns it",
        "  off): `$WolfSymbProgress` holds the last report, `<|\"elapsed\", \"cpu\", \"rss\", \"peak_rss\", \"stack\"|>`, where",
        "  `\"stack\"` lists the user functions being evaluated (`{rho[26, 1, 6, …], polarCoeff[26, 6, …]}`). In a",
        "  notebook a temporary line shows it; in a script set `$WolfSymbProgressHandler = (WriteLine[\"log\", #] &)`",
        "  or any function of the report.",
        "- `Print` in the session appears as it happens, not at the end of the call.",
        "- Aborting the call (Alt+. or `TimeConstrained[WolfSymb[...], t]`) cancels it in the session, which stops",
        "  at its next check (a single large FLINT operation finishes first) and keeps all definitions and memo",
        "  tables. `TimeConstrained` still returns its third argument.",
        "- `WolfSymbStatus[]` is the session's state between calls (resident and peak memory, requests served).",
        "- Where a long call is: every progress report has `\"where\"`, the statement being run, the user functions it is",
        "  inside, the innermost script operations (`series`, `expand`, ...), the library frames and the C++ operation",
        "  running now. It is read from the session's frames when asked, so it costs nothing while computing.",
        "- The session's side channel works while this kernel is blocked: `wolfsymb session PID where | pause | resume |",
        "  cancel | memo rho | describe 'QmackRules[26]' | terms ... | eval 'Length[QmackRules[26]]' | checkpoint file` from",
        "  a shell, the MCP tool `session` for agents, and `WolfSymbSession[op, <|...|>]` here between calls;",
        "  `WolfSymbSessionPID[]` is the pid. See [the CLI](cli.md#session) and [WolfSymb for AI agents](agents.md).",
        "- `WolfSymbMonitor[\"status.json\"]` makes the session rewrite that file every 2 seconds while it computes, so an",
        "  agent or a shell (`cat status.json`) can see where a call is while this kernel waits for it.",
        "  `\"Profile\" -> True` also samples every request every 10 ms (measured overhead under 0.1%; 1 ms costs about 2%):",
        "  the status file shows the profile so far and `WolfSymbLastProfile[]` the final one (fractions per user function,",
        "  operation, library frame and C++ operation). `$WolfSymbStatusFile = \"...\"` before the session starts does the same.",
        "- `WolfSymbLastStats[]` is the cost of the last request, `<|\"wall_s\", \"cpu_s\", \"peak_rss\", \"rss_after\"|>`",
        "  (every reply carries these as `\"stats\"`).",
        "- To watch expression swell inside the session: `LeafCount` (as Mathematica's, on the FullForm),",
        "  `ByteCount` (the bytes of WolfSymb's binary form, a size measure, not Mathematica's memory layout),",
        "  `StringLength`, and `ExpressionSize[e]`, `<|\"LeafCount\", \"ByteCount\", \"TextLength\"|>`.",
        "",
        "### Data files",
        "",
        "`Import`, `Export`, `ImportString` and `ExportString` inside `WolfSymb[...]`, and `WImport`/`WExport`, read and write",
        "JSON, RawJSON, JSON Lines, CBOR and MessagePack with WolfSymb's C++ codecs (5-10 times faster than Mathematica's",
        "`Import` of JSON): numbers exactly by default (`\"Numbers\" -> \"Machine\"` for machine reals), big integers and",
        "rationals without loss (CBOR), errors with line and column. See [data import and export](reference/guide-data-io.md).",
        "",
        "### Which Mathematica functions WolfSymb has",
        "",
        "```wolfram",
        "WolfSymbAnalog[\"CoefficientRules\"]  (* <|\"WolfSymb\" -> \"coefficientRules\", \"Status\" -> \"translated\", \"Summary\" -> ...|> *)",
        "WolfSymbAnalog[{Compile, NDSolveValue, Togethr}]",
        "WolfSymbCheck[File[\"defs.wl\"]]      (* before evaluating: heads that are user functions or unsupported *)",
        "```",
        "",
        "`\"Status\"` is `\"translated\"` (computed by WolfSymb; `W<name>` exists), `\"structural\"` (`Table`, `Module`,",
        "`Plus`, ...: evaluated by the session as in Mathematica), `\"unsupported\"` (refused; `\"Note\"` says why),",
        "`\"missing\"` (no counterpart; the call stays unevaluated) or `\"unknown\"` (not a System symbol);",
        "`\"Suggestions\"` lists close WolfSymb names. `WolfSymbCheck` reports, for each head of the input that is not",
        "translated as it is, its status and whether the session already defines it (`\"Session\"`).",
        "",
        "## Errors and messages",
        "",
        "- An error prints `WolfSymb::err` with the WolfSymb code (see [error codes](errors/index.md); `explain`",
        "  in Python gives causes and fixes) and its first line of text, then `WolfSymb::hint` (the hint) and",
        "  `WolfSymb::dym` (did you mean) when the payload has them, and returns `$Failed`. Two codes are the",
        "  package's own: `E_SESSION` (the WolfSymb process ended; the next call restarts it) and `E_HELP`",
        "  (no help record for that name).",
        "- WolfSymb messages (warnings such as `W_PRINCIPAL` or `W_IDENTIFIED`) print as `WolfSymb::msg` with",
        "  their code and the result is returned.",
        "- Unsupported Mathematica semantics are reported as `E_MMA_COMPAT` with source diagnostics;",
        "  the request is rejected before evaluation. See [compatibility contracts](mathematica-compatibility.md).",
        "",
        "## η-functions and multiple zeta values",
        "",
        "The η/MZV functions call the C++ kernel through the same session. Conventions, error codes and a worked",
        "perturbative order are on [η functions and MZVs](eta-conventions.md); in short, `eta[u + I m, s1, ...]` and",
        "`MZV[s1, ...]` (the exported head `WolfSymb`MZV`) put s1 on the largest summation index.",
        "",
        "```wolfram",
        "WolfSymbEtaSmallU[{3, 2}, 1, 4]                         (* [u^0..u^4] of eta(u + I, 3, 2), Data Mine basis *)",
        "WolfSymbEtaTaylorArray[{{{2}, 0, 3}, {{3, 2}, 1, 6}}]   (* Laurent arrays, poles included *)",
        "WolfSymbEtaLaurent[eta[u, 2] eta[u + I, 3]/(1 + u eta[u + I, 2]), 4, \"MaxWeight\" -> 9]",
        "WolfSymbEtaDepthPlan[eta[u, 2] eta[u + I, 3], 2]        (* eta[u, 2] to u^2, eta[u + I, 3] to u^4 *)",
        "WolfSymbZetaReduce[{1, 2}, \"Regularization\" -> \"Stuffle\"]   (* EulerGamma Pi^2/6 - 2 Zeta[3] *)",
        "WolfSymbZetaReduceAll[expr]                             (* reduce a \"Reduce\" -> False result at the end *)",
        "WolfSymbZetaN[expr, 50]; N[MZV[5, 3], 50]               (* Arb values, MZVs in one batch *)",
        "WolfSymbEtaCheck[{3, 2}, 1, 6]                          (* exactness self-check against Arb *)",
        "WolfSymbStats[]                                         (* counters; \"fallbacks\" is always 0 *)",
        "WolfSymbVersion[]                                       (* \"0.5.0\" *)",
        "WolfSymbToZetaSV[4 Zeta[3]^2 + 6 Zeta[7]]               (* ZetaSV[3]^2 + 3 ZetaSV[7] *)",
        "WolfSymbFromZetaSV[ZetaSV[5, 3]]                        (* -10 Zeta[3] Zeta[5]: single-valued MZVs *)",
        "WolfSymbZetaDerivative[MZV[5, 3], 5]                    (* -5 Zeta[3]: Brown's derivation *)",
        "WolfSymbZetaCoaction[Zeta[3] Zeta[5], 3]                (* CircleTimes[Zeta[3], Zeta[5]] *)",
        "WolfSymbFAlphabet[MZV[5, 3]]                            (* -5 FWord[5, 3] *)",
        "```",
        "",
        "- Options of every η/MZV function: `\"Reduce\" -> False` (unreduced MZVs, no tables), `\"IndexOrder\" ->",
        "  \"SmallestFirst\"` (read input words with the first index on the smallest summation index), `\"MZVHead\" -> f`",
        "  (write `f @@ word` in place of `MZV[word]`, in that order), `\"MaxWeight\" -> c`, `\"AllowSlow\" -> True`",
        "  (permit building a missing reduction table) and `\"OnReject\"`.",
        "- A refused request is never answered by a number: the default `\"OnReject\" -> \"Failure\"` returns",
        "  `Failure[\"WolfSymbRejected\", <|...|>]` whose `\"Rejected\"` key lists every refused item with its word, shift,",
        "  depth, weight, code, reason and fix, and prints `WolfSymb::rej`. `\"Partial\"` computes the accepted items",
        "  and puts `Failure` objects in the refused slots; `\"Zero\"` puts zeros there with a message and a counter;",
        "  `\"Message\"` returns `$Failed` as before.",
        "- `WolfSymbSetMaxWeight[w]` sets the MZV weight cap of the session (20 by default, at most 30).",
        "- Single-valued and motivic MZVs: `ZetaSV[...]`, `WolfSymbToZetaSV`, `WolfSymbFromZetaSV`, `WolfSymbZetaSVN`,",
        "  `WolfSymbSingleValuedQ`, `WolfSymbZetaDerivative`, `WolfSymbZetaCoaction`, `WolfSymbFAlphabet`,",
        "  `WolfSymbFromFAlphabet` (see [η functions and MZVs](eta-conventions.md#single-valued-and-motivic-mzvs)).",
        "",
        "## Multiloop Feynman integrals (WS functions)",
        "",
        "The multiloop tools call the C++ kernel through the session; every function has the short prefix `WS`, and the",
        "eta/MZV functions above also have `WS` aliases (`WSEtaSmallU` = `WolfSymbEtaSmallU`, `WSZetaReduce`, `WSToZetaSV`,",
        "...). Methods, conventions and credits: the [multiloop guide](reference/guide-multiloop.md).",
        "",
        "```wolfram",
        "WSIBPReduce[{k}, {p}, {k^2, (k + p)^2}, {p^2 -> 3}, {{1, 2}, {2, 2}}]",
        "  (* <|\"Masters\" -> {WSInt[1, 1]}, \"Rules\" -> {WSInt[1, 2] -> -(d - 3)/3 WSInt[1, 1], ...}, ...|> *)",
        "WSSectorZeroQ[{k}, {p}, {k^2, (k + p)^2}, {p^2 -> 3}, {0, 1}]          (* True: scaleless *)",
        "WSSymbol[PolyLog[2, 1 - x]]                                         (* -SB[x, 1 - x] *)",
        "WSIntegrableQ[SB[x, y] + SB[y, x]]                                  (* True *)",
        "WSIntegrableDimensions[{x, 1 - x, y, 1 - y, x + y, 1 - x - y}, 3]   (* {6, 27, 109} *)",
        "WSIntegrableBasis[{x, 1 - x}, 2, \"LastEntries\" -> {x}]             (* {SB[x, x], SB[1 - x, x]} *)",
        "WSLiftSymbol[WSSymbol[PolyLog[2, x y]], {x, y}]                     (* -G[{0, 1/y}, x] *)",
        "WSCoaction[PolyLog[3, x], 1]                                        (* CT[HPL[{0, 1}, x], Log[x]] *)",
        "WSIntersectionNumber[a/z + b/(z - 1), 1/z, 1/z, z]                   (* b/(a (a + b)) *)",
        "WSDecompose[WSTwistedDlog[z^a (z - 1)^b, z], 1/z^2, {1/z}, {1/z}, z]  (* {(a + b)/(a - 1)} *)",
        "WSIntersectionNumber2[z1^a (1 - z1)^b z2^c (1 - z2)^d, 1/(z1 z2), 1/(z1 z2), {z1, z2}, {{1/z2}, {1/z2}}]",
        "WSSolveCanonical[{{eps/(x - 1)}}, x, eps, {{1}, {0}, {0}}, 2]       (* {1 + eps Log[1 - x] + ...} *)",
        "WSEpsilonForm[{{eps/x, 0}, {-1/x^2, eps/(x + 1)}}, x, eps]          (* {eps-form matrix, gauge T} *)",
        "WSHPLTransform[{1, 0}, x, \"1-x\"]                                  (* HPL[{0, 1}, x] - Zeta[2] *)",
        "WSSVHPL[{0, 1}, z]          (* HPL[{0, 1}, z] + HPL[{1, 0}, Conjugate[z]] + Log[z] HPL[{1}, Conjugate[z]] *)",
        "```",
        "",
        "- IBP: `WSIBPReduce`, `WSSectorZeroQ`, `WSSymanzik` (options `\"Dimension\"`, `\"MaxDots\"`, `\"MaxNumerator\"`,",
        "  `\"Threads\"`); kinematics as rules `p1^2 -> 0`, `p1 p2 -> 5/2` for every pair of external momenta.",
        "- Symbols: `WSSymbol` (`\"KeepConstants\"`), `WSAlphabet`, `WSIntegrableQ`, `WSIntegrabilityFailures`, `WSSymbolD`,",
        "  `WSLastEntries`, `WSSymbolShuffle`, `WSIntegrableDimensions`, `WSIntegrableBasis` (options",
        "  `\"LastEntries\"`, `\"Steinmann\"`, `\"Adjacency\"`), `WSLiftSymbol`, `WSCoaction` (`CT[f1, f2]`); tensors are `SB[l1, ..., ln]`.",
        "- Intersection numbers: `WSTwistedDlog`, `WSIntersectionNumber`, `WSIntersectionMatrix`, `WSDecompose`,",
        "  `WSConnectionMatrix`, `WSCountMasters`; two variables by fibration `WSIntersectionNumber2`, `WSDecompose2`.",
        "- Differential equations: `WSGaugeTransform`, `WSSingularPoints`, `WSFuchsianQ`, `WSEpsilonFormQ`, `WSEpsilonFactor`,",
        "  `WSSolveCanonical`; Lee's algorithm `WSFuchsify`, `WSNormalize`, `WSEpsilonForm`, `WSBalance`, `WSBlockTriangular`;",
        "  certified numerical transport `WSTransport`.",
        "- HPLs: `WSHPLShuffle`, `WSHPLAtOne`, `WSHPLTransform`, `WSHPLSeries`; single-valued HPLs `WSSVHPL`.",
        "- Single-valued HPLs as objects: `SVHPL[{a...}, z]` (∂_z SVHPL[{1, w}, z] = SVHPL[w, z]/(1 − z)) and",
        "  `SVG[{a...}, z]` = (−1)^#1 SVHPL (1/(z − 1)); option `\"Convention\" -> \"H\" | \"G\"` on every function below.",
        "  `WSSVReduce`, `WSSVCoefficients`, `WSSVSingleValuedQ`, `WSSVShuffle`; maps `WSSVTransform`, `WSSVTransformTable`,",
        "  `WSSVConjugate`, `WSSVRewrite`; values and expansions `WSSVAtOne`, `WSSVExpansionAtZero`, `WSSVSeries`,",
        "  `WSSVDiagonal`; `WSSVD`, `WSSVDBar`; Koba–Nielsen `WSKNShift`, `WSKNCrossing`, `WSKNSymmetrize`; nested sums",
        "  `SSum[{a...}, n]`, `SSumEven`, `SSumOdd` (harmonic sums at complex n) with `WSSSumSeries[expr, {n, n0, k}]` (any",
        "  integer n0, or Infinity), `WSSSumContinue`, `WSSSumMellin`, `WSSSumStuffle`, `WSSSumD`, `WSZSumToSSum`;",
        "  `ZSum[{b...}, n]`, `WSHPLCoefficient`, `WSZSumGenerating`, `WSZSumStuffle`; `WSZetaReg`; `WSSVWordOrbit`,",
        "  `WSSVCanonicalWord`. `N[SVHPL[w, z0]]` evaluates with Arb.",
        "- Single-valued polylogarithms with arbitrary letters (PolyLogTools' `cG`): `SVG[{a, ...}, z]` with `WSSVGExpand`,",
        "  `WSSVGD`, `WSSVGDBar`, `WSSVGConjugate`, `WSSVGShift`, `WSSVGSeries`, `WSSVGIntegrate`, `WSSVGPlaneIntegral` (∫ d²z/π),",
        "  `WSSVGPlaneIntegralSV` (the same as a function of an external point), `WSSVGFibration` (letters depending on z),",
        "  `SVLog[u, a]` (log|u - a|^2 in `SVG`), `WSSVGConvolveLog[rho, v, u]`, `WSSVGRegularValue[expr, u, a]`, `WSSVGProduct`,",
        "  `WSSVGWeight`; `WSSVGPack` keeps large expressions in the session (`SVGVector`, `WSSVGUnpack`, `WSSVGRelease`)",
        "  and the single-valued map `WSSVMap`.",
        "- Graphical functions in four dimensions: `WSGraphicalFunction[edges, z]`, `WSGraphicalAppend[f, z]`; periods of",
        "  phi^4 graphs `WSPhi4Period[edges]`.",
        "- Symbols come back as the same Mathematica symbols, whatever their names: `eta` and `\\[Eta]` are different, `pi`,",
        "  `true`, `inf` are ordinary symbols, `Module` variables and other contexts are allowed. As function heads the names",
        "  of WolfSymb functions keep their meaning (`eta[u, 2]`, `gamma[x]`). In strings sent to WolfSymb (`WolfSymb[\"...\"]`)",
        "  the rules of the script language hold: `eta` is the letter, `pi` the number.",
        "- `a \\[TensorProduct] b` is read as `TensorProduct[a, b]`. InputForm writes the operator as the private-use",
        "  character U+F3DA, which most terminals and editors show as a blank: text exported from a notebook and read by",
        "  another program then looks like `a b` and can silently become `Times[a, b]`. Use `FullForm` (or",
        "  `TensorProduct[a, b]`) when exporting code.",
        "- Feynman graphs (HyperInt-style): `WSGraphPolynomial`, `WSSecondPolynomial` (options `\"Momenta\"`, `\"Kinematics\"`,",
        "  `\"Masses\"`), `WSForestPolynomial`; Brown's polynomial reduction `WSPolynomialReduction`, `WSLinearReducibleOrders`.",
        "- Hyperlogarithm integration (HyperInt-style): `WSHyperInt` (options `\"Keep\"`, `\"Order\" -> \"Auto\"`,",
        "  `\"AllowDivergent\"`), `WSFibrationBasis`, `WSGPrimitive`, `WSGSeries`; `WSGToLi`, `WSLiToG` (Nielsen `PolyLog[n, p, z]`,",
        "  `MultiPolyLog[{m}, {x}]`), `WSCoproduct[f, {n1, ..., nk}]`.",
        "- Dimensional regularisation: `WSFeynmanIntegral[edges, {eps, 0, n}]` (options `\"Momenta\"`, `\"Kinematics\"`, `\"Masses\"`,",
        "  `\"Powers\"`, `\"Dimension\"`, `\"Normalization\"`), `WSHyperIntEps[f, vars, {eps, 0, n}]`, `WSFindDivergences`, `WSDimReg`.",
        "- Words and symbols (PolyLogTools-style): `WSLyndonDecompose`, `WSExtractZeroes`, `WSGToClassical`;",
        "  `WSSymbolProductProjector`, `WSSymbolAntipode`, `WSSymbolCobracket`, `WSClassicalQ`.",
        "- Citations: `WolfSymbCitations[expr]` evaluates expr and returns `<|\"Result\", \"Keys\", \"BibTeX\"|>` with the papers",
        "  whose algorithms ran; `WolfSymbCitations[]`, `WolfSymbBibTeX[]`, `WolfSymbCitationsReset[]`; packages add their",
        "  papers with `WolfSymbRegisterCitations[bibtex]` and `WolfSymbCite[key]` (docs_external/citations.md).",
        "",
        "## Figures and the kernel library",
        "",
        "- Plots (`WPlot`, `WPlot3D`, `WContourPlot`, `WDensityPlot`, `WParametricPlot`, `WListPlot`, `WShow`,",
        "  `WGraphicsGrid`) return the published figure, shown by `WolfViz` (`mathematica/WolfViz.wl`) as an SVG",
        "  preview with a link to the offline interactive HTML ([graphics guide](visualization.md)).",
        "- The LibraryLink functions `WSSeries`, `WSLimit`, `WSTogether`, `WSCancel`, `WSFactor`, `WSExpand`, `WSD`",
        "  and `WolfSymbRun` call the C++ kernel directly, without Python (library `WolfSymbLink`, CMake preset",
        "  `librarylink`; see [builds](builds.md)).",
        "  The Abort key and `TimeConstrained` stop them. `WSSeries` of an ansatz that is polynomial in its unknowns",
        "  (`Sum[c[i] f[i], ...]`) takes a time linear in their number: only the cofactors are expanded.",
        "- `mathematica/TestWolfSymb.wl` is the package's test file (run it in a kernel).",
        "",
        "## Numerical integration subset",
        "",
        "`WNIntegrate` / converted `NIntegrate` accepts one to three iterators (outermost first),",
        "variable inner bounds and numeric-guarded scalar functions. Options are WorkingPrecision,",
        "AccuracyGoal, PrecisionGoal, MaxRecursion, Method and PrincipalValue. Unsupported methods fail.",
        "MaxRecursion maps to a global interval budget, not Wolfram recursion depth. NumericQ tests",
        "numeric backend evaluability. Python nintegrate returns separate error and work evidence;",
        "see the [quadrature reference](reference/nintegrate.md).",
        "",
        "## Translation table",
        "",
        "Generated by `tools/make_mathematica_package.py` from the converter's name table. Script names are the",
        "`.ws` vocabulary; the Python column names the `wolfsymb` function when there is one with that name; the",
        "summary is the WolfSymb meaning from the [function reference](reference/index.md) (conventions such as",
        "the elliptic parameter m = k² are Mathematica's). The converter itself (`wolfsymb convert file.m`) also",
        "translates the control structures (`Module`, `Table`, `Do`, `If`, ...) that have no W-function.",
        "",
        "| Mathematica | Package | Script | Python | Summary |",
        "|---|---|---|---|---|",
    ]
    return "\n".join(head + rows) + "\n"


def main(argv) -> int:
    old = PACKAGE.read_text()
    new = render(old)
    page = translation_page()
    if "--check" in argv:
        if new != old or not TABLE.exists() or TABLE.read_text() != page:
            print("mathematica/WolfSymb.wl or docs_external/mathematica.md is out of date: "
                  "run tools/make_mathematica_package.py")
            return 1
        return 0
    PACKAGE.write_text(new)
    TABLE.write_text(page)
    print(f"wrote {PACKAGE.relative_to(ROOT)} ({new.count('{\"') } W-functions)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
