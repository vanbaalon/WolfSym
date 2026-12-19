# WolfSymb in Mathematica

`mathematica/WolfSymb.wl` makes WolfSymb a Mathematica package. Each `W`-function is the Mathematica
function of that name computed by WolfSymb: arguments are evaluated by Mathematica, the call is
translated to WolfSymb (the Mathematica-to-.ws converter), evaluated in one persistent WolfSymb
session and read back as a Mathematica expression.

```wolfram
Get["/path/to/WolfSymb/mathematica/WolfSymb.wl"]
WIntegrate[x^2, {x, 0, 1}]                       (* 1/3 *)
WSimplify[Sqrt[x^2], Assumptions -> x > 0]         (* x *)
WSum[1/k^2, {k, 1, Infinity}]                      (* Pi^2/6 *)
WSeries[Exp[x], {x, 0, 3}]                         (* SeriesData *)
WPlot[Sin[x], {x, 0, 2 Pi}, PlotLabel -> "sine"]   (* an offline interactive WolfSymb figure *)
WolfSymb[f[x_] := x^3; D[f[y], y]]                 (* any expression, held, evaluated by WolfSymb *)
WolfSymbHelp["Integrate"]                          (* the WolfSymb usage card *)
```

## The session

- The package starts `python -m wolfsymb mathematica-server` with `$WolfSymbPython` (default: the
  `.venv` next to the package, else `python3`) on first use; `WolfSymbStart[python]` starts it with another
  Python and `WolfSymbStop[]` ends it (definitions made in it are lost).
- One persistent WolfSymb script interpreter serves every call: definitions made through `WolfSymb[...]`
  (`WolfSymb[f[x_] := x^3]`) stay available to later calls. Symbols that are not WolfSymb identifiers
  (`Module` variables `x$123`, other contexts) travel under temporary names and are mapped back.
  Mathematica's own definitions of a symbol are substituted by Mathematica before the call,
  as for any function.
- `WolfSymb[expr]` holds `expr` and evaluates the whole of it in WolfSymb; `WolfSymb["text"]` sends
  InputForm text. `WolfSymbFunctions[]` lists the W-functions as {Mathematica name, WolfSymb name} pairs.
- `WolfSymbHelp["name"]` is the usage card of a function (Mathematica or WolfSymb name, the same records
  as `help` in Python, see [help and errors](help-and-errors.md)); `WolfSymbHelp["name", True]` the full page.
- The server protocol (for other front ends): one JSON request per line on stdin,
  `{"id": 1, "op": "eval", "input": "Integrate[x^2, x]"}`, answered by
  `{"id": 1, "ok": true, "output": "x^3/3", "messages": [...], "printed": "..."}` or
  `{"ok": false, "error": <payload>}`. An eval reply also has `"heads"` (calls in the result whose head is not
  a built-in) and `"undefined"` (those the session has no definition for); a request with `"heartbeat": s`
  gets `{"id", "event": "progress", ...}` and `{"id", "event": "print", "text"}` lines while it runs;
  `stats` and `cancel` (`"target": id`) are answered at once, also during a request (`"event": "stats"`,
  `"cancel"`). Other ops are `definitions`, `defined` (`names`), `save` and `restore` (`path`), `check`
  (`input`), `analog` (`names`, `system`), `help` (`name`, `full`), `names`, `ping` and `quit`, and
  the η/MZV ops listed in `python/wolfsymb/mathematica_bridge.py` (`eta_small`, `eta_taylor_array`,
  `eta_laurent`, `eta_plan`, `zeta_reduce`, `eta_stats`, …).
- `WolfSymbVersion[]` is the WolfSymb version: the LibraryLink library's when it is built, else the session's
  (`WolfSymbVersion["All"]` gives both).

### Results the session leaves unevaluated

A result comes back as text and is parsed held. If it contains a call of a function that the WolfSymb session
did not evaluate (it has no definition there, or its definitions do not apply) but that this Mathematica
session defines, releasing it would compute that function in Mathematica, possibly for hours. The package
then prints `WolfSymb::uneval` with the function's name before releasing it. With `"Strict" -> True`
(`WolfSymb["rho[26, 1]", "Strict" -> True]`, or `$WolfSymbStrict = True` for every call) the result is
`$Failed` with `WolfSymb::strict` instead. Inert heads (`G[...]`, `HPL[...]`, functions defined nowhere) are
returned as they are.

### Definitions, memo tables and restarts

```wolfram
WolfSymbLoad["defs.wl"]          (* send a file of definitions; the value of its last expression *)
WolfSymbDefinedQ[rho]            (* True when the session defines rho; also {f, g, ...} or names *)
WolfSymbDefinitions[]            (* {<|"Name", "Kind", "Rules", "Memo"|>, ...} *)
WolfSymbSave["session.pkl"]      (* definitions, values and memo tables, to a file *)
WolfSymbRestore["session.pkl"]   (* into a new session, after a restart or a crash *)
```

- Memoised definitions `f[n_] := f[n] = ...` keep their values in the session as Mathematica does: they
  survive later assignments, and calls with list arguments (`f[26, {T1 -> -28}]`) are stored too.
- Definitions with head restrictions (`f[n_Integer] := ...`) apply only to arguments with that head.
- `WolfSymbSave` writes a Python pickle; `WolfSymbRestore` reads only files you wrote yourself.
- `WolfSymbTransfer[{rho}]` takes the definitions this Mathematica session has for `rho` and for every user
  function it uses (`DownValues`, `SubValues`, `OwnValues`, memo values such as `QmackRules[26] = ...`), converts
  them and sends them to the session: `<|"Symbols", "Definitions", "MemoValues", "Issues", "Sent", "Defined"|>`.
  `"Issues"` lists what does not translate (unsupported functions, functions defined nowhere, attributes and
  up-values). Options `"Send" -> False` (report only), `"Script" -> "file.ws"` (also write the converted WolfSymb
  script), `"Source" -> "file.wl"`, `"Dependencies"`, `"MemoValues"`.
- `WolfSymbRestart[]` starts a fresh session process with the same definitions, values and memo tables
  (through `WolfSymbSave`/`WolfSymbRestore` and a temporary file).
- The whole input of a call is converted before anything runs. If a part of it is unsupported, nothing is
  executed and the error says so, naming the assignments that were not made (`pc = ...; Unsupported[pc]`
  leaves `pc` without a value). A later call that uses such a name gets the message `W_REJECTED_ASSIGNMENT`.

### Large results: the WXF transport

- Results come back as InputForm text, except lists and arrays of 2000 or more integers, which travel as
  WXF (Wolfram's binary format) and arrive as packed arrays: 300,000 integers in 0.26 s instead of 0.92 s,
  a 500 x 500 matrix in 0.19 s instead of 0.55 s. Symbolic results stay text, which Mathematica parses as
  fast as it reads WXF. `$WolfSymbTransport = "WXF"` sends every result as WXF, `"Text"` none.
- WXF replies over 1 MB go through a temporary file. The package sends its `Names["System`*"]` when the
  session starts, so that user symbols land in `$Context` as they do from text.

### Long calls: progress, Print and cancelling

- `WolfSymbSession["pause"]` (or `wolfsymb session PID pause` from a shell while a call runs) also
  pauses a long kernel loop at its next check; `"resume"` continues it. `WolfSymbSession["eval", ...]`
  is read-only: what it binds or memoizes stays in its copy of the session.
- During a call the session reports progress every `$WolfSymbHeartbeat` seconds (default 10; 0 turns it
  off): `$WolfSymbProgress` holds the last report, `<|"elapsed", "cpu", "rss", "peak_rss", "stack"|>`, where
  `"stack"` lists the user functions being evaluated (`{rho[26, 1, 6, …], polarCoeff[26, 6, …]}`). In a
  notebook a temporary line shows it; in a script set `$WolfSymbProgressHandler = (WriteLine["log", #] &)`
  or any function of the report.
- `Print` in the session appears as it happens, not at the end of the call.
- Aborting the call (Alt+. or `TimeConstrained[WolfSymb[...], t]`) cancels it in the session, which stops
  at its next check (a single large FLINT operation finishes first) and keeps all definitions and memo
  tables. `TimeConstrained` still returns its third argument.
- `WolfSymbStatus[]` is the session's state between calls (resident and peak memory, requests served).
- Where a long call is: every progress report has `"where"`, the statement being run, the user functions it is
  inside, the innermost script operations (`series`, `expand`, ...), the library frames and the C++ operation
  running now. It is read from the session's frames when asked, so it costs nothing while computing.
- The session's side channel works while this kernel is blocked: `wolfsymb session PID where | pause | resume |
  cancel | memo rho | describe 'QmackRules[26]' | terms ... | eval 'Length[QmackRules[26]]' | checkpoint file` from
  a shell, the MCP tool `session` for agents, and `WolfSymbSession[op, <|...|>]` here between calls;
  `WolfSymbSessionPID[]` is the pid. See [the CLI](cli.md#session) and [WolfSymb for AI agents](agents.md).
- `WolfSymbMonitor["status.json"]` makes the session rewrite that file every 2 seconds while it computes, so an
  agent or a shell (`cat status.json`) can see where a call is while this kernel waits for it.
  `"Profile" -> True` also samples every request every 10 ms (measured overhead under 0.1%; 1 ms costs about 2%):
  the status file shows the profile so far and `WolfSymbLastProfile[]` the final one (fractions per user function,
  operation, library frame and C++ operation). `$WolfSymbStatusFile = "..."` before the session starts does the same.
- `WolfSymbLastStats[]` is the cost of the last request, `<|"wall_s", "cpu_s", "peak_rss", "rss_after"|>`
  (every reply carries these as `"stats"`).
- To watch expression swell inside the session: `LeafCount` (as Mathematica's, on the FullForm),
  `ByteCount` (the bytes of WolfSymb's binary form, a size measure, not Mathematica's memory layout),
  `StringLength`, and `ExpressionSize[e]`, `<|"LeafCount", "ByteCount", "TextLength"|>`.

### Data files

`Import`, `Export`, `ImportString` and `ExportString` inside `WolfSymb[...]`, and `WImport`/`WExport`, read and write
JSON, RawJSON, JSON Lines, CBOR and MessagePack with WolfSymb's C++ codecs (5-10 times faster than Mathematica's
`Import` of JSON): numbers exactly by default (`"Numbers" -> "Machine"` for machine reals), big integers and
rationals without loss (CBOR), errors with line and column. See [data import and export](reference/guide-data-io.md).

### Which Mathematica functions WolfSymb has

```wolfram
WolfSymbAnalog["CoefficientRules"]  (* <|"WolfSymb" -> "coefficientRules", "Status" -> "translated", "Summary" -> ...|> *)
WolfSymbAnalog[{Compile, NDSolveValue, Togethr}]
WolfSymbCheck[File["defs.wl"]]      (* before evaluating: heads that are user functions or unsupported *)
```

`"Status"` is `"translated"` (computed by WolfSymb; `W<name>` exists), `"structural"` (`Table`, `Module`,
`Plus`, ...: evaluated by the session as in Mathematica), `"unsupported"` (refused; `"Note"` says why),
`"missing"` (no counterpart; the call stays unevaluated) or `"unknown"` (not a System symbol);
`"Suggestions"` lists close WolfSymb names. `WolfSymbCheck` reports, for each head of the input that is not
translated as it is, its status and whether the session already defines it (`"Session"`).

## Errors and messages

- An error prints `WolfSymb::err` with the WolfSymb code (see [error codes](errors/index.md); `explain`
  in Python gives causes and fixes) and its first line of text, then `WolfSymb::hint` (the hint) and
  `WolfSymb::dym` (did you mean) when the payload has them, and returns `$Failed`. Two codes are the
  package's own: `E_SESSION` (the WolfSymb process ended; the next call restarts it) and `E_HELP`
  (no help record for that name).
- WolfSymb messages (warnings such as `W_PRINCIPAL` or `W_IDENTIFIED`) print as `WolfSymb::msg` with
  their code and the result is returned.
- Unsupported Mathematica semantics are reported as `E_MMA_COMPAT` with source diagnostics;
  the request is rejected before evaluation. See [compatibility contracts](mathematica-compatibility.md).

## η-functions and multiple zeta values

The η/MZV functions call the C++ kernel through the same session. Conventions, error codes and a worked
perturbative order are on [η functions and MZVs](eta-conventions.md); in short, `eta[u + I m, s1, ...]` and
`MZV[s1, ...]` (the exported head `WolfSymb`MZV`) put s1 on the largest summation index.

```wolfram
WolfSymbEtaSmallU[{3, 2}, 1, 4]                         (* [u^0..u^4] of eta(u + I, 3, 2), Data Mine basis *)
WolfSymbEtaTaylorArray[{{{2}, 0, 3}, {{3, 2}, 1, 6}}]   (* Laurent arrays, poles included *)
WolfSymbEtaLaurent[eta[u, 2] eta[u + I, 3]/(1 + u eta[u + I, 2]), 4, "MaxWeight" -> 9]
WolfSymbEtaDepthPlan[eta[u, 2] eta[u + I, 3], 2]        (* eta[u, 2] to u^2, eta[u + I, 3] to u^4 *)
WolfSymbZetaReduce[{1, 2}, "Regularization" -> "Stuffle"]   (* EulerGamma Pi^2/6 - 2 Zeta[3] *)
WolfSymbZetaReduceAll[expr]                             (* reduce a "Reduce" -> False result at the end *)
WolfSymbZetaN[expr, 50]; N[MZV[5, 3], 50]               (* Arb values, MZVs in one batch *)
WolfSymbEtaCheck[{3, 2}, 1, 6]                          (* exactness self-check against Arb *)
WolfSymbStats[]                                         (* counters; "fallbacks" is always 0 *)
WolfSymbVersion[]                                       (* "0.5.0" *)
WolfSymbToZetaSV[4 Zeta[3]^2 + 6 Zeta[7]]               (* ZetaSV[3]^2 + 3 ZetaSV[7] *)
WolfSymbFromZetaSV[ZetaSV[5, 3]]                        (* -10 Zeta[3] Zeta[5]: single-valued MZVs *)
WolfSymbZetaDerivative[MZV[5, 3], 5]                    (* -5 Zeta[3]: Brown's derivation *)
WolfSymbZetaCoaction[Zeta[3] Zeta[5], 3]                (* CircleTimes[Zeta[3], Zeta[5]] *)
WolfSymbFAlphabet[MZV[5, 3]]                            (* -5 FWord[5, 3] *)
```

- Options of every η/MZV function: `"Reduce" -> False` (unreduced MZVs, no tables), `"IndexOrder" ->
  "SmallestFirst"` (read input words with the first index on the smallest summation index), `"MZVHead" -> f`
  (write `f @@ word` in place of `MZV[word]`, in that order), `"MaxWeight" -> c`, `"AllowSlow" -> True`
  (permit building a missing reduction table) and `"OnReject"`.
- A refused request is never answered by a number: the default `"OnReject" -> "Failure"` returns
  `Failure["WolfSymbRejected", <|...|>]` whose `"Rejected"` key lists every refused item with its word, shift,
  depth, weight, code, reason and fix, and prints `WolfSymb::rej`. `"Partial"` computes the accepted items
  and puts `Failure` objects in the refused slots; `"Zero"` puts zeros there with a message and a counter;
  `"Message"` returns `$Failed` as before.
- `WolfSymbSetMaxWeight[w]` sets the MZV weight cap of the session (20 by default, at most 30).
- Single-valued and motivic MZVs: `ZetaSV[...]`, `WolfSymbToZetaSV`, `WolfSymbFromZetaSV`, `WolfSymbZetaSVN`,
  `WolfSymbSingleValuedQ`, `WolfSymbZetaDerivative`, `WolfSymbZetaCoaction`, `WolfSymbFAlphabet`,
  `WolfSymbFromFAlphabet` (see [η functions and MZVs](eta-conventions.md#single-valued-and-motivic-mzvs)).

## Multiloop Feynman integrals (WS functions)

The multiloop tools call the C++ kernel through the session; every function has the short prefix `WS`, and the
eta/MZV functions above also have `WS` aliases (`WSEtaSmallU` = `WolfSymbEtaSmallU`, `WSZetaReduce`, `WSToZetaSV`,
...). Methods, conventions and credits: the [multiloop guide](reference/guide-multiloop.md).

```wolfram
WSIBPReduce[{k}, {p}, {k^2, (k + p)^2}, {p^2 -> 3}, {{1, 2}, {2, 2}}]
  (* <|"Masters" -> {WSInt[1, 1]}, "Rules" -> {WSInt[1, 2] -> -(d - 3)/3 WSInt[1, 1], ...}, ...|> *)
WSSectorZeroQ[{k}, {p}, {k^2, (k + p)^2}, {p^2 -> 3}, {0, 1}]          (* True: scaleless *)
WSSymbol[PolyLog[2, 1 - x]]                                         (* -SB[x, 1 - x] *)
WSIntegrableQ[SB[x, y] + SB[y, x]]                                  (* True *)
WSIntegrableDimensions[{x, 1 - x, y, 1 - y, x + y, 1 - x - y}, 3]   (* {6, 27, 109} *)
WSIntegrableBasis[{x, 1 - x}, 2, "LastEntries" -> {x}]             (* {SB[x, x], SB[1 - x, x]} *)
WSLiftSymbol[WSSymbol[PolyLog[2, x y]], {x, y}]                     (* -G[{0, 1/y}, x] *)
WSCoaction[PolyLog[3, x], 1]                                        (* CT[HPL[{0, 1}, x], Log[x]] *)
WSIntersectionNumber[a/z + b/(z - 1), 1/z, 1/z, z]                   (* b/(a (a + b)) *)
WSDecompose[WSTwistedDlog[z^a (z - 1)^b, z], 1/z^2, {1/z}, {1/z}, z]  (* {(a + b)/(a - 1)} *)
WSIntersectionNumber2[z1^a (1 - z1)^b z2^c (1 - z2)^d, 1/(z1 z2), 1/(z1 z2), {z1, z2}, {{1/z2}, {1/z2}}]
WSSolveCanonical[{{eps/(x - 1)}}, x, eps, {{1}, {0}, {0}}, 2]       (* {1 + eps Log[1 - x] + ...} *)
WSEpsilonForm[{{eps/x, 0}, {-1/x^2, eps/(x + 1)}}, x, eps]          (* {eps-form matrix, gauge T} *)
WSHPLTransform[{1, 0}, x, "1-x"]                                  (* HPL[{0, 1}, x] - Zeta[2] *)
WSSVHPL[{0, 1}, z]          (* HPL[{0, 1}, z] + HPL[{1, 0}, Conjugate[z]] + Log[z] HPL[{1}, Conjugate[z]] *)
```

- IBP: `WSIBPReduce`, `WSSectorZeroQ`, `WSSymanzik` (options `"Dimension"`, `"MaxDots"`, `"MaxNumerator"`,
  `"Threads"`); kinematics as rules `p1^2 -> 0`, `p1 p2 -> 5/2` for every pair of external momenta.
- Symbols: `WSSymbol` (`"KeepConstants"`), `WSAlphabet`, `WSIntegrableQ`, `WSIntegrabilityFailures`, `WSSymbolD`,
  `WSLastEntries`, `WSSymbolShuffle`, `WSIntegrableDimensions`, `WSIntegrableBasis` (options
  `"LastEntries"`, `"Steinmann"`, `"Adjacency"`), `WSLiftSymbol`, `WSCoaction` (`CT[f1, f2]`); tensors are `SB[l1, ..., ln]`.
- Intersection numbers: `WSTwistedDlog`, `WSIntersectionNumber`, `WSIntersectionMatrix`, `WSDecompose`,
  `WSConnectionMatrix`, `WSCountMasters`; two variables by fibration `WSIntersectionNumber2`, `WSDecompose2`.
- Differential equations: `WSGaugeTransform`, `WSSingularPoints`, `WSFuchsianQ`, `WSEpsilonFormQ`, `WSEpsilonFactor`,
  `WSSolveCanonical`; Lee's algorithm `WSFuchsify`, `WSNormalize`, `WSEpsilonForm`, `WSBalance`, `WSBlockTriangular`;
  certified numerical transport `WSTransport`.
- HPLs: `WSHPLShuffle`, `WSHPLAtOne`, `WSHPLTransform`, `WSHPLSeries`; single-valued HPLs `WSSVHPL`.
- Single-valued HPLs as objects: `SVHPL[{a...}, z]` (∂_z SVHPL[{1, w}, z] = SVHPL[w, z]/(1 − z)) and
  `SVG[{a...}, z]` = (−1)^#1 SVHPL (1/(z − 1)); option `"Convention" -> "H" | "G"` on every function below.
  `WSSVReduce`, `WSSVCoefficients`, `WSSVSingleValuedQ`, `WSSVShuffle`; maps `WSSVTransform`, `WSSVTransformTable`,
  `WSSVConjugate`, `WSSVRewrite`; values and expansions `WSSVAtOne`, `WSSVExpansionAtZero`, `WSSVSeries`,
  `WSSVDiagonal`; `WSSVD`, `WSSVDBar`; Koba–Nielsen `WSKNShift`, `WSKNCrossing`, `WSKNSymmetrize`; nested sums
  `SSum[{a...}, n]`, `SSumEven`, `SSumOdd` (harmonic sums at complex n) with `WSSSumSeries[expr, {n, n0, k}]` (any
  integer n0, or Infinity), `WSSSumContinue`, `WSSSumMellin`, `WSSSumStuffle`, `WSSSumD`, `WSZSumToSSum`;
  `ZSum[{b...}, n]`, `WSHPLCoefficient`, `WSZSumGenerating`, `WSZSumStuffle`; `WSZetaReg`; `WSSVWordOrbit`,
  `WSSVCanonicalWord`. `N[SVHPL[w, z0]]` evaluates with Arb.
- Single-valued polylogarithms with arbitrary letters (PolyLogTools' `cG`): `SVG[{a, ...}, z]` with `WSSVGExpand`,
  `WSSVGD`, `WSSVGDBar`, `WSSVGConjugate`, `WSSVGShift`, `WSSVGSeries`, `WSSVGIntegrate`, `WSSVGPlaneIntegral` (∫ d²z/π),
  `WSSVGPlaneIntegralSV` (the same as a function of an external point), `WSSVGFibration` (letters depending on z),
  `SVLog[u, a]` (log|u - a|^2 in `SVG`), `WSSVGConvolveLog[rho, v, u]`, `WSSVGRegularValue[expr, u, a]`, `WSSVGProduct`,
  `WSSVGWeight`; `WSSVGPack` keeps large expressions in the session (`SVGVector`, `WSSVGUnpack`, `WSSVGRelease`)
  and the single-valued map `WSSVMap`.
- Graphical functions in four dimensions: `WSGraphicalFunction[edges, z]`, `WSGraphicalAppend[f, z]`; periods of
  phi^4 graphs `WSPhi4Period[edges]`.
- Symbols come back as the same Mathematica symbols, whatever their names: `eta` and `\[Eta]` are different, `pi`,
  `true`, `inf` are ordinary symbols, `Module` variables and other contexts are allowed. As function heads the names
  of WolfSymb functions keep their meaning (`eta[u, 2]`, `gamma[x]`). In strings sent to WolfSymb (`WolfSymb["..."]`)
  the rules of the script language hold: `eta` is the letter, `pi` the number.
- `a \[TensorProduct] b` is read as `TensorProduct[a, b]`. InputForm writes the operator as the private-use
  character U+F3DA, which most terminals and editors show as a blank: text exported from a notebook and read by
  another program then looks like `a b` and can silently become `Times[a, b]`. Use `FullForm` (or
  `TensorProduct[a, b]`) when exporting code.
- Feynman graphs (HyperInt-style): `WSGraphPolynomial`, `WSSecondPolynomial` (options `"Momenta"`, `"Kinematics"`,
  `"Masses"`), `WSForestPolynomial`; Brown's polynomial reduction `WSPolynomialReduction`, `WSLinearReducibleOrders`.
- Hyperlogarithm integration (HyperInt-style): `WSHyperInt` (options `"Keep"`, `"Order" -> "Auto"`,
  `"AllowDivergent"`), `WSFibrationBasis`, `WSGPrimitive`, `WSGSeries`; `WSGToLi`, `WSLiToG` (Nielsen `PolyLog[n, p, z]`,
  `MultiPolyLog[{m}, {x}]`), `WSCoproduct[f, {n1, ..., nk}]`.
- Dimensional regularisation: `WSFeynmanIntegral[edges, {eps, 0, n}]` (options `"Momenta"`, `"Kinematics"`, `"Masses"`,
  `"Powers"`, `"Dimension"`, `"Normalization"`), `WSHyperIntEps[f, vars, {eps, 0, n}]`, `WSFindDivergences`, `WSDimReg`.
- Words and symbols (PolyLogTools-style): `WSLyndonDecompose`, `WSExtractZeroes`, `WSGToClassical`;
  `WSSymbolProductProjector`, `WSSymbolAntipode`, `WSSymbolCobracket`, `WSClassicalQ`.
- Citations: `WolfSymbCitations[expr]` evaluates expr and returns `<|"Result", "Keys", "BibTeX"|>` with the papers
  whose algorithms ran; `WolfSymbCitations[]`, `WolfSymbBibTeX[]`, `WolfSymbCitationsReset[]`; packages add their
  papers with `WolfSymbRegisterCitations[bibtex]` and `WolfSymbCite[key]` (docs_external/citations.md).

## Figures and the kernel library

- Plots (`WPlot`, `WPlot3D`, `WContourPlot`, `WDensityPlot`, `WParametricPlot`, `WListPlot`, `WShow`,
  `WGraphicsGrid`) return the published figure, shown by `WolfViz` (`mathematica/WolfViz.wl`) as an SVG
  preview with a link to the offline interactive HTML ([graphics guide](visualization.md)).
- The LibraryLink functions `WSSeries`, `WSLimit`, `WSTogether`, `WSCancel`, `WSFactor`, `WSExpand`, `WSD`
  and `WolfSymbRun` call the C++ kernel directly, without Python (library `WolfSymbLink`, CMake preset
  `librarylink`; see [builds](builds.md)).
  The Abort key and `TimeConstrained` stop them. `WSSeries` of an ansatz that is polynomial in its unknowns
  (`Sum[c[i] f[i], ...]`) takes a time linear in their number: only the cofactors are expanded.
- `mathematica/TestWolfSymb.wl` is the package's test file (run it in a kernel).

## Numerical integration subset

`WNIntegrate` / converted `NIntegrate` accepts one to three iterators (outermost first),
variable inner bounds and numeric-guarded scalar functions. Options are WorkingPrecision,
AccuracyGoal, PrecisionGoal, MaxRecursion, Method and PrincipalValue. Unsupported methods fail.
MaxRecursion maps to a global interval budget, not Wolfram recursion depth. NumericQ tests
numeric backend evaluability. Python nintegrate returns separate error and work evidence;
see the [quadrature reference](reference/nintegrate.md).

## Translation table

Generated by `tools/make_mathematica_package.py` from the converter's name table. Script names are the
`.ws` vocabulary; the Python column names the `wolfsymb` function when there is one with that name; the
summary is the WolfSymb meaning from the [function reference](reference/index.md) (conventions such as
the elliptic parameter m = k² are Mathematica's). The converter itself (`wolfsymb convert file.m`) also
translates the control structures (`Module`, `Table`, `Do`, `If`, ...) that have no W-function.

| Mathematica | Package | Script | Python | Summary |
|---|---|---|---|---|
| `Abs` | `WAbs` | `abs` | `abs` | the modulus \|z\|; `wolfsymb.abs(z)` is the same for expressions (and Python's `abs` on Python numbers, so `from wolfsymb import *` leaves `abs(-3)` alone). |
| `AbsoluteTiming` | `WAbsoluteTiming` | `timed` |  | {seconds, value of e} (wall-clock). |
| `Accumulate` | `WAccumulate` | `accumulate` |  | the running sums {e1, e1 + e2, e1 + e2 + e3, ...}. |
| `AiryAi` | `WAiryAi` | `airyAi` | `airyAi` | the Airy functions (entire). |
| `AiryAiPrime` | `WAiryAiPrime` | `airyAiPrime` | `airyAiPrime` | the Airy functions (entire): their derivatives. |
| `AiryBi` | `WAiryBi` | `airyBi` | `airyBi` | the Airy functions (entire). |
| `AiryBiPrime` | `WAiryBiPrime` | `airyBiPrime` | `airyBiPrime` | the Airy functions (entire): their derivatives. |
| `Apart` | `WApart` | `apart` | `apart` | the partial-fraction decomposition of e in the variable v over Q; other symbols are coefficients. |
| `AppellF1` | `WAppellF1` | `appellF1` | `appellF1` | Appell's F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF1). |
| `AppellF2` | `WAppellF2` | `appellF2` | `appellF2` | Appell's F2(a; b1, b2; c1, c2; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF2). |
| `AppellF3` | `WAppellF3` | `appellF3` | `appellF3` | Appell's F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n (Mathematica AppellF3). |
| `AppellF4` | `WAppellF4` | `appellF4` | `appellF4` | Appell's F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/((c1)_m (c2)_n m! n!) x^m y^n (Mathematica AppellF4). |
| `Append` | `WAppend` | `append` |  | list with x added as a last element. |
| `ArcCos` | `WArcCos` | `acos` | `acos` | the inverse cosine (principal branch). |
| `ArcCosh` | `WArcCosh` | `acosh` | `acosh` | the inverse hyperbolic cosine. |
| `ArcCot` | `WArcCot` | `atan` | `atan` | the inverse cotangent, converted to `atan(1/x)`. |
| `ArcSin` | `WArcSin` | `asin` | `asin` | the inverse sine (principal branch). |
| `ArcSinh` | `WArcSinh` | `asinh` | `asinh` | the inverse hyperbolic sine. |
| `ArcTan` | `WArcTan` | `atan, atan2` | `atan2` | `ArcTan[z]` is `atan(z)`; `ArcTan[x, y]` is `atan2(y, x)`, the angle of the point (x, y). |
| `ArcTanh` | `WArcTanh` | `atanh` | `atanh` | the inverse hyperbolic tangent. |
| `Arg` | `WArg` | `arg` | `arg` | the principal argument of z, in (−π, π]. |
| `Array` | `WArray` | `array` |  | the list {f(1), ..., f(n)}. |
| `ArrayDepth` | `WArrayDepth` | `arrayDepth` |  | the number of levels of the full rectangular array t (0 for a non-list). |
| `ArrayFlatten` | `WArrayFlatten` | `arrayFlatten` |  | the matrix assembled from a list of rows of matrix blocks. |
| `ArrayQ` | `WArrayQ` | `arrayQ` |  | true when t is a full rectangular nested list. |
| `ArrayRules` | `WArrayRules` | `arrayRules` |  | the rules {i, j, ...} -> value of the non-zero entries, then {_, _, ...} -> 0. |
| `Association` | `WAssociation` | `association` |  | the association <\|k1 -> v1, ...\|>. |
| `AssociationQ` | `WAssociationQ` | `associationQ` |  | true when e is an association. |
| `AssociationThread` | `WAssociationThread` | `associationThread` |  | the association k_i -> v_i. |
| `BarnesG` | `WBarnesG` | `barnesG` | `barnes_g` | Entire Barnes G, G(1)=1 and G(z+1)=Gamma(z)G(z). |
| `BernoulliB` | `WBernoulliB` | `bernoulliB` |  | the Bernoulli number B_n (B_1 = -1/2). |
| `BesselI` | `WBesselI` | `besselI` | `besselI` | modified Bessel functions. |
| `BesselJ` | `WBesselJ` | `besselJ` | `besselJ` | Bessel functions of the first and second kind. |
| `BesselK` | `WBesselK` | `besselK` | `besselK` | modified Bessel functions. |
| `BesselY` | `WBesselY` | `besselY` | `besselY` | Bessel functions of the first and second kind. |
| `Binomial` | `WBinomial` | `binomial` |  | the binomial coefficient n choose k (n any expression; k an integer, or symbolic and left unevaluated). |
| `ByteCount` | `WByteCount` | `byteCount` |  | the bytes of e in WolfSymb's binary form (serialize), a size measure. |
| `Cancel` | `WCancel` | `cancel` | `cancel` | the same canonical rational form as `together(e)`. |
| `CarlsonRC` | `WCarlsonRC` | `carlsonRC` | `carlsonRC` | R_C(x, y) = R_F(x, y, y), elementary. |
| `CarlsonRD` | `WCarlsonRD` | `carlsonRD` | `carlsonRD` | R_D(x, y, z) = R_J(x, y, z, z). |
| `CarlsonRF` | `WCarlsonRF` | `carlsonRF` | `carlsonRF` | Carlson's R_F = ½∫₀^∞ dt/√((t+x)(t+y)(t+z)). |
| `CarlsonRG` | `WCarlsonRG` | `carlsonRG` | `carlsonRG` | the symmetric integral of the second kind. |
| `CarlsonRJ` | `WCarlsonRJ` | `carlsonRJ` | `carlsonRJ` | R_J = (3/2)∫₀^∞ dt/((t+p)√((t+x)(t+y)(t+z))). |
| `Cases` | `WCases` | `cases` |  | the elements of list that match pattern. |
| `Ceiling` | `WCeiling` | `ceiling` |  | the least integer ≥ x. |
| `ChebyshevT` | `WChebyshevT` | `chebyshevT` | `chebyshev_t` | Exact Chebyshev polynomial T_n(x). |
| `ChebyshevU` | `WChebyshevU` | `chebyshevU` | `chebyshev_u` | Exact Chebyshev polynomial U_n(x). |
| `Chop` | `WChop` | `chop` |  | x with numerically tiny real and imaginary parts replaced by 0. |
| `Clip` | `WClip` | `clip` |  | x limited to the interval [lo, hi] (Mathematica's argument layout). |
| `Coefficient` | `WCoefficient` | `coefficient` |  | the coefficient of x^n in the expanded e (a polynomial in x). |
| `CoefficientArrays` | `WCoefficientArrays` | `coefficientArrays` | `coefficient_arrays` | sparse coefficient tensors ordered by total polynomial degree. |
| `CoefficientList` | `WCoefficientList` | `coefficientList` |  | the list {c0, c1, ..., cn} of coefficients of x^0 ... x^n in e. |
| `CoefficientRules` | `WCoefficientRules` | `coefficientRules` |  | the rules {e1, ..., ek} -> coefficient of the monomials of p. |
| `Collect` | `WCollect` | `collect` | `collect` | groups the expanded expression by powers of v, like Mathematica's `Collect[e, v]`. |
| `Complement` | `WComplement` | `complement` |  | the sorted distinct elements of `all` that occur in none of the other lists. |
| `ComplexExpand` | `WComplexExpand` | `complexExpand` | `complex_expand` | expands with real defaults and explicit complex-variable exceptions. |
| `Conjugate` | `WConjugate` | `mmaConjugate` |  | creates an immediate converted rule. |
| `ConstantArray` | `WConstantArray` | `constantArray` |  | the list of n copies of c. |
| `ContourPlot` | `WContourPlot` | `contourPlot` |  | contour lines of f(x, y) over the rectangle (nine levels). |
| `Cos` | `WCos` | `cos` | `cos` | the cosine function. |
| `CosIntegral` | `WCosIntegral` | `cosIntegral` | `cosIntegral` | the cosine integral Ci(z) = γ + log z + ∫₀ᶻ (cos t − 1)/t dt. |
| `Cosh` | `WCosh` | `cosh` | `cosh` | the hyperbolic cosine. |
| `CoshIntegral` | `WCoshIntegral` | `coshIntegral` | `coshIntegral` | the hyperbolic sine and cosine integrals Shi, Chi. |
| `Cot` | `WCot` | `cot` | `cot` | the cotangent cos(z)/sin(z). |
| `Coth` | `WCoth` | `coth` | `coth` | the hyperbolic cotangent cosh(z)/sinh(z). |
| `Count` | `WCount` | `count` |  | the number of elements of list equal to x. |
| `Csc` | `WCsc` | `csc` | `csc` | the cosecant 1/sin(z). |
| `Csch` | `WCsch` | `csch` | `csch` | the hyperbolic cosecant 1/sinh(z). |
| `D` | `WD` | `diff` | `diff` | the derivative, by `diff[x](f)`; `D[f, {x, n}]` is the n-th derivative. |
| `DSolve` | `WDSolve` | `dsolve / dsolveLinear` | `dsolve` | scalar equations retain dsolve; selected homogeneous first-order rational function-list systems return a certified solution/basis object, not replacement rules. |
| `Delete` | `WDelete` | `delete` |  | list without its k-th element (negative k counts from the end). |
| `DeleteCases` | `WDeleteCases` | `deleteCases` |  | the elements of list that do not match pattern. |
| `DeleteDuplicates` | `WDeleteDuplicates` | `deleteDuplicates` |  | list with repeated elements removed, keeping the first occurrence of each. |
| `DeleteDuplicatesBy` | `WDeleteDuplicatesBy` | `deleteDuplicatesBy` |  | l without the elements whose f-value appeared earlier. |
| `Denominator` | `WDenominator` | `denominator` | `denominator` | the denominator of the canonical rational form: real, integer coefficients, positive leading coefficient. |
| `DensityPlot` | `WDensityPlot` | `densityPlot` |  | a color map of f(x, y) over the rectangle, with a colorbar. |
| `Det` | `WDet` | `det` |  | the determinant of a square matrix (a list of rows) or of a metric. |
| `DiagonalMatrix` | `WDiagonalMatrix` | `diagonalMatrix` |  | the diagonal matrix whose diagonal is the given list. |
| `Differences` | `WDifferences` | `differences` |  | the successive differences {e2 - e1, e3 - e2, ...}. |
| `Dimensions` | `WDimensions` | `dimensions` |  | the list {n1, n2, ...} of the sizes of a nested list along each level. |
| `Dot` | `WDot` | `dot` |  | the matrix, matrix-vector or vector (inner) product of lists, applied left to right. |
| `Drop` | `WDrop` | `drop` |  | list without its first n elements. |
| `Eigensystem` | `WEigensystem` | `eigensystem` | `eigensystem` | Numerical right eigenpairs and diagnostics for A v = lambda B v. |
| `Eigenvalues` | `WEigenvalues` | `eigenvalues` | `eigenvalues` | Exact ordinary values, or explicit numerical values; generalized results preserve alpha/beta. |
| `Eigenvectors` | `WEigenvectors` | `eigenvectors` | `eigenvectors` | Exact eigenvectors of exact input, numerical normalized right eigenvectors otherwise; columns. |
| `Eliminate` | `WEliminate` | `eliminate` |  | the equations implied by eqs that do not contain the variables vars. |
| `EllipticE` | `WEllipticE` | `ellipticE` | `ellipticE` | the complete elliptic integral of the second kind. |
| `EllipticF` | `WEllipticF` | `ellipticF` | `ellipticF` | the incomplete elliptic integral of the first kind ∫₀^φ dθ/√(1 − m sin²θ). |
| `EllipticK` | `WEllipticK` | `ellipticK` | `ellipticK` | the complete elliptic integral of the first kind, parameter m. |
| `EllipticPi` | `WEllipticPi` | `ellipticPi` | `ellipticPi` | the complete elliptic integral of the third kind Π(n\|m). |
| `EllipticTheta` | `WEllipticTheta` | `ellipticTheta` | `elliptic_theta` | Jacobi theta_j(z,q); the two-argument form sets z=0. |
| `Erf` | `WErf` | `erf` | `erf` | the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire). |
| `Erfc` | `WErfc` | `erfc` | `erfc` | 1 − erf(z). |
| `Erfi` | `WErfi` | `erfi` | `erfi` | the imaginary error function erfi(z) = −i erf(iz) = 2/√π ∫₀ᶻ e^(t²) dt (entire). |
| `EvenQ` | `WEvenQ` | `evenQ` |  | true if n is an even integer; false for any non-number. |
| `Exp` | `WExp` | `exp` | `exp` | the exponential function eᶻ. |
| `ExpIntegralE` | `WExpIntegralE` | `expIntegralE` | `expIntegralE` | E_n(z) = ∫₁^∞ e^(−zt) t^(−n) dt. |
| `ExpIntegralEi` | `WExpIntegralEi` | `expIntegralEi` | `expIntegralEi` | the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt. |
| `ExpToTrig` | `WExpToTrig` | `expToTrig` | `exp_to_trig` | exponentials with imaginary exponents combined into cos and sin. |
| `Expand` | `WExpand` | `expand` | `expand` | distributes products and positive integer powers of sums (over Q(i)). |
| `ExpandAll` | `WExpandAll` | `expand` | `expand` | distributes products and positive integer powers of sums (over Q(i)). |
| `ExpandNumerator` | `WExpandNumerator` | `expandNumerator` |  | e with the numerator of each rational part expanded, denominator kept as is. |
| `Exponent` | `WExponent` | `exponent` |  | the highest power of x in the expanded polynomial e (0 for e = 0 or free of x). |
| `Export` | `WExport` | `writeData` |  | writes a file; the path. |
| `ExportString` | `WExportString` | `formatData` |  | the data as a string (binary formats: one character per byte, as ExportString). |
| `ExpressionSize` | `WExpressionSize` | `expressionSize` |  | <\|"LeafCount", "ByteCount", "TextLength"\|>: three sizes of e, to watch intermediate swell. |
| `Extract` | `WExtract` | `extract` |  | the part l[[i, j]]. |
| `Factor` | `WFactor` | `factor` | `factor` | factorisation over Q (over Q(i) when a coefficient is non-real); rational functions factor numerator and denominator. |
| `Factorial` | `WFactorial` | `factorial` |  | n! for a non-negative integer n; Gamma(n + 1) for a rational n. |
| `FindIntegerNullVector` | `WFindIntegerNullVector` | `findIntegerNullVector` |  | integers a, not all 0, with a.x = 0 to the precision of x. |
| `FindMaximum` | `WFindMaximum` | `findMaximum` | `find_maximum` | Find a local maximum candidate with original-objective signs. |
| `FindMinimum` | `WFindMinimum` | `findMinimum` | `find_minimum` | Find a local stationary candidate and independently check feasibility and tangent curvature. |
| `FindRoot` | `WFindRoot` | `findRoot` | `find_root` | Solve a local scalar equation or square nonlinear system. |
| `First` | `WFirst` | `first` |  | the first element of list (or the first term or factor of a sum or product). |
| `Flatten` | `WFlatten` | `flatten` |  | list with all nested lists spliced into one flat list. |
| `Floor` | `WFloor` | `floor` | `floor` | the greatest integer ≤ x. |
| `Fold` | `WFold` | `fold` |  | f applied successively: f(f(f(x, e1), e2), e3), . |
| `FractionalPart` | `WFractionalPart` | `fractionalPart` | `fractionalPart` | x − truncate(x), with the sign of x. |
| `FreeQ` | `WFreeQ` | `freeQ` |  | true when no part of expr, at any level, matches p (a symbol, a value or a pattern). |
| `FresnelC` | `WFresnelC` | `fresnelC` | `fresnelC` | C(z) = ∫₀ᶻ cos(πt²/2) dt. |
| `FresnelS` | `WFresnelS` | `fresnelS` | `fresnelS` | the Fresnel integral S(z) = ∫₀ᶻ sin(πt²/2) dt (entire). |
| `FullSimplify` | `WFullSimplify` | `fullSimplify` | `full_simplify` | refines, then searches with the full 400/96/100 profile. |
| `FunctionExpand` | `WFunctionExpand` | `functionExpand` | `function_expand` | Apply bounded, branch-aware special-function identities. |
| `GCD` | `WGCD` | `gcd` |  | the greatest common divisor of integers or rationals. |
| `Gamma` | `WGamma` | `gamma` | `gamma` | Euler's Gamma function Γ(z) (FacetIR head `Gamma`). |
| `GegenbauerC` | `WGegenbauerC` | `gegenbauerC` | `gegenbauer_c` | Gegenbauer C_n^lambda(x), or the renormalized two-argument form. |
| `GraphicsGrid` | `WGraphicsGrid` | `gridPlot` |  | a grid of figures, two columns by default. |
| `GroebnerBasis` | `WGroebnerBasis` | `groebnerBasis` | `groebner_basis` | the reduced Gröbner basis in degrevlex, sorted by decreasing leading monomial. |
| `HarmonicNumber` | `WHarmonicNumber` | `harmonicNumber` | `harmonic_number` | H_n or generalized H_n^(r). |
| `Head` | `WHead` | `headOf` |  | the Mathematica head of e: Plus, Times, Power, List, Integer, Rational, SeriesData, . |
| `HermiteDecomposition` | `WHermiteDecomposition` | `hermiteDecomposition` | `hermite_decomposition` | {U, H}: the Hermite normal form H of the integer matrix m and a unimodular U with U.m == H. |
| `HurwitzZeta` | `WHurwitzZeta` | `hurwitzZeta` | `hurwitz_zeta` | Shifted zeta with Mathematica argument order. |
| `Hypergeometric0F1` | `WHypergeometric0F1` | `hypergeometric0F1` | `hypergeometric0F1` | the confluent hypergeometric limit function ₀F₁(; b; z) = Σ zᵏ/((b)ₖ k!). |
| `Hypergeometric0F1Regularized` | `WHypergeometric0F1Regularized` | `hypergeometric0F1Regularized` | `hypergeometric0F1Regularized` | ₀F₁(; b; z)/Γ(b), entire in b and z. |
| `Hypergeometric1F1` | `WHypergeometric1F1` | `hypergeometric1F1` | `hypergeometric1F1` | Kummer's confluent hypergeometric function M(a, b, z) = ₁F₁(a; b; z). |
| `Hypergeometric1F1Regularized` | `WHypergeometric1F1Regularized` | `hypergeometric1F1Regularized` | `hypergeometric1F1Regularized` | ₁F₁(a; b; z)/Γ(b), entire in a, b and z. |
| `Hypergeometric2F1` | `WHypergeometric2F1` | `hypergeometric2F1` | `hypergeometric2F1` | Gauss's hypergeometric function ₂F₁(a, b; c; z) = Σ (a)ₖ(b)ₖ/(c)ₖ zᵏ/k!. |
| `Hypergeometric2F1Regularized` | `WHypergeometric2F1Regularized` | `hypergeometric2F1Regularized` | `hypergeometric2F1Regularized` | ₂F₁(a, b; c; z)/Γ(c), entire in a, b and c. |
| `HypergeometricPFQ` | `WHypergeometricPFQ` | `hypergeometricPFQ` | `hypergeometricPFQ` | the generalized hypergeometric function ₚF_q(a₁…aₚ; b₁…b_q; z) = Σ ∏(aᵢ)ₖ/∏(bⱼ)ₖ zᵏ/k!. |
| `HypergeometricPFQRegularized` | `WHypergeometricPFQRegularized` | `hypergeometricPFQRegularized` | `hypergeometricPFQRegularized` | ₚF_q(a; b; z)/∏Γ(bⱼ), finite at the lower-parameter poles. |
| `HypergeometricU` | `WHypergeometricU` | `hypergeometricU` | `hypergeometricU` | Tricomi's confluent hypergeometric function U(a, b, z), the solution of Kummer's ODE with U ~ z^(−a) at infinity. |
| `IdentityMatrix` | `WIdentityMatrix` | `identity` |  | the n x n identity matrix as a list of rows. |
| `Im` | `WIm` | `mmaIm` |  | creates an immediate converted rule. |
| `Import` | `WImport` | `readData` |  | the data in a file as script values. |
| `ImportString` | `WImportString` | `parseData` |  | the data in a string. |
| `IntegerPart` | `WIntegerPart` | `truncate` | `truncate` | x rounded towards 0 (Mathematica `IntegerPart`). |
| `IntegerPartitions` | `WIntegerPartitions` | `integerPartitions` |  | all partitions of n into positive parts, each in decreasing order. |
| `Integrate` | `WIntegrate` | `integrate` | `integrate` | an antiderivative of f in x (no constant). |
| `InterpolatingPolynomial` | `WInterpolatingPolynomial` | `interpolatingPolynomial` | `interpolating_polynomial` | the polynomial of degree below n through the values at x = 1, ..., n. |
| `Intersection` | `WIntersection` | `intersection` |  | the sorted distinct elements common to all the lists. |
| `Inverse` | `WInverse` | `inverse` |  | the inverse of a square matrix of expressions (a list of rows). |
| `JacobiAmplitude` | `WJacobiAmplitude` | `jacobiAmplitude` | `jacobiAmplitude` | am(u\|m), the inverse of ellipticF in φ. |
| `JacobiCN` | `WJacobiCN` | `jacobiCN` | `jacobiCN` | cn(u\|m). |
| `JacobiDN` | `WJacobiDN` | `jacobiDN` | `jacobiDN` | dn(u\|m). |
| `JacobiSN` | `WJacobiSN` | `jacobiSN` | `jacobiSN` | the Jacobi elliptic function sn(u\|m). |
| `Join` | `WJoin` | `join` |  | the concatenation of the lists (any number, including none empty). |
| `Key` | `WKey` | `keyWrap` |  | k as one key in lookup (Mathematica Key[k]); a list k is not a list of keys. |
| `KeyExistsQ` | `WKeyExistsQ` | `keyExistsQ` |  | true when k is a key of a. |
| `KeySelect` | `WKeySelect` | `keySelect` |  | the association of the entries whose key satisfies crit. |
| `KeyValueMap` | `WKeyValueMap` | `keyValueMap` |  | the list {f(k1, v1), f(k2, v2), ...}. |
| `Keys` | `WKeys` | `keys` |  | the keys of an association (or of a list of rules), in order. |
| `KroneckerDelta` | `WKroneckerDelta` | `delta` |  | the Kronecker delta of two integers: 1 if equal, else 0. |
| `LCM` | `WLCM` | `lcm` |  | the least common multiple of integers or rationals. |
| `Last` | `WLast` | `last` |  | the last element of list (or the last term or factor of a sum or product). |
| `LatticeReduce` | `WLatticeReduce` | `latticeReduce` | `lattice_reduce` | FLINT LLL reduction of an integer row lattice. |
| `LeafCount` | `WLeafCount` | `leafCount` | `leaf_count` | the number of atoms and heads of the FullForm of e. |
| `Length` | `WLength` | `length` |  | the number of elements of a list, or of arguments of an expression (0 for an atom). |
| `LengthWhile` | `WLengthWhile` | `lengthWhile` |  | the length of the initial run of elements satisfying crit. |
| `Limit` | `WLimit` | `lim` |  | the limit of f as x approaches a, by `lim[x -> a](f)`. |
| `LinearSolve` | `WLinearSolve` | `linearSolve` | `linear_solve` | solves A X=B over the exact coefficient field. |
| `LinearSystemSeries` | `WLinearSystemSeries` | `linearSystemSeries` |  | A complete canonical local Frobenius basis mapped to system coordinates. |
| `LinearSystemValue` | `WLinearSystemValue` | `linearSystemValue` |  | A reusable solution selected by exact initial or linear boundary data. |
| `ListLinePlot` | `WListLinePlot` | `listPlot` |  | the points, drawn by `listPlot`. |
| `ListPlot` | `WListPlot` | `listPlot` |  | scatter plot of the points. |
| `Log` | `WLog` | `log` | `log` | the natural logarithm (principal branch, cut along (−∞, 0]). |
| `LogIntegral` | `WLogIntegral` | `logIntegral` | `logIntegral` | the logarithmic integral li(z) = Ei(log z) = PV∫₀ᶻ dt/log t. |
| `Lookup` | `WLookup` | `lookup` |  | the value of key in the association a (Missing["KeyAbsent", key] if absent). |
| `MapAt` | `WMapAt` | `mapAt` |  | list with f applied to its k-th element (negative k counts from the end). |
| `MapThread` | `WMapThread` | `mapThread` |  | the list {f(l1[1], l2[1], ...), f(l1[2], l2[2], ...), ...}. |
| `MatchQ` | `WMatchQ` | `matchQ` |  | true when expr matches pattern. |
| `MatrixExp` | `WMatrixExp` | `matrixExp` | `matrix_exp` | the exact matrix exponential of a square matrix whose characteristic polynomial factors into linear and quadratic factors. |
| `MatrixForm` | `WMatrixForm` | `=` |  | binds a value (immutable; a rebinding replaces the name). |
| `MatrixPower` | `WMatrixPower` | `matrixPower` | `matrix_power` | exact integer powers by repeated squaring. |
| `MatrixRank` | `WMatrixRank` | `matrixRank` | `matrix_rank` | exact generic rank, with sufficient exceptional-parameter exclusions. |
| `Max` | `WMax` | `max` | `max` | the greatest. |
| `MemberQ` | `WMemberQ` | `memberQ` |  | true when x equals one of the elements of list. |
| `Min` | `WMin` | `min` | `min` | the least of real values. |
| `Mod` | `WMod` | `mod` |  | a modulo b for integers or rationals, with the sign of b (floor convention). |
| `Most` | `WMost` | `most` |  | list without its last element. |
| `N` | `WN` | `N` |  | e as a certified numerical enclosure with 20 digits (symbolic parts stay exact). |
| `NDSolve` | `WNDSolve` | `ndsolve` | `ndsolve` | Lower higher-order IVP equations and integrate the resulting state system. |
| `NDSolveValue` | `WNDSolveValue` | `ndsolveValue` |  | Lower higher-order IVP equations and integrate the resulting state system. |
| `NIntegrate` | `WNIntegrate` | `nintegrate` | `nintegrate` | Integrate an expression, NumericFunction, interpolant or ODE solution and return QuadratureResult. |
| `NSolve` | `WNSolve` | `nsolve` |  | the solutions of solve(eqs, vars) with numerical values (20 digits). |
| `Nest` | `WNest` | `nest` |  | f applied n times to x. |
| `NestList` | `WNestList` | `nestList` |  | the list {x, f(x), f(f(x)), ..., f^n(x)} of n + 1 iterates. |
| `Normal` | `WNormal` | `normal` | `normal` | materializes packed matrices and sparse arrays, or removes a series O term. |
| `NullSpace` | `WNullSpace` | `nullSpace` | `null_space` | rows forming a deterministic exact right-nullspace basis. |
| `Numerator` | `WNumerator` | `numerator` | `numerator` | the numerator of the canonical rational form, with integer coefficients. |
| `NumericQ` | `WNumericQ` | `numericQ` |  | Script predicate for values that can be evaluated numerically. |
| `O` | `WO` | `bigO` |  | the zero series O(x^n) (Mathematica O[x]^n); adding it truncates a series. |
| `OddQ` | `WOddQ` | `oddQ` |  | true if n is an odd integer; false for any non-number. |
| `Outer` | `WOuter` | `outer` |  | the matrix {{f(a, b) for b in l2} for a in l1}. |
| `PadLeft` | `WPadLeft` | `padLeft` |  | list padded with 0 on the left (or cut, keeping the last n elements) to length n. |
| `PadRight` | `WPadRight` | `padRight` |  | list padded with 0 on the right (or cut, keeping the first n elements) to length n. |
| `ParametricPlot` | `WParametricPlot` | `parametricPlot` |  | the plane curve (fx(t), fy(t)). |
| `Partition` | `WPartition` | `partition` |  | the consecutive non-overlapping sublists of length n (an incomplete tail is dropped). |
| `Permutations` | `WPermutations` | `permutations` |  | all distinct orderings of list, in lexicographic order of positions. |
| `Piecewise` | `WPiecewise` | `piecewise` | `piecewise` | the first value whose condition holds, else the default. |
| `Plot` | `WPlot` | `plot` | `plot` | the curve y = f(x) over [a, b], as a figure. |
| `Plot3D` | `WPlot3D` | `plot3d` |  | the surface z = f(x, y) over the rectangle. |
| `Pochhammer` | `WPochhammer` | `pochhammer` |  | the rising factorial a (a + 1) ... (a + n - 1); for a negative integer n, 1/((a - \|n\|) ... (a - 1)). |
| `PolyGamma` | `WPolyGamma` | `polygamma` | `polygamma` | the polygamma function ψ⁽ᵐ⁾(z) = dᵐ⁺¹ log Γ(z)/dzᵐ⁺¹; polygamma(0, z) is the digamma ψ(z). |
| `PolyLog` | `WPolyLog` | `polyLog` | `polyLog` | the polylogarithm Li_s(z) = Σ_{k≥1} zᵏ/kˢ, order first; polyLog(2, z) is the dilogarithm. |
| `Position` | `WPosition` | `position` |  | the list of the positions {k1, k2, ...} of the parts of expr that match p (a value or a pattern), at every level. |
| `PowerExpand` | `WPowerExpand` | `powerExpand` | `power_expand` | (x y)^p → x^p y^p, (x^a)^p → x^(a p), log(x y) → log x + log y: identities valid for positive quantities. |
| `PowerMod` | `WPowerMod` | `powerMod` | `power_mod` | a^b mod m, m positive; negative b uses the inverse. |
| `Prepend` | `WPrepend` | `prepend` |  | list with x added as a first element. |
| `Product` | `WProduct` | `product` |  | the product of e for k = a, ..., b. |
| `ProductLog` | `WProductLog` | `productLog` | `product_log` | the principal Lambert W function W_0(z). |
| `Quotient` | `WQuotient` | `quotient` |  | the floor of a/b for integers or rationals. |
| `Range` | `WRange` | `range` |  | the list {1, 2, ..., n}. |
| `Rationalize` | `WRationalize` | `rationalize` |  | a rational p/q with \|x - p/q\| < 10^-4/q^2 if one exists, else x unchanged. |
| `Re` | `WRe` | `mmaRe` |  | creates an immediate converted rule. |
| `Reap` | `WReap` | `reap` |  | list(value of e, list(list(sown values))), the values passed to sow(x) while e ran. |
| `Refine` | `WRefine` | `refine` | `refine` | applies domain-proved identities without requiring a shorter result. |
| `ReplacePart` | `WReplacePart` | `replacePart` |  | l with its part i replaced (i an index, {i, j} or {{i, j}, ...}). |
| `Residue` | `WResidue` | `residue` |  | the residue of f at x = x0: the coefficient of (x - x0)^-1 in its Laurent series. |
| `Rest` | `WRest` | `rest` |  | list without its first element. |
| `Reverse` | `WReverse` | `reverse` |  | list in reverse order. |
| `Riffle` | `WRiffle` | `riffle` |  | list with x inserted between consecutive elements. |
| `RotateLeft` | `WRotateLeft` | `rotateLeft` |  | l cycled one place left. |
| `RotateRight` | `WRotateRight` | `rotateRight` |  | l cycled one place right. |
| `Round` | `WRound` | `round` | `round` | the nearest integer, ties to even: round(5/2) = 2 (as Mathematica's `Round`). |
| `RowReduce` | `WRowReduce` | `rowReduce` | `row_reduce` | exact reduced row-echelon form with generic domain information. |
| `Sec` | `WSec` | `sec` | `sec` | the secant 1/cos(z). |
| `Sech` | `WSech` | `sech` | `sech` | the hyperbolic secant 1/cosh(z). |
| `Series` | `WSeries` | `series` | `series` | the series of f at x = a with the terms of exponent ≤ n (Mathematica's `Series[f, {x, a, n}]`). |
| `SeriesCoefficient` | `WSeriesCoefficient` | `seriesCoefficientAt` |  | the coefficient of (x - x0)^n in the truncated series s. |
| `Show` | `WShow` | `overlayPlot` |  | one figure with the curves of all in a single coordinate system. |
| `Sign` | `WSign` | `sign` | `sign` | −1, 0 or 1 for real x (not the phase of a complex number). |
| `Signature` | `WSignature` | `signature` |  | the sign (+1, -1 or 0) of a list of integers read as a permutation. |
| `Simplify` | `WSimplify` | `simplify` | `simplify` | the simplest equal form found by a deterministic best-first search over exact moves at any subexpression. |
| `Sin` | `WSin` | `sin` | `sin` | the sine function. |
| `SinIntegral` | `WSinIntegral` | `sinIntegral` | `sinIntegral` | the sine integral Si(z) = ∫₀ᶻ sin(t)/t dt (entire). |
| `Sinh` | `WSinh` | `sinh` | `sinh` | the hyperbolic sine. |
| `SinhIntegral` | `WSinhIntegral` | `sinhIntegral` | `sinhIntegral` | the hyperbolic sine and cosine integrals Shi, Chi. |
| `Solve` | `WSolve` | `solve` | `solve` | the solutions of a zero-dimensional polynomial system with rational coefficients, as a `Solutions` object. |
| `Sort` | `WSort` | `sort` |  | list in canonical order: numbers by value, then everything else by printed form. |
| `Sow` | `WSow` | `sow` |  | records x in the innermost enclosing `reap` and returns x. |
| `Span` | `WSpan` | `span` |  | the parts i through j, for use as an index in `part`. |
| `SparseArray` | `WSparseArray` | `sparseArray` |  | an immutable zero-default exact sparse array. |
| `Sqrt` | `WSqrt` | `sqrt` | `sqrt` | the principal square root z^(1/2) (a power, not a function head). |
| `StieltjesGamma` | `WStieltjesGamma` | `stieltjesGamma` | `stieltjes_gamma` | the Stieltjes constant γ_n, the coefficients of the Laurent series ζ(s) = 1/(s − 1) + Σ (−1)^n γ_n (s − 1)^n / n!. |
| `StringJoin` | `WStringJoin` | `stringJoin` |  | the concatenation of its arguments written as text. |
| `StringLength` | `WStringLength` | `stringLength` |  | the number of characters of the string s. |
| `StringReplace` | `WStringReplace` | `stringReplace` |  | s with every occurrence of the text a replaced by b. |
| `StringRiffle` | `WStringRiffle` | `stringRiffle` |  | the elements of list joined with a space. |
| `Subsets` | `WSubsets` | `subsets` |  | all sublists (in position order), from the empty one to the whole list. |
| `Sum` | `WSum` | `sum` |  | the sum of e for k = a, ..., b. |
| `Take` | `WTake` | `take` |  | the first n elements of list. |
| `TakeWhile` | `WTakeWhile` | `takeWhile` |  | the longest initial run of elements satisfying crit. |
| `Tan` | `WTan` | `tan` | `tan` | the tangent function. |
| `Tanh` | `WTanh` | `tanh` | `tanh` | the hyperbolic tangent. |
| `Thread` | `WThread` | `thread` |  | f threaded over its list arguments: {f(l1[1], l2[1], ...), ...}; non-list arguments repeat. |
| `Timing` | `WTiming` | `timed` |  | {seconds, value of e} (wall-clock). |
| `ToString` | `WToString` | `toString` |  | the text of an expression or list, as printed in a script. |
| `Together` | `WTogether` | `together` | `together` | the canonical rational form: one fraction, numerator and denominator coprime over Q(i). |
| `Total` | `WTotal` | `total` |  | the sum of the elements of list (0 for the empty list). |
| `Tr` | `WTr` | `trace` |  | the sum of the diagonal entries of a square matrix. |
| `Transpose` | `WTranspose` | `transpose` |  | the transposed matrix; rows of a rectangular matrix become columns. |
| `TrigExpand` | `WTrigExpand` | `trigExpand` | `trig_expand` | sin, cos and tan of sums and integer multiples written through sin and cos of the atoms. |
| `TrigReduce` | `WTrigReduce` | `trigReduce` | `trig_reduce` | products and powers of sin and cos written as sums of sin and cos of multiple angles. |
| `TrigToExp` | `WTrigToExp` | `trigToExp` | `trig_to_exp` | sin, cos, tan, sec, csc, cot and their hyperbolic versions written through exp. |
| `TrueQ` | `WTrueQ` | `trueQ` |  | true when e is provably true; an undecided equation or a symbol is false. |
| `Tuples` | `WTuples` | `tuples` |  | all lists of n elements chosen from list with repetition, in lexicographic order. |
| `Union` | `WUnion` | `union` |  | the sorted list of the distinct elements occurring in any of the lists. |
| `UnitStep` | `WUnitStep` | `unitStep` | `unitStep` | 0 for x < 0 and 1 for x ≥ 0 (unitStep(0) = 1, as Mathematica's `UnitStep`). |
| `UnitVector` | `WUnitVector` | `unitVector` |  | the n-vector with 1 at position k. |
| `UnsameQ` | `WUnsameQ` | `!=` |  | binds a value (immutable; a rebinding replaces the name). |
| `Values` | `WValues` | `values` |  | the values of an association (or of a list of rules), in order. |
| `Variables` | `WVariables` | `variables` |  | the list of free symbols of e, sorted by name. |
| `WhittakerW` | `WWhittakerW` | `whittakerW` | `whittaker_w` | Principal Whittaker W via exp(-z/2)*z^(m+1/2)*U(m-k+1/2,1+2*m,z). |
| `Zeta` | `WZeta` | `zeta` | `zeta` | the Riemann zeta function ζ(s). |
