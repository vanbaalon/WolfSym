(* ::Package:: *)
(* WolfSymb for Mathematica.

   Get["/path/to/WolfSymb/mathematica/WolfSymb.wl"]

   WIntegrate[x^2, {x, 0, 1}]                        1/3
   WSimplify[Sqrt[x^2], Assumptions -> x > 0]          x
   WSum[1/k^2, {k, 1, Infinity}]                       Pi^2/6
   WPlot[Sin[x], {x, 0, 2 Pi}]                         an offline WolfSymb figure
   WolfSymb[f[x_] := x^3; D[f[y], y]]                  any expression, evaluated by WolfSymb
   WolfSymbHelp["Integrate"]                           the WolfSymb usage card

   Every W-function is the Mathematica function of that name computed by WolfSymb: the arguments are
   evaluated by Mathematica as usual, the call is translated to WolfSymb (the Mathematica-to-.ws
   converter), evaluated in one persistent WolfSymb session and read back. WolfSymbFunctions[] lists them.
   Errors arrive as WolfSymb::err messages with the WolfSymb code, a hint and suggestions.

   The session runs `python -m wolfsymb mathematica-server`; $WolfSymbPython is the Python of a WolfSymb
   installation (default: .venv/bin/python next to this package, else python3).

   The LibraryLink functions WSSeries, WSLimit, WSTogether, WSCancel, WSFactor, WSExpand, WSD and
   WolfSymbRun call the C++ kernel directly (library WolfSymbLink, CMake preset librarylink). *)

BeginPackage["WolfSymb`"];

WolfSymb::usage = "WolfSymb[expr] evaluates expr (held, Mathematica syntax) in the WolfSymb session; WolfSymb[\"text\"] evaluates InputForm text.";
WolfSymbHelp::usage = "WolfSymbHelp[\"name\"] is the WolfSymb usage card of a function (Mathematica or WolfSymb name); WolfSymbHelp[\"name\", True] the full page.";
WolfSymbFunctions::usage = "WolfSymbFunctions[] lists the W-functions as {Mathematica name, WolfSymb name} pairs.";
WolfSymbStart::usage = "WolfSymbStart[] starts the WolfSymb session (done automatically); WolfSymbStart[python] uses that Python.";
WolfSymbStop::usage = "WolfSymbStop[] ends the WolfSymb session (definitions made in it are lost).";
$WolfSymbPython::usage = "The Python executable of the WolfSymb installation used by the session.";
WolfSymb::err = "WolfSymb `1`: `2`";
WolfSymb::hint = "hint: `1`";
WolfSymb::dym = "did you mean `1`?";
WolfSymb::msg = "WolfSymb message `1`: `2`";
WolfSymb::nostart = "The WolfSymb session could not start with `1`: `2`";

WolfSymbEtaSmallU::usage = "WolfSymbEtaSmallU[{s1,...,sk}, m, n] is the list of Taylor coefficients [u^0..u^n] of eta(u + I m, s1..sk) = Sum_{n1>...>nk>=0} Prod (u + I n_j + I m)^-s_j (s1 on the largest index; words starting with 1 are regularised by dropping Log[N]). MZVs are reduced to the Data Mine basis and appear as Zeta[k], Pi^(2k) and MZV[s1,...,sk]. A total weight Total[word]+n whose reduction tables are not cached yet (weights 10 to 20 are built once per machine and take long), or above 20, is refused with E_ETA_WEIGHT.";
WolfSymbEtaSmallUBatch::usage = "WolfSymbEtaSmallUBatch[{{{s1,...}, m, n}, ...}] computes multiple small-u Taylor expansions in a single C++ request.";
WolfSymbEtaLargeU::usage = "WolfSymbEtaLargeU[{s1,...,sk}, n] is the large-u series of eta(u, s1..sk) through u^-n (Euler-Maclaurin / Boole), as Normal + O[u, Infinity]-style truncation; Log[u] appears for words starting with 1.";
WolfSymbEtaN::usage = "WolfSymbEtaN[words, pts, digits:30] evaluates eta(u, s1..sk) at complex points pts to digits precision using parallel C++ Arb ball arithmetic.";
WolfSymbEtaCanonical::usage = "WolfSymbEtaCanonical[expr, u:Global`u] canonicalizes an expression in u and Eta[u + shift, s1,...] using the C++ EtaAlgebra engine.";
WolfSymbEtaShift::usage = "WolfSymbEtaShift[expr, delta, u:Global`u] shifts u -> u + delta and canonicalizes in C++ EtaAlgebra.";
WolfSymbEtaDiff::usage = "WolfSymbEtaDiff[expr, n:1, u:Global`u] differentiates n times with respect to u in C++ EtaAlgebra.";
WolfSymbEtaSigma::usage = "WolfSymbEtaSigma[expr, convention:\"QSCWeakCoupling\", u:Global`u] applies the finite-difference inverse Sigma in C++ EtaAlgebra.";
WolfSymbEtaAnalyticSplit::usage = "WolfSymbEtaAnalyticSplit[expr, lineIm:0, u:Global`u] splits expr(u) = {fPlus(u), fMinus(u)} relative to Im[u] == lineIm in C++ EtaAlgebra.";
WolfSymbEtaHalfShiftR::usage = "WolfSymbEtaHalfShiftR[expr, lineIm:0, u:Global`u] applies the continuum NA shift-ladder operator (R f)(u) = fPlus(u + I/2) + fMinus(u - I/2) in C++ EtaAlgebra.";
WolfSymbZetaReduce::usage = "WolfSymbZetaReduce[{{s1,...},...}] reduces each multiple zeta value zeta(s1,...) (n1>...>nk>=1) to the Data Mine basis; a single word {s1,...} is also accepted.";
WolfSymbZetaBasis::usage = "WolfSymbZetaBasis[w] is the list of irreducible multiple zeta values {s1,...,sk} of weight at most w (w <= 20) used by WolfSymbZetaReduce (Data Mine basis, s1 on the largest summation index).";
WolfSymbEtaReflect::usage = "WolfSymbEtaReflect[{s1,...,sk}, form:\"minus_u\"] rewrites eta[u, s1,...,sk] = Sum_{n1>...>nk>=0} Prod (u + I n_j)^-s_j (WolfSymb order: s1 on the LARGEST index; the Konishi solver's KonishiEta[{a1..ak},u] is eta[u, ak..a1]) as a linear combination of eta[-u, w] (form \"minus_u\", with powers of 1/u) or eta[I - u, w] (form \"minus_u_plus_i\", no powers of 1/u), times etaPeriodic[k, u] (k >= 1, at most one factor per term) with MZV coefficients (Zeta, Pi, MZV[...], EulerGamma for the regularised Zeta[1]). etaPeriodic[k, u] = Sum_{n in Integers} (u + I n)^-k = ((-1)^(k-1)/(k-1)!) D[Pi Coth[Pi u], {u, k-1}] (principal value at k = 1) is an inert head; KonishiPeriodic[k, u] is the same function. Words starting with 1 use the eta regularisation (Log[N] dropped, eta[u, 1] = I PolyGamma[-I u]). Depth one: eta[u, k] + (-1)^k eta[-u, k] == etaPeriodic[k, u] + u^-k. Total weights whose MZV tables are not cached, or above 20, are refused with E_ETA_WEIGHT.";
WolfSymbRun::usage = "WolfSymbRun[expr] evaluates expr (Series, Limit, Expand, Together, Cancel, Factor, D, N, Normal, SeriesCoefficient) in the WolfSymb C++ kernel through LibraryLink; WolfSymbRun[\"text\"] sends InputForm text.";
WSSeries::usage = "WSSeries[f, {x, x0, n}] is Series computed by the WolfSymb C++ kernel (LibraryLink).";
WSLimit::usage = "WSLimit[f, x -> x0] is Limit computed by the WolfSymb C++ kernel (LibraryLink).";
WSTogether::usage = "WSTogether[e]: Together by the WolfSymb C++ kernel (LibraryLink).";
WSCancel::usage = "WSCancel[e]: Cancel by the WolfSymb C++ kernel (LibraryLink).";
WSFactor::usage = "WSFactor[e]: Factor by the WolfSymb C++ kernel (over Q, or Q(i) for non-real coefficients).";
WSExpand::usage = "WSExpand[e]: Expand by the WolfSymb C++ kernel (LibraryLink).";
WSD::usage = "WSD[f, x] or WSD[f, {x, n}]: derivatives by the WolfSymb C++ kernel (LibraryLink).";
WolfSymbVersion::usage = "WolfSymbVersion[] is the version of the loaded WolfSymb library (LibraryLink).";
$WolfSymbLibrary::usage = "Path of the WolfSymb LibraryLink library.";

Begin["`Private`"];

(* BEGIN GENERATED W-FUNCTIONS (tools/make_mathematica_package.py) *)
$wfunctions = {{"Abs", "abs"}, {"Accumulate", "accumulate"}, {"AiryAi", "airyAi"},
  {"AiryAiPrime", "airyAiPrime"}, {"AiryBi", "airyBi"}, {"AiryBiPrime", "airyBiPrime"}, {"Apart", "apart"},
  {"AppellF1", "appellF1"}, {"AppellF2", "appellF2"}, {"AppellF3", "appellF3"}, {"AppellF4", "appellF4"},
  {"Append", "append"}, {"ArcCos", "acos"}, {"ArcCosh", "acosh"}, {"ArcCot", "atan"}, {"ArcSin", "asin"},
  {"ArcSinh", "asinh"}, {"ArcTan", "atan2"}, {"ArcTanh", "atanh"}, {"Arg", "arg"}, {"Array", "array"},
  {"ArrayFlatten", "arrayFlatten"}, {"BarnesG", "barnesG"}, {"BesselI", "besselI"}, {"BesselJ", "besselJ"},
  {"BesselK", "besselK"}, {"BesselY", "besselY"}, {"Binomial", "binomial"}, {"Cancel", "cancel"},
  {"CarlsonRC", "carlsonRC"}, {"CarlsonRD", "carlsonRD"}, {"CarlsonRF", "carlsonRF"},
  {"CarlsonRG", "carlsonRG"}, {"CarlsonRJ", "carlsonRJ"}, {"Cases", "cases"}, {"Ceiling", "ceiling"},
  {"ChebyshevT", "chebyshevT"}, {"ChebyshevU", "chebyshevU"}, {"Chop", "chop"}, {"Clip", "clip"},
  {"Coefficient", "coefficient"}, {"CoefficientArrays", "coefficientArrays"},
  {"CoefficientList", "coefficientList"}, {"Collect", "collect"}, {"Complement", "complement"},
  {"ComplexExpand", "complexExpand"}, {"Conjugate", "mmaConjugate"}, {"ConstantArray", "constantArray"},
  {"ContourPlot", "contourPlot"}, {"Cos", "cos"}, {"CosIntegral", "cosIntegral"}, {"Cosh", "cosh"},
  {"CoshIntegral", "coshIntegral"}, {"Cot", "cot"}, {"Coth", "coth"}, {"Count", "count"}, {"Csc", "csc"},
  {"Csch", "csch"}, {"D", "diff"}, {"DSolve", "dsolve"}, {"Delete", "delete"},
  {"DeleteCases", "deleteCases"}, {"DeleteDuplicates", "deleteDuplicates"}, {"Denominator", "denominator"},
  {"DensityPlot", "densityPlot"}, {"Det", "det"}, {"DiagonalMatrix", "diagonalMatrix"},
  {"Differences", "differences"}, {"Dimensions", "dimensions"}, {"Dot", "dot"}, {"Drop", "drop"},
  {"Eigensystem", "eigensystem"}, {"Eigenvalues", "eigenvalues"}, {"Eigenvectors", "eigenvectors"},
  {"Eliminate", "eliminate"}, {"EllipticE", "ellipticE"}, {"EllipticF", "ellipticF"},
  {"EllipticK", "ellipticK"}, {"EllipticPi", "ellipticPi"}, {"EllipticTheta", "ellipticTheta"},
  {"Erf", "erf"}, {"Erfc", "erfc"}, {"Erfi", "erfi"}, {"EvenQ", "evenQ"}, {"Exp", "exp"},
  {"ExpIntegralE", "expIntegralE"}, {"ExpIntegralEi", "expIntegralEi"}, {"ExpToTrig", "expToTrig"},
  {"Expand", "expand"}, {"ExpandAll", "expand"}, {"ExpandNumerator", "expandNumerator"},
  {"Exponent", "exponent"}, {"Factor", "factor"}, {"Factorial", "factorial"}, {"FindMaximum", "findMaximum"},
  {"FindMinimum", "findMinimum"}, {"FindRoot", "findRoot"}, {"First", "first"}, {"Flatten", "flatten"},
  {"Floor", "floor"}, {"Fold", "fold"}, {"FractionalPart", "fractionalPart"}, {"FreeQ", "freeQ"},
  {"FresnelC", "fresnelC"}, {"FresnelS", "fresnelS"}, {"FullSimplify", "fullSimplify"},
  {"FunctionExpand", "functionExpand"}, {"GCD", "gcd"}, {"Gamma", "gamma"}, {"GegenbauerC", "gegenbauerC"},
  {"GraphicsGrid", "gridPlot"}, {"GroebnerBasis", "groebnerBasis"}, {"HarmonicNumber", "harmonicNumber"},
  {"HurwitzZeta", "hurwitzZeta"}, {"Hypergeometric0F1", "hypergeometric0F1"},
  {"Hypergeometric0F1Regularized", "hypergeometric0F1Regularized"},
  {"Hypergeometric1F1", "hypergeometric1F1"},
  {"Hypergeometric1F1Regularized", "hypergeometric1F1Regularized"},
  {"Hypergeometric2F1", "hypergeometric2F1"},
  {"Hypergeometric2F1Regularized", "hypergeometric2F1Regularized"},
  {"HypergeometricPFQ", "hypergeometricPFQ"},
  {"HypergeometricPFQRegularized", "hypergeometricPFQRegularized"}, {"HypergeometricU", "hypergeometricU"},
  {"IdentityMatrix", "identity"}, {"Im", "mmaIm"}, {"IntegerPart", "truncate"},
  {"IntegerPartitions", "integerPartitions"}, {"Integrate", "integrate"}, {"Intersection", "intersection"},
  {"Inverse", "inverse"}, {"JacobiAmplitude", "jacobiAmplitude"}, {"JacobiCN", "jacobiCN"},
  {"JacobiDN", "jacobiDN"}, {"JacobiSN", "jacobiSN"}, {"Join", "join"}, {"KroneckerDelta", "delta"},
  {"LCM", "lcm"}, {"Last", "last"}, {"LatticeReduce", "latticeReduce"}, {"Length", "length"},
  {"Limit", "lim"}, {"LinearSolve", "linearSolve"}, {"LinearSystemSeries", "linearSystemSeries"},
  {"LinearSystemValue", "linearSystemValue"}, {"ListLinePlot", "listPlot"}, {"ListPlot", "listPlot"},
  {"Log", "log"}, {"LogIntegral", "logIntegral"}, {"MapAt", "mapAt"}, {"MapThread", "mapThread"},
  {"MatchQ", "matchQ"}, {"MatrixExp", "matrixExp"}, {"MatrixForm", "="}, {"MatrixPower", "matrixPower"},
  {"MatrixRank", "matrixRank"}, {"Max", "max"}, {"MemberQ", "memberQ"}, {"Min", "min"}, {"Mod", "mod"},
  {"Most", "most"}, {"N", "N"}, {"NDSolve", "ndsolve"}, {"NDSolveValue", "ndsolveValue"},
  {"NIntegrate", "nintegrate"}, {"NSolve", "nsolve"}, {"Nest", "nest"}, {"NestList", "nestList"},
  {"Normal", "normal"}, {"NullSpace", "nullSpace"}, {"Numerator", "numerator"}, {"NumericQ", "numericQ"},
  {"OddQ", "oddQ"}, {"Outer", "outer"}, {"PadLeft", "padLeft"}, {"PadRight", "padRight"},
  {"ParametricPlot", "parametricPlot"}, {"Partition", "partition"}, {"Permutations", "permutations"},
  {"Piecewise", "piecewise"}, {"Plot", "plot"}, {"Plot3D", "plot3d"}, {"Pochhammer", "pochhammer"},
  {"PolyGamma", "polygamma"}, {"PolyLog", "polyLog"}, {"Position", "position"},
  {"PowerExpand", "powerExpand"}, {"Prepend", "prepend"}, {"Product", "product"}, {"Quotient", "quotient"},
  {"Range", "range"}, {"Rationalize", "rationalize"}, {"Re", "mmaRe"}, {"Reap", "reap"},
  {"Refine", "refine"}, {"Residue", "residue"}, {"Rest", "rest"}, {"Reverse", "reverse"},
  {"Riffle", "riffle"}, {"Round", "round"}, {"RowReduce", "rowReduce"}, {"Sec", "sec"}, {"Sech", "sech"},
  {"Series", "series"}, {"SeriesCoefficient", "seriesCoefficient"}, {"Show", "overlayPlot"},
  {"Sign", "sign"}, {"Signature", "signature"}, {"Simplify", "simplify"}, {"Sin", "sin"},
  {"SinIntegral", "sinIntegral"}, {"Sinh", "sinh"}, {"SinhIntegral", "sinhIntegral"}, {"Solve", "solve"},
  {"Sort", "sort"}, {"Sow", "sow"}, {"SparseArray", "sparseArray"}, {"Sqrt", "sqrt"},
  {"StieltjesGamma", "stieltjesGamma"}, {"StringJoin", "stringJoin"}, {"StringReplace", "stringReplace"},
  {"StringRiffle", "stringRiffle"}, {"Subsets", "subsets"}, {"Sum", "sum"}, {"Take", "take"}, {"Tan", "tan"},
  {"Tanh", "tanh"}, {"Thread", "thread"}, {"ToString", "toString"}, {"Together", "together"},
  {"Total", "total"}, {"Tr", "trace"}, {"Transpose", "transpose"}, {"TrigExpand", "trigExpand"},
  {"TrigReduce", "trigReduce"}, {"TrigToExp", "trigToExp"}, {"Tuples", "tuples"}, {"Union", "union"},
  {"UnitStep", "unitStep"}, {"Variables", "variables"}, {"WhittakerW", "whittakerW"}, {"Zeta", "zeta"}};
(* END GENERATED W-FUNCTIONS *)

$here = DirectoryName[$InputFileName];
Quiet@Get[FileNameJoin[{$here, "WolfViz.wl"}]];

If[!StringQ[$WolfSymbPython],
  $WolfSymbPython = SelectFirst[{ExpandFileName[FileNameJoin[{$here, "..", ".venv", "bin", "python"}]]}, FileExistsQ, "python3"]];
(* ExpandFileName resolves the ".." component: StartProcess of a path containing "mathematica/../.venv/bin/python" reports
   "Program not found" in a standalone kernel (wolframscript), although it works from the notebook front end. *)

$proc = None;
$id = 0;

running[] := MatchQ[$proc, _ProcessObject] && ProcessStatus[$proc] === "Running";

WolfSymbStart[python_String : $WolfSymbPython] := Module[{p, pong},
  If[running[], KillProcess[$proc]];
  $WolfSymbPython = python;
  p = Quiet@StartProcess[{python, "-m", "wolfsymb", "mathematica-server"}];
  If[!MatchQ[p, _ProcessObject], Message[WolfSymb::nostart, python, p]; Return[$Failed]];
  $proc = p;
  pong = request[<|"op" -> "ping"|>];
  If[!AssociationQ[pong] || !TrueQ[pong["ok"]],
    Message[WolfSymb::nostart, python, ReadString[ProcessConnection[p, "StandardError"], EndOfBuffer]];
    $proc = None; Return[$Failed]];
  pong["output"]];

etaCall[assoc_Association] := Module[{r = request[assoc]},
  If[!AssociationQ[r], Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; Return[$Failed]];
  If[TrueQ[r["ok"]], ToExpression[r["output"], InputForm],
    Message[WolfSymb::err, r["error"]["code"], r["error"]["message"]]; $Failed]];
WolfSymbEtaSmallU[word_List, m_Integer : 1, n_Integer] := etaCall[<|"op" -> "eta_small", "word" -> word, "shift" -> m, "order" -> n|>];
WolfSymbEtaSmallUBatch[items : {{_List, _Integer, _Integer} ..}] := etaCall[<|"op" -> "eta_small_batch", "items" -> items|>];
WolfSymbEtaLargeU[word_List, n_Integer] := etaCall[<|"op" -> "eta_large", "word" -> word, "order" -> n|>];
WolfSymbEtaN[words : {{___Integer} ..}, pts_List, digits_Integer : 30] :=
  etaCall[<|"op" -> "eta_eval", "words" -> words, "points" -> (ToString[#, InputForm] & /@ pts), "digits" -> digits|>];
WolfSymbEtaN[word : {___Integer}, pts_List, digits_Integer : 30] :=
  Module[{r = WolfSymbEtaN[{word}, pts, digits]}, If[ListQ[r], First[r], $Failed]];
WolfSymbEtaN[word : {___Integer}, pt : Except[_List], digits_Integer : 30] :=
  Module[{r = WolfSymbEtaN[{word}, {pt}, digits]}, If[ListQ[r], r[[1, 1]], $Failed]];
exprText[e_] := If[StringQ[e], e, ToString[e, InputForm]];
WolfSymbEtaCanonical[expr_, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_canonical", "expr" -> exprText[expr], "var" -> SymbolName[u]|>];
WolfSymbEtaShift[expr_, delta_, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_shift", "expr" -> exprText[expr], "delta" -> exprText[delta], "var" -> SymbolName[u]|>];
WolfSymbEtaDiff[expr_, n_Integer : 1, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_diff", "expr" -> exprText[expr], "n" -> n, "var" -> SymbolName[u]|>];
WolfSymbEtaSigma[expr_, convention_String : "QSCWeakCoupling", u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_sigma", "expr" -> exprText[expr], "convention" -> convention, "var" -> SymbolName[u]|>];
WolfSymbEtaAnalyticSplit[expr_, lineIm_ : 0, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_analytic_split", "expr" -> exprText[expr], "line_im" -> exprText[lineIm], "var" -> SymbolName[u]|>];
WolfSymbEtaHalfShiftR[expr_, lineIm_ : 0, u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_half_shift_R", "expr" -> exprText[expr], "line_im" -> exprText[lineIm], "var" -> SymbolName[u]|>];
WolfSymbZetaReduce[words : {__List}] := etaCall[<|"op" -> "zeta_reduce", "words" -> words|>];
WolfSymbZetaReduce[word : {__Integer}] := First[WolfSymbZetaReduce[{word}]];
WolfSymbZetaBasis[w_Integer] := etaCall[<|"op" -> "zeta_basis", "weight" -> w|>];
WolfSymbEtaReflect[word : {__Integer}, form_String : "minus_u", u_Symbol : Global`u] :=
  etaCall[<|"op" -> "eta_reflect", "word" -> word, "form" -> form, "var" -> SymbolName[u]|>];

WolfSymbStop[] := (If[running[], Quiet@WriteLine[$proc, "{\"op\": \"quit\"}"]; Pause[0.1]; KillProcess[$proc]]; $proc = None;);

request[assoc_Association] := Module[{line},
  If[!running[] && assoc["op"] =!= "ping", If[WolfSymbStart[] === $Failed, Return[$Failed]]];
  $id++;
  WriteLine[$proc, ExportString[Append[assoc, "id" -> $id], "RawJSON", "Compact" -> True]];
  line = ReadLine[$proc];
  If[!StringQ[line], $proc = None; Return[$Failed]];
  ImportString[line, "RawJSON"]];

(* Symbols that are not WolfSymb identifiers (Module variables x$123, other contexts) travel under
   temporary names and are mapped back. *)
validName[s_Symbol] := StringMatchQ[SymbolName[s], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &&
  MemberQ[{"Global`", $Context}, Context[s]];
rename[held_Hold] := Module[{syms, tmp},
  syms = DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" && !validName[s], {0, Infinity}, Heads -> True];
  tmp = Table[Symbol["Global`wsTmp" <> ToString[k] <> "z" <> ToString[$ModuleNumber]], {k, Length[syms]}];
  {held /. Thread[syms -> tmp], Thread[tmp -> syms]}];

report[r_Association] := (
  If[StringQ[r["printed"]] && r["printed"] =!= "", Print[r["printed"]]];
  Scan[Message[WolfSymb::msg, #["code"], #["message"]] &, Lookup[r, "messages", {}]]);

answer[r_, back_List] := Module[{e, v},
  If[!AssociationQ[r], Message[WolfSymb::err, "E_SESSION", "the WolfSymb session ended"]; Return[$Failed]];
  report[r];
  If[TrueQ[r["ok"]],
    v = ToExpression[r["output"], InputForm] /. back;
    Quiet[Remove @@ (ToString /@ back[[All, 1]])];
    v,
    e = r["error"];
    Message[WolfSymb::err, e["code"], First@StringSplit[e["message"], "\n"]];
    If[StringQ[Lookup[e, "hint", Null]], Message[WolfSymb::hint, e["hint"]]];
    If[Length[Lookup[e, "did_you_mean", {}]] > 0, Message[WolfSymb::dym, StringRiffle[e["did_you_mean"], " or "]]];
    $Failed]];

send[held_Hold] := Module[{h, back},
  {h, back} = rename[held];
  answer[request[<|"op" -> "eval", "input" -> StringTake[ToString[h, InputForm], {6, -2}]|>], back]];

SetAttributes[WolfSymb, HoldAll];
WolfSymb[s_String] := answer[request[<|"op" -> "eval", "input" -> s|>], {}];
WolfSymb[e_] := send[Hold[e]];

WolfSymbHelp[name_String, full_ : False] := Module[{r = request[<|"op" -> "help", "name" -> name, "full" -> TrueQ[full]|>]},
  If[AssociationQ[r] && TrueQ[r["ok"]], r["output"], Message[WolfSymb::err, "E_HELP", Lookup[Lookup[r, "error", <||>], "message", name]]; $Failed]];

WolfSymbFunctions[] := Select[$wfunctions, NameQ["System`" <> #[[1]]] &];

(* WIntegrate[args] is Integrate[args] computed by WolfSymb; the arguments are evaluated first. *)
Scan[
  With[{w = Symbol["WolfSymb`W" <> #[[1]]], m = Symbol["System`" <> #[[1]]], ws = #[[2]], name = #[[1]]},
    w[args___] := send[Hold[m[args]]];
    MessageName[w, "usage"] = "W" <> name <> "[...] is " <> name <> "[...] computed by WolfSymb (WolfSymb: " <> ws <>
      "). WolfSymbHelp[\"" <> name <> "\"] shows the WolfSymb card."] &,
  WolfSymbFunctions[]];

figure[dir_String] := If[NameQ["WolfViz`WolfVizFigure"], Symbol["WolfViz`WolfVizFigure"][dir],
  Hyperlink["WolfSymb figure", "file://" <> FileNameJoin[{dir, "figure.html"}]]];

(* ---------------------------------------------------------------- LibraryLink (C++ kernel) *)

If[!StringQ[$WolfSymbLibrary],
  $WolfSymbLibrary = SelectFirst[
    {FileNameJoin[{$here, "..", ".build", "native", "librarylink", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "..", ".build", "legacy", "build-rel", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "..", "build-rel", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}]},
    FileExistsQ, $Failed]];

run := run = LibraryFunctionLoad[$WolfSymbLibrary, "wolfsymb_run", {"UTF8String"}, "UTF8String"];
version := version = LibraryFunctionLoad[$WolfSymbLibrary, "wolfsymb_version", {}, "UTF8String"];

result[s_String, back_List : {}] := Module[{r = ToExpression[s, InputForm]},
  r = r /. back;
  Quiet[Remove @@ (ToString /@ back[[All, 1]])];
  If[MatchQ[r, $Failed["WolfSymb", _, _]], Message[WolfSymb::err, r[[2]], r[[3]]]; $Failed, r]];

lsend[held_Hold] := Module[{h, back}, {h, back} = rename[held];
  result[run[StringTake[ToString[h, InputForm], {6, -2}]], back]];

SetAttributes[WolfSymbRun, HoldAll];
WolfSymbRun[s_String] := result[run[s]];
WolfSymbRun[e_] := lsend[Hold[e]];

call[head_String, args__] := With[{h = Symbol[head]}, lsend[Hold[h[args]]]];

WSSeries[f_, spec_List] := call["Series", f, spec];
WSLimit[f_, rule_Rule, opts___] := call["Limit", f, rule, opts];
WSTogether[e_] := call["Together", e];
WSCancel[e_] := call["Cancel", e];
WSFactor[e_] := call["Factor", e];
WSExpand[e_] := call["Expand", e];
WSD[f_, spec_] := call["D", f, spec];
WolfSymbVersion[] := version[];

End[];
EndPackage[];
