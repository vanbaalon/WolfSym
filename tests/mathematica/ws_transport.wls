#!/usr/bin/env wolframscript
(* Live checks of the WXF transport of the bridge (data-io plan IO3) in a headless kernel:
   wolframscript -file tests/mathematica/ws_transport.wls   (one line per check, timings, exits 1 on failure) *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "mathematica", "WolfSymb.wl"}]];
$fails = 0;
check[name_, got_, want_] := If[got === want, Print["ok   ", name],
  $fails++; Print["FAIL ", name, ": ", Short[InputForm[got], 3], " != ", Short[InputForm[want], 3]]];

call[s_String] := WolfSymb[s];          (* WolfSymb holds its argument: pass the string's value *)
big = "Expand[(a + b + c + d + 1)^24]";
$WolfSymbTransport = "Text"; {tText, rText} = AbsoluteTiming[call[big]];
$WolfSymbTransport = "WXF"; {tWxf, rWxf} = AbsoluteTiming[call[big]];
$WolfSymbTransport = Automatic; {tAuto, rAuto} = AbsoluteTiming[call[big]];
check["wxf = text", rWxf, rText];
check["automatic = text", rAuto, rText];
check["wxf = Mathematica", rWxf, Expand[(a + b + c + d + 1)^24]];
check["terms", Length[rWxf], Binomial[28, 4]];
$WolfSymbTransport = "WXF";
check["small", WolfSymb["Integrate[x Sin[x], x]"], Sin[x] - x Cos[x]];
check["list rule", WolfSymb["{1, 2/3, x -> y, \"s\", True}"], {1, 2/3, x -> y, "s", True}];
check["equation", Sort[WolfSymb["Solve[x^2 == 4, x]"]], {{x -> -2}, {x -> 2}}];
check["contexts", Union[Context /@ Cases[WolfSymb["{u + v^2, f[w]}"], _Symbol, Infinity, Heads -> True]], {"Global`", "System`"}];
check["association", WolfSymb["<|\"a\" -> 1, \"b\" -> x^2|>"], <|"a" -> 1, "b" -> x^2|>];
$WolfSymbTransport = Automatic;
(* Import inside WolfSymb[...] reads with the session's readers (data-io plan IO2, IO3) *)
csv = FileNameJoin[{$TemporaryDirectory, "ws_transport.csv"}];
Export[csv, {{"n", "x"}, {1, 0.5}, {2, 2.25}}, "CSV"];
check["Import CSV", call["Import[\"" <> csv <> "\"]"], {{"n", "x"}, {1, 1/2}, {2, 9/4}}];
mtx = FileNameJoin[{$TemporaryDirectory, "ws_transport.mtx"}];
Export[mtx, SparseArray[{{1, 2} -> 3, {3, 1} -> -7}, {3, 3}], "MTX"];
check["Import MTX", Normal[call["Import[\"" <> mtx <> "\"]"]], Normal[Import[mtx]]];
Print["timing text ", tText, " s, wxf ", tWxf, " s, automatic ", tAuto, " s (", Length[rText], " terms)"];
WolfSymbStop[];
Exit[If[$fails > 0, 1, 0]];
