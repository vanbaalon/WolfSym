#!/usr/bin/env wolframscript
(* Live checks of the single-valued polylogarithm wrappers with a symbolic letter, of failures in arguments and of qualified
   names: wolframscript -file tests/mathematica/ws_svg.wls   (one line per check, exits 1 on failure). The package is loaded
   with a local $ContextPath, so WolfSymb` is not visible here. *)
Block[{$ContextPath}, Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "mathematica", "WolfSymb.wl"}]]];
$fails = 0;
check[name_, got_, want_] := If[got === want, Print["ok   ", name], $fails++; Print["FAIL ", name, ": ", InputForm[got], " != ", InputForm[want]]];
sv = WolfSymb`SVG; w = WolfSymb`SVHPL;
f = (sv[{0}, z] + sv[{z}, u] - sv[{0}, u]) sv[{0}, u]/((u - 1) Conjugate[u]);
i = WolfSymb`WSSVGPlaneIntegral[f, u];
check["not on the path", MemberQ[$ContextPath, "WolfSymb`"], False];
check["plane integral", i, sv[{0, 1, z/(z - 1)}, 1] - sv[{z/(z - 1), 1, 1}, 1] - 2 Zeta[3]];
check["external point", WolfSymb`WSSVGPlaneIntegralSV[f, u, z], sv[{1, 0, 0}, z]];
check["fibration", WolfSymb`WSSVGFibration[i, z], sv[{1, 0, 0}, z]];
check["WSSVReduce", WolfSymb`WSSVReduce[i, z], -w[{1, 0, 0}, z]];
e = WolfSymb`WSSVGExpand[i];
check["expand", FreeQ[e, sv], True];
check["cutoff", WolfSymb`WSSVGPlaneIntegral[1/(z Conjugate[z]), z, "Regularization" -> "LogCutoff", "Coefficients" -> True], {0, -4}];
check["value at the letter", FreeQ[WolfSymb`WSSVGSeries[sv[{0, 1, z}, u], {u, z, 0}, "Log" -> 0], sv[_, 1]], True];
check["string", WolfSymb`WolfSymb["WSSVGPlaneIntegralSV[(SVG[{0}, z] + SVG[{z}, u] - SVG[{0}, u]) SVG[{0}, u]/((u - 1) Conjugate[u]), u, z]"], sv[{1, 0, 0}, z]];
check["other strings", WolfSymb`WolfSymb["Expand[(1 + x)^2]"], 1 + 2 x + x^2];
bad = Failure["Test", <|"Message" -> "first"|>];
check["failure", Check[{WolfSymb`WSSVGExpand[bad], WolfSymb`WSFibrationBasis[bad + 1, {z}], WolfSymb`WSSVReduce[2 bad, z], WolfSymb`WTogether[bad],
  WolfSymb`WSExpand[bad]}, "messages"], Table[bad, 5]];
check["held code", WolfSymb`WolfSymb[1 + 1], 2];
WolfSymb`WolfSymbStop[];
Print[If[$fails == 0, "all passed", ToString[$fails] <> " failed"]];
Exit[If[$fails == 0, 0, 1]];
