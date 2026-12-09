#!/usr/bin/env wolframscript
(* Live checks of the WS multiloop wrappers (symbols, coaction, HPLs, DEs, IBP, intersection numbers) in a headless
   kernel: wolframscript -file tests/mathematica/ws_multiloop.wls   (prints one line per check, exits 1 on failure) *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "mathematica", "WolfSymb.wl"}]];
$fails = 0;
check[name_, got_, want_] := If[TrueQ[Simplify[got == want]] || got === want,
  Print["ok   ", name], $fails++; Print["FAIL ", name, ": ", InputForm[got], " != ", InputForm[want]]];
num[e_] := First@Flatten[{e}];

check["symbol", WSSymbol[PolyLog[2, 1 - x]], -SB[x, 1 - x]];
check["integrable", WSIntegrableQ[SB[x, y] + SB[y, x]], True];
check["dimensions", WSIntegrableDimensions[{x, 1 - x, y, 1 - y, x + y, 1 - x - y}, 3], {6, 27, 109}];
check["last entries", WSIntegrableDimensions[{x, 1 - x}, 3, "LastEntries" -> {x}], {1, 2, 4}];
check["basis", WSIntegrableBasis[{x, 1 - x}, 2, "LastEntries" -> {x}], {SB[x, x], SB[1 - x, x]}];
check["extended Steinmann", Module[{u, v, w, a, b, c, L},
  u = yu (1 - yv) (1 - yw)/((1 - yu yv) (1 - yu yw)); v = yv (1 - yw) (1 - yu)/((1 - yv yw) (1 - yv yu));
  w = yw (1 - yu) (1 - yv)/((1 - yw yu) (1 - yw yv));
  {a, b, c} = Together[{u/(v w), v/(w u), w/(u v)}];
  L = Join[{a, b, c}, Together[{(1 - u)/u, (1 - v)/v, (1 - w)/w}], {yu, yv, yw}];
  WSIntegrableDimensions[L, 4, {a, b, c}, "Adjacency" -> Select[Tuples[{a, b, c}, 2], #[[1]] =!= #[[2]] &]]], {3, 6, 13, 26}];
check["lift", WSLiftSymbol[WSSymbol[PolyLog[2, x y]], {x, y}], -G[{0, 1/y}, x]];
check["coaction", WSCoaction[PolyLog[3, x], 1], CT[HPL[{0, 1}, x], Log[x]]];
check["HPL shuffle", WSHPLShuffle[HPL[{0, 1}, x] HPL[{1}, x]], 2 HPL[{0, 1, 1}, x] + HPL[{1, 0, 1}, x]];
check["HPL at one", WSHPLAtOne[{0, 1}], Pi^2/6];
check["HPL 1-x", WSHPLTransform[{1, 0}, x, "1-x"], HPL[{0, 1}, x] - Pi^2/6];
check["epsilon form", Module[{r = WSEpsilonForm[{{eps/x, 0}, {-1/x^2, eps/(x + 1)}}, x, eps]},
  FreeQ[Together[r[[1]]/eps], eps]], True];
check["transport log", Abs[num[WSTransport[{{1/(x + 1)}}, x, {0, 2}, "Digits" -> 20]] - 3] < 10^-15, True];
check["transport monodromy", Abs[num[WSTransport[{{(1/3)/x}}, x, {1, I, -1, -I, 1}, "Digits" -> 20]] - Exp[2 Pi I/3]] < 10^-15, True];
check["IBP", WSIBPReduce[{k}, {p}, {k^2, (k + p)^2}, {p^2 -> 3}, {{1, 2}}]["Masters"], {WSInt[1, 1]}];
check["intersection", WSIntersectionNumber[a/z + b/(z - 1), 1/z, 1/z, z], b/(a (a + b))];
check["intersection 2 variables", WSIntersectionNumber2[z1^a (1 - z1)^b z2^c (1 - z2)^d, 1/(z1 z2), 1/(z1 z2), {z1, z2}, {{1/z2}, {1/z2}}],
  b d/(a c (a + b) (c + d))];
check["intersection algebraic", WSIntersectionNumber[a/z + 2 b z/(z^2 - x), 1/(z^2 - x), 1/(z^2 - x), z], 1/(2 b x)];
WolfSymbStop[];
Print[If[$fails == 0, "all passed", ToString[$fails] <> " failed"]];
Exit[If[$fails == 0, 0, 1]];
