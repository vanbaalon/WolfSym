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
check["per point", WolfSymb`WSSVGPlaneIntegral[1/(z Conjugate[z]), z, "Regularization" -> "LogCutoff", "Coefficients" -> "PerPoint"], <|0 -> {-2}, Infinity -> {-2}|>];
check["radii", WolfSymb`WSSVGPlaneIntegral[1/(z Conjugate[z]), z, "Regularization" -> "LogCutoff", "CutoffRadii" -> <|0 -> Exp[k/2], Infinity -> Abs[x]|>], -k - sv[{0}, x]];
check["SVLog", {WolfSymb`SVLog[u, z], WolfSymb`SVLog[u, 0], WolfSymb`SVLog[u, 1]}, {sv[{z}, u] + sv[{0}, z], sv[{0}, u], sv[{1}, u]}];
(* arXiv:2612.28047, eq. (2.14), from the order g world-sheet integral *)
F = Expand[Module[{l = WolfSymb`SVLog[u, #] & /@ {0, z, 1}}, s l[[1]] l[[2]] - (s + t) l[[1]] l[[3]] + t l[[2]] l[[3]]]];
L0 = sv[{0}, z]; L1 = sv[{1}, z];
W3 = s^2 (sv[{0, 0, 0}, z] - (sv[{0, 0, 1}, z] + sv[{1, 0, 0}, z])/2) + t^2 (sv[{1, 1, 1}, z] - (sv[{0, 1, 1}, z] + sv[{1, 1, 0}, z])/2) -
  (s + t) (s sv[{0, 1, 0}, z] + t sv[{1, 0, 1}, z]) + 2 s^2 Zeta[3];
check["W3", Expand[WolfSymb`WSSVGPlaneIntegralSV[Expand[WolfSymb`WSSVGD[F, u] WolfSymb`WSSVGDBar[F, u]]/4, u, z, "Regularization" -> "LogCutoff",
  "LogCutoffRadii" -> <|0 -> L1 - L0, z -> L0 + L1, 1 -> L0 - L1|>] - W3], 0];
check["convolution", WolfSymb`WSSVGConvolveLog[1/(v Conjugate[v]), v, u], sv[{0, 0}, u]];
check["regular value", WolfSymb`WSSVGRegularValue[sv[{z, 0}, u], u, z], WolfSymb`WSSVGFibration[WolfSymb`WSSVGSeries[sv[{z, 0}, u], {u, z, 0}, "Log" -> 0], z]];
check["product of sums", Expand[WolfSymb`WSSVGProduct[cc[1] L0 + cc[2] L1, L0 + 1]], Expand[2 cc[1] sv[{0, 0}, z] + cc[2] (sv[{0, 1}, z] + sv[{1, 0}, z]) + cc[1] L0 + cc[2] L1]];
check["shuffle of unexpanded sums", WolfSymb`WSSVShuffle[(L0 + L1) L0], Expand[2 sv[{0, 0}, z] + sv[{0, 1}, z] + sv[{1, 0}, z]]];
check["weight", WolfSymb`WSSVGWeight[s L0 Zeta[3] + t], <|0 -> t, 4 -> s L0 Zeta[3]|>];
FP = WolfSymb`WSSVGPack[F];
check["packed object", Head[FP], WolfSymb`SVGVector];
r = WolfSymb`WSSVGPlaneIntegralSV[WolfSymb`WSSVGD[FP, u] WolfSymb`WSSVGDBar[FP, u]/4, u, z, "Regularization" -> "LogCutoff", "LogCutoffRadii" -> <|0 -> L1 - L0, z -> L0 + L1, 1 -> L0 - L1|>];
check["packed W3", {Head[r], Expand[Normal[r] - W3]}, {WolfSymb`SVGVector, 0}];
check["packed arithmetic", Expand[WolfSymb`WSSVGUnpack[2 FP - s FP] - (2 - s) F], 0];
check["release", {WolfSymb`WSSVGRelease[FP], Quiet[FailureQ[WolfSymb`WSSVGUnpack[FP]]]}, {1, True}];
check["error names the argument", Quiet[StringContainsQ[WolfSymb`WSSVGExpand["SVG[{0}, z"]["Message"], "argument 'expr': SVG[{0}, z"]], True];
big = Expand[F^4] /((u - 1) Conjugate[u]);
ab = AbsoluteTiming[Quiet[TimeConstrained[WolfSymb`WSSVGPlaneIntegralSV[big, u, z, "Regularization" -> "LogCutoff"], 1, "stopped"]]];
check["abort", {ab[[2]], ab[[1]] < 3, WolfSymb`WSSVShuffle[L0 L0]}, {"stopped", True, 2 sv[{0, 0}, z]}];
(* every symbol comes back as itself *)
names = Join[WolfSymb`Private`$greek, WolfSymb`Private`$ownMeaning, {"ee", "oo", "nan", "log", "diff", "a1", "xeta", "eta1", "dG22", "LA", "hpl", "svhpl", "not", "if", "im"}];
syms = Symbol["Global`" <> #] & /@ Complement[names, {"Beta", "Gamma", "Zeta"}];
syms = Join[syms, {\[Eta], \[Alpha], \[CurlyPhi], foo`bar, Module[{a}, a], Symbol["Global`x\[Eta]2"], Gamma}];
trip[s_] := WolfSymb`WSSVGProduct[WolfSymb`WSSVGProduct[s sv[{0}, z], sv[{1}, z]], 1];
check["symbol names", Select[syms, Expand[trip[#]] =!= Expand[# (sv[{0, 1}, z] + sv[{1, 0}, z])] &], {}];
check["eta is not \[Eta]", WolfSymb`WSSVGProduct[eta - \[Eta], L0], (eta - \[Eta]) L0];
check["names in packed objects", Normal[WolfSymb`WSSVGPack[eta pi L0 + \[Eta]]], eta pi L0 + \[Eta]];
check["names in messages", Quiet[StringContainsQ[WolfSymb`WSSVGWeight[sin[eta] foo`bar]["Message"], "eta"] && StringFreeQ[WolfSymb`WSSVGWeight[sin[eta]]["Message"], "wsSym"]], True];
check["names in W functions", {WolfSymb`WExpand[(eta + 1)^2], WolfSymb`WExpand[(\[Eta] + 1)^2], WolfSymb`WExpand[(eta + \[Eta])^2], WolfSymb`WTogether[pi/x + true/x], WolfSymb`WD[alpha^2, alpha]},
  {1 + 2 eta + eta^2, 1 + 2 \[Eta] + \[Eta]^2, eta^2 + 2 eta \[Eta] + \[Eta]^2, (pi + true)/x, 2 alpha}];
words = Join[DeleteCases[syms, Gamma], Symbol["Global`" <> #] & /@ {"sum", "list", "max", "det", "and", "abs", "sin", "mzv"}];
check["every name in WExpand", Select[words, Expand[Quiet[WolfSymb`WExpand[(# + 1)^2]] - (# + 1)^2] =!= 0 &], {}];
check["a symbol that ends in X", WolfSymb`WExpand[(eta + etaX)^2], eta^2 + 2 eta etaX + etaX^2];
check["heads keep their meaning", WolfSymb`WolfSymbEtaDiff[WolfSymb`eta[u, 2], 1, u] =!= 0 && FreeQ[WolfSymb`WolfSymbEtaDiff[eta[u, 2], 1, u], $Failed | _Failure], True];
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
