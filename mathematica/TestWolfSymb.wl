(* Tests of the WolfSymb package's W-functions: in a Wolfram kernel,
   Get["mathematica/TestWolfSymb.wl"]; the result is the list of failing test numbers ({} = all pass). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "WolfSymb.wl"}]];
(* definitions for the transfer and side-channel tests: Global symbols, as a user's notebook has them *)
ClearAll[Global`wsTq, Global`wsTh];
Global`wsTq[n_Integer] := Global`wsTq[n] = n^2 + Global`wsTh[n]; Global`wsTh[n_] := 2 n; Global`wsTq[3];
Module[{x, y, k, a, b, c, d, e, z, tests, tr, memo},
  tests = {
    WIntegrate[x^2, {x, 0, 1}] === 1/3,
    WSimplify[Sqrt[x^2], Assumptions -> x > 0] === x,
    WSum[1/k^2, {k, 1, Infinity}] === Pi^2/6,
    Normal[WSeries[Exp[x], {x, 0, 3}] - Series[Exp[x], {x, 0, 3}]] === 0,
    Sort[x /. WSolve[x^2 == 4, x]] === {-2, 2},
    WMatrixExp[{{0, 1}, {-1, 0}}] === {{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}},
    Expand[WFactor[x^4 - 1] - (x^4 - 1)] === 0,
    WEigenvalues[{{2, 1}, {1, 2}}] === {3, 1},
    WolfSymb[g[t_] := t^2; g[3]] === 9,
    Quiet[WolfSymb[1/0]] === $Failed,
    StringQ[WolfSymbHelp["Integrate"]],
    Length[WolfSymbFunctions[]] > 150,
    (* hypergeometric engine: derivative heads and Appell functions both ways *)
    WD[Hypergeometric2F1[a, b, c, z], a] === D[Hypergeometric2F1[a, b, c, z], a],
    WD[HypergeometricPFQ[{a, 1/2, 1/4}, {3/2, b}, z], a] === D[HypergeometricPFQ[{a, 1/2, 1/4}, {3/2, b}, z], a],
    WD[HypergeometricPFQ[{a, 1/2, 1/4}, {3/2, b}, z], b] === D[HypergeometricPFQ[{a, 1/2, 1/4}, {3/2, b}, z], b],
    Simplify[WD[AppellF1[a, b, c, d, x, y], x] - D[AppellF1[a, b, c, d, x, y], x]] === 0,
    WD[AppellF4[a, b, c, d, x, y], a] === D[AppellF4[a, b, c, d, x, y], a],
    (* the Euler integral to 40 digits; Mathematica 15's own N[AppellF1[...], 20] is off by 8*10^-11 here *)
    Abs[WN[AppellF1[1/3, 1/2, 2/7, 5/4, -2, -3/2], 20] - 0.7920592339556141547924107188101030954297`40] < 10^-18,
    Abs[WN[AppellF2[6/5, 7/6, 3/2, -1/2, -2/7, -1/4, 1/3], 20] - N[AppellF2[6/5, 7/6, 3/2, -1/2, -2/7, -1/4, 1/3], 20]] < 10^-15,
    Head[WAppellF3[a, b, c, d, e, x, y]] === AppellF3,
    (* WolfSymbTransfer: definitions, the functions they use and the memo values reach the session *)
    (tr = WolfSymbTransfer[Global`wsTq]; tr["Defined"] === <|"wsTq" -> True, "wsTh" -> True|> && tr["MemoValues"] === 1),
    WolfSymb["wsTq[5]"] === 35 && WolfSymb["wsTq[3]"] === 15,
    (* WolfSymbSession: the side channel between calls; side evaluations leave the session unchanged *)
    (memo = WolfSymbSession["memo", <|"name" -> "wsTq"|>]["entries"]; IntegerQ[memo] && memo >= 2),
    WolfSymbSession["eval", <|"input" -> "wsTq[4] + 1"|>]["text"] === "25",
    WolfSymbSession["memo", <|"name" -> "wsTq"|>]["entries"] === memo,
    MemberQ[Lookup[WolfSymbSession["definitions"], "name"], "wsTh"],
    TrueQ[WolfSymbSession["pause"]["paused"]] && !TrueQ[WolfSymbSession["resume"]["paused"]],
    (* the WXF transport: packed integer arrays, the same results as text *)
    Block[{$WolfSymbTransport = Automatic}, Developer`PackedArrayQ[WolfSymb["Range[5000]^2"]]],
    Block[{$WolfSymbTransport = "WXF"}, WolfSymb[Expand[(x + 2 y)^3]]] === Expand[(x + 2 y)^3]   (* local symbols renamed both ways *)
  };
  Flatten[Position[tests, False]]
]
