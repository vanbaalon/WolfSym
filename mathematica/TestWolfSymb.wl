(* Tests of the WolfSymb package's W-functions: in a Wolfram kernel,
   Get["mathematica/TestWolfSymb.wl"]; the result is the list of failing test numbers ({} = all pass). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "WolfSymb.wl"}]];
Module[{x, y, k, a, b, c, d, e, z, tests},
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
    Head[WAppellF3[a, b, c, d, e, x, y]] === AppellF3
  };
  Flatten[Position[tests, False]]
]
