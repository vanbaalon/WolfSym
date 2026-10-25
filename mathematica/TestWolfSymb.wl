(* Tests of the WolfSymb package's W-functions: in a Wolfram kernel,
   Get["mathematica/TestWolfSymb.wl"]; the result is the list of failing test numbers ({} = all pass). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "WolfSymb.wl"}]];
Module[{x, y, k, tests},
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
    Length[WolfSymbFunctions[]] > 150
  };
  Flatten[Position[tests, False]]
]
