(* Tests of the WolfSymb LibraryLink bridge: run in a Wolfram kernel,
   Get["mathematica/TestBridge.wl"]; the result is a list of failures ({} = all pass). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "WolfSymb.wl"}]];
Module[{x, u, a, tests},
  tests = {
    WSSeries[Exp[Sin[x]], {x, 0, 12}] === Series[Exp[Sin[x]], {x, 0, 12}],
    WSTogether[1/(x + I) + 1/(x - I)] === (2 x)/(1 + x^2),
    Expand[WSFactor[x^2 + 2 I x - 1] - (x + I)^2] === 0,
    WSLimit[(Sin[Tan[x]] - Tan[Sin[x]])/x^7, x -> 0] === -1/30,
    WSExpand[(x + 1)^5] === Expand[(x + 1)^5],
    Simplify[WSD[Sin[x]^3 Exp[x], {x, 3}] - D[Sin[x]^3 Exp[x], {x, 3}]] === 0,
    Normal[WSSeries[Gamma[1 + x] Gamma[1 - x], {x, 0, 4}] - Series[Gamma[1 + x] Gamma[1 - x], {x, 0, 4}]] === 0,
    Quiet[WolfSymbRun["Factor[x^2+"]] === $Failed
  };
  Flatten[Position[tests, False]]
]
