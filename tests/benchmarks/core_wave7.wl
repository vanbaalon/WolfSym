(* Core plan wave 7 against WolfSymb: tests/benchmarks/core_wave7.py has the protocol.
   Evaluate through Wolfbook on the existing kernel, in groups:
     Get[".../core_wave7.wl"]; coreWave7Run[Range[1, 8]]; coreWave7Run[Range[9, 16]]; ...; coreWave7Export[]
   Same timing protocol as WolfSymb: first call, then five warmed batches calibrated to >= 50 ms (at most 100). *)

coreWave7Dir = DirectoryName[$InputFileName];
coreWave7Data = Import[FileNameJoin[{coreWave7Dir, "core_wave7_inputs.json"}], "RawJSON"];
coreWave7Rows = <||>;
coreWave7At = Block[{Global`a, Global`b, Global`c, Global`m, Global`n, Global`t, Global`x, Global`y, Global`z},
  {Global`x -> 1/3, Global`y -> 2/7, Global`z -> 3/5, Global`a -> 3/2, Global`b -> 5/7, Global`c -> 2/5, Global`m -> 5,
   Global`n -> 7, Global`t -> 4/3}];

coreWave7Build[cs_] := Module[{op = cs["op"], te, at, numi, ratq, e, f, g, mm, vs, polys, x = Global`x, k = Global`k, n = Global`n,
    lo, hi, pt, point, ics, rec},
  te[s_String] := Block[{$ContextPath = {"System`", "Global`"}, $Context = "Global`"}, ToExpression[s, InputForm]];
  at = coreWave7At;
  numi[p_, pp_ : Automatic] := ToString[Round[Re[N[p /. If[pp === Automatic, at, pp], 30]]*10^10]];
  Switch[op,
   "sum", e = te[cs["wl_e"]]; lo = te[cs["wl_lo"]]; hi = te[cs["wl_hi"]]; With[{e = e, lo = lo, hi = hi, k = Global`k}, {Function[Null, Sum[e, {k, lo, hi}]], numi}],
   "product", e = te[cs["wl_e"]]; lo = te[cs["wl_lo"]]; hi = te[cs["wl_hi"]]; With[{e = e, lo = lo, hi = hi, k = Global`k}, {Function[Null, Product[e, {k, lo, hi}]], numi}],
   "integrate", e = te[cs["wl_e"]]; lo = te[cs["wl_lo"]]; hi = te[cs["wl_hi"]]; With[{e = e, lo = lo, hi = hi, x = Global`x}, {Function[Null, Integrate[e, {x, lo, hi}]], numi}],
   "limit", e = te[cs["wl_e"]]; vs = te[cs["v"]]; pt = te[cs["wl_pt"]]; {Function[Null, Limit[e, vs -> pt]], numi},
   "solve", e = te /@ cs["wl_eqs"]; vs = te /@ cs["vars"];
    point = DeleteCases[at, (Alternatives @@ vs) -> _];
    {Function[Null, Solve[Thread[e == 0], vs]],
     Function[r, Sort[{Round[Re[#]*10^8], Round[Im[#]*10^8]} & /@ N[vs[[1]] /. r /. point, 30]]]},
   "series", e = te[cs["wl_e"]];
    {Function[Null, Normal[Series[e, {x, 0, cs["n"]}]]], Function[r, numi[r, {x -> 1/1000}]]},
   "rsolve", rec = te[cs["wl_rec"]]; ics = te /@ cs["wl_ics"];
    {Function[Null, RSolve[Join[{rec == 0}, Thread[ics == 0]], Global`a[n], n]],
     Function[r, numi[Global`a[n] /. First[r], {n -> 10}]]},
   "eigenvalues", mm = Map[te, cs["wl_m"], {2}];
    {Function[Null, Eigenvalues[mm]], Function[r, Sort[Round[Re[N[r /. at, 30]]*10^8]]]},
   "eigenvectors", mm = Map[te, cs["wl_m"], {2}];
    {Function[Null, Eigenvectors[mm]],
     Function[r, Sort[Function[v, Module[{u = N[v /. at, 30], first, ph}, u = u/Norm[u]; first = SelectFirst[u, Abs[#] > 10^-9 &];
          ph = first/Abs[first]; Round[Re[u/ph]*10^6]]] /@ r]]},
   "det", mm = Map[te, cs["wl_m"], {2}]; {Function[Null, Det[mm]], numi},
   "inverse", mm = Map[te, cs["wl_m"], {2}]; {Function[Null, Inverse[mm]], Function[v, numi[v[[1, 1]]]]},
   "N", e = te[cs["wl_e"]];
    {Function[Null, N[e, cs["d"]]], Function[v, StringJoin[ToString /@ RealDigits[Re[v]][[1, ;; 25]]]]},
   "diff", e = te[cs["wl_e"]]; {Function[Null, D[e, x]], numi},
   "together", e = te[cs["wl_e"]]; {Function[Null, Together[e]], numi},
   "cancel", e = te[cs["wl_e"]]; {Function[Null, Cancel[e]], numi},
   "expand", e = te[cs["wl_e"]]; {Function[Null, Expand[e]], numi},
   "apart", e = te[cs["wl_e"]]; {Function[Null, Apart[e, x]], numi},
   "factor", e = te[cs["wl_e"]];
    {Function[Null, Factor[e]], Function[v, {numi[v], Length[Select[FactorList[v], ! NumberQ[#[[1]]] &]]}]},
   "trig_expand", e = te[cs["wl_e"]]; {Function[Null, TrigExpand[e]], numi},
   "trig_reduce", e = te[cs["wl_e"]]; {Function[Null, TrigReduce[e]], numi},
   "polyreduce", f = te[cs["wl_f"]]; polys = te /@ cs["wl_polys"]; vs = te /@ cs["vars"];
    {Function[Null, PolynomialReduce[f, polys, vs]], Function[r, numi[r[[2]]]]},
   "groebner", polys = te /@ cs["wl_polys"]; vs = te /@ cs["vars"];
    {Function[Null, GroebnerBasis[polys, vs]], Function[r, {Length[r], Sort[ToString[(# /. at)/(# /. {Global`x -> 2/5, Global`y -> 3/7, Global`z -> 1/6, Global`t -> 5/3}), InputForm] & /@ r]}]},
   "resultant", f = te[cs["wl_f"]]; g = te[cs["wl_g"]]; {Function[Null, Resultant[f, g, x]], numi},
   "discriminant", f = te[cs["wl_f"]]; {Function[Null, Discriminant[f, x]], numi},
   "minpoly", e = te[cs["wl_e"]];
    {Function[Null, MinimalPolynomial[e, x]], Function[r, ToString[(r /. x -> 2)/(r /. x -> 3), InputForm]]},
   "rootreduce", e = te[cs["wl_e"]]; {Function[Null, RootReduce[e]], numi}
  ]];

coreWave7Case[cc_] := Block[{Global`a, Global`b, Global`c, Global`m, Global`n, Global`t, Global`x, Global`y, Global`z, Global`k}, Module[{fn, sig, first, v, reps = 1, dt, times},
  {fn, sig} = coreWave7Build[cc];
  {first, v} = AbsoluteTiming[fn[]];
  While[True, dt = First[AbsoluteTiming[Do[fn[], {reps}]]]; If[dt >= 0.05 || reps >= 100, Break[]]; reps = Min[100, 2 reps]];
  times = Table[First[AbsoluteTiming[Do[fn[], {reps}]]]/reps, {5}];
  <|"id" -> cc["id"], "first_seconds" -> first, "samples_seconds" -> times, "median_seconds" -> Median[times],
    "batch_repetitions" -> reps, "signature" -> sig[v]|>]];

coreWave7Run[ks_List] := Module[{rows},
  rows = Table[With[{cx = coreWave7Data["cases"][[k]]},
     TimeConstrained[coreWave7Case[cx], 40, <|"id" -> cx["id"], "timeout" -> True|>]], {k, ks}];
  Scan[(coreWave7Rows[#["id"]] = #) &, rows];
  coreWave7Export[];
  Grid[Prepend[{#["id"], Lookup[#, "median_seconds", "timeout"], StringTake[ToString[Lookup[#, "signature", ""]], UpTo[45]]} & /@ rows, {"Case", "Median s", "Signature"}], Frame -> All]];

coreWave7Export[] := Export[FileNameJoin[{coreWave7Dir, "core_wave7_mathematica.json"}],
  <|"schema" -> "wolfsymb-core-wave7/1", "system" -> "Mathematica", "version" -> $Version, "system_id" -> $SystemID,
    "processor_count" -> $ProcessorCount, "results" -> Values[coreWave7Rows]|>, "RawJSON"];
