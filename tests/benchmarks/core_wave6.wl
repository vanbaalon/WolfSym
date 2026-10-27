(* Core plan wave 6 against WolfSymb: tests/benchmarks/core_wave6.py has the protocol.
   Evaluate through Wolfbook on the existing kernel, in groups:
     Get[".../core_wave6.wl"]; coreWave6Run[1]; coreWave6Run[2]; ...; coreWave6Export[]
   Same timing protocol as WolfSymb: first call, then five warmed batches calibrated to >= 50 ms. *)

coreWave6Dir = DirectoryName[$InputFileName];
coreWave6Data = Import[FileNameJoin[{coreWave6Dir, "core_wave6_inputs.json"}], "RawJSON"];
coreWave6Rows = <||>;
coreWave6P = 1000000007;

coreWave6Build[c_] := Module[{op = c["op"], te, at, at2, ratq, ratio, modp, numi, e, f, g, m, x = Global`x},
  te[s_String] := Block[{$ContextPath = {"System`", "Global`"}, $Context = "Global`"}, ToExpression[s, InputForm]];
  at = {Global`x -> 1/2, Global`y -> 1/3, Global`z -> 1/5, Global`w -> 2/7, Global`v -> 3/7};
  at2 = {Global`x -> 2/7, Global`y -> 3/11, Global`z -> 5/13, Global`w -> 3/5, Global`v -> 4/9};
  ratq[p_] := ToString[p /. at, InputForm];
  ratio[p_] := ToString[(p /. at)/(p /. at2), InputForm];
  modp[p_] := With[{v = p /. at}, ToString[Mod[Numerator[v] PowerMod[Denominator[v], -1, coreWave6P], coreWave6P]]];
  numi[p_, pt_ : Automatic] := ToString[Round[Re[N[p /. If[pt === Automatic, at, pt], 30]]*10^10]];
  Switch[op,
   "expand", e = te[c["wl_e"]]; {Function[Null, Expand[e]], ratq},
   "factor", e = te[c["wl_e"]];
    {Function[Null, Factor[e]],
     Function[v, {ratq[v], Length[Select[FactorList[v], ! NumberQ[#[[1]]] &]]}]},
   "together", e = te[c["wl_e"]]; {Function[Null, Together[e]], ratq},
   "cancel", e = te[c["wl_e"]]; {Function[Null, Cancel[e]], ratq},
   "apart", e = te[c["wl_e"]]; {Function[Null, Apart[e, x]], ratq},
   "series", e = te[c["wl_e"]]; {Function[Null, Normal[Series[e, {x, 0, c["n"]}]]], ratq},
   "limit", e = te[c["wl_e"]]; {Function[Null, Limit[e, x -> 0]], Function[v, numi[v, {}]]},
   "integrate", e = te[c["wl_e"]];
    {Function[Null, Integrate[e, x]],
     Function[v, ToString[Round[Re[N[(v /. x -> 2) - (v /. x -> 1/2), 30]]*10^10]]]},
   "solve", e = te /@ c["wl_eqs"]; f = te /@ c["vars"];
    {Function[Null, Solve[Thread[e == 0], f]], Length},
   "diff", e = te[c["wl_e"]]; {Function[Null, D[e, {x, Lookup[c, "n", 1]}]], numi},
   "simplify", e = te[c["wl_e"]]; {Function[Null, Simplify[e]], numi},
   "replace", e = Sum[(i + 1) Exp[Global`u[i]] Cos[Global`v[i]], {i, 0, c["n"] - 1}];
    f = Table[Global`u[i] -> Global`v[i] + 1, {i, 0, c["n"] - 1}];
    {Function[Null, ReplaceAll[e, f]],
     Function[r, {Length[r], If[Head[r /. Global`v[_] -> 0] === Times, "mul", ToString[Head[r /. Global`v[_] -> 0]]]}]},
   "N", e = te[c["wl_e"]];
    {Function[Null, N[e, c["d"]]], Function[v, StringJoin[ToString /@ RealDigits[v][[1, ;; 35]]]]},
   "gcd", f = te[c["wl_f"]]; g = te[c["wl_g"]]; {Function[Null, PolynomialGCD[f, g]], ratio},
   "det", m = Map[te, c["wl_m"], {2}]; {Function[Null, Det[m]], modp},
   "inverse", m = Map[te, c["wl_m"], {2}]; {Function[Null, Inverse[m]], Function[v, ratq[v[[1, 1]]]]},
   "resultant", f = te[c["wl_f"]]; g = te[c["wl_g"]]; {Function[Null, Resultant[f, g, x]], modp},
   "discriminant", f = te[c["wl_f"]]; {Function[Null, Discriminant[f, x]], modp}
  ]];

coreWave6Case[c_] := Module[{fn, sig, first, v, reps = 1, dt, times},
  {fn, sig} = coreWave6Build[c];
  {first, v} = AbsoluteTiming[fn[]];
  While[True, dt = First[AbsoluteTiming[Do[fn[], {reps}]]]; If[dt >= 0.05 || reps >= 100, Break[]]; reps = Min[100, 2 reps]];
  times = Table[First[AbsoluteTiming[Do[fn[], {reps}]]]/reps, {5}];
  <|"id" -> c["id"], "first_seconds" -> first, "samples_seconds" -> times, "median_seconds" -> Median[times],
    "batch_repetitions" -> reps, "signature" -> sig[v]|>];

coreWave6Run[ks_List] := Module[{rows},
  rows = Table[With[{c = coreWave6Data["cases"][[k]]},
     TimeConstrained[coreWave6Case[c], 60, <|"id" -> c["id"], "timeout" -> True|>]], {k, ks}];
  Scan[(coreWave6Rows[#["id"]] = #) &, rows];
  Grid[Prepend[{#["id"], Lookup[#, "median_seconds", "timeout"], StringTake[ToString[Lookup[#, "signature", ""]], UpTo[45]]} & /@ rows, {"Case", "Median s", "Signature"}], Frame -> All]];

coreWave6Export[] := Export[FileNameJoin[{coreWave6Dir, "core_wave6_mathematica.json"}],
  <|"schema" -> "wolfsymb-core-wave6/1", "system" -> "Mathematica", "version" -> $Version, "system_id" -> $SystemID,
    "processor_count" -> $ProcessorCount, "results" -> Values[coreWave6Rows]|>, "RawJSON"];
