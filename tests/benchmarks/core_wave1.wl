(* Core plan wave 1 against WolfSymb: tests/benchmarks/core_wave1.py has the protocol.
   Evaluate through Wolfbook on the existing kernel, in groups:
     Get[".../core_wave1.wl"]; coreWave1Run[1]; coreWave1Run[2]; coreWave1Run[3]; coreWave1Export[]
   Same timing protocol as WolfSymb: first call, then five warmed batches calibrated to >= 50 ms. *)

coreWave1Dir = DirectoryName[$InputFileName];
coreWave1Data = Import[FileNameJoin[{coreWave1Dir, "core_wave1_inputs.json"}], "RawJSON"];
coreWave1Rows = <||>;
coreWave1P = 1000000007;

coreWave1Build[c_] := Module[{op = c["op"], te, at, at2, ratio, modp, f, g, polys, data, n, ns, e, r},
  te[s_String] := ToExpression[StringReplace[s, {"Expand(" -> "(", "sqrt(" -> "Sqrt["}], InputForm];
  at = {Global`x -> 1/2, Global`y -> 1/3, Global`z -> 1/5};
  at2 = {Global`x -> 2/7, Global`y -> 3/11, Global`z -> 5/13};
  ratio[p_] := ToString[(p /. at)/(p /. at2), InputForm];
  modp[v_] := ToString[Mod[Numerator[v] PowerMod[Denominator[v], -1, coreWave1P], coreWave1P]];
  Switch[op,
   "resultant", f = te[c["f"]]; g = te[c["g"]];
    {Function[Null, Resultant[f, g, Global`x]], modp},
   "discriminant", f = te[c["f"]];
    {Function[Null, Discriminant[f, Global`x]], modp},
   "gcd", f = te[c["f"]]; g = te[c["g"]]; {Function[Null, PolynomialGCD[f, g]], ratio},
   "lcm", f = te[c["f"]]; g = te[c["g"]]; {Function[Null, PolynomialLCM[f, g]], ratio},
   "sqfree", f = Expand[te[c["f"]]];
    {Function[Null, FactorSquareFreeList[f]],
     Function[v, Sort[Select[{Exponent[#[[1]], Global`x], #[[2]]} & /@ v, #[[1]] > 0 &]]]},
   "divrem", f = te[c["f"]]; g = te[c["g"]];
    {Function[Null, PolynomialQuotientRemainder[f, g, Global`x]], Function[v, modp[v[[2]] /. Global`x -> 2]]},
   "reduce", f = te[c["f"]]; polys = te /@ c["polys"];
    {Function[Null, PolynomialReduce[f, GroebnerBasis[polys, {Global`x, Global`y, Global`z}], {Global`x, Global`y, Global`z}]],
     Function[v, ToString[v[[2]] /. at, InputForm]]},
   "rootintervals", f = te[c["f"]]; {Function[Null, RootIntervals[f]], Function[v, Length[v[[1]]]]},
   "interp", data = c["data"];
    {Function[Null, InterpolatingPolynomial[data, Global`x]], Function[v, ToString[v /. Global`x -> 1/2, InputForm]]},
   "decompose", f = Expand[te[c["g"]] /. Global`x -> te[c["h"]]];
    {Function[Null, Decompose[f, Global`x]], Function[v, Exponent[#, Global`x] & /@ v]},
   "factorint", n = ToExpression[c["n"]];
    {Function[Null, FactorInteger[n]], Function[v, Sort[ToString /@ v[[All, 1]]]]},
   "primeq", ns = ToExpression /@ c["ns"]; {Function[Null, PrimeQ /@ ns], Function[v, Count[v, True]]},
   "nextprime", n = ToExpression[c["n"]]; {Function[Null, NextPrime[n]], Function[v, ToString[Mod[v, coreWave1P]]]},
   "primepi", n = ToExpression[c["n"]]; {Function[Null, PrimePi[n]], ToString},
   "prime", n = ToExpression[c["n"]]; {Function[Null, Prime[n]], ToString},
   "eulerphi", n = ToExpression[c["n"]]; {Function[Null, EulerPhi[n]], Function[v, ToString[Mod[v, coreWave1P]]]},
   "powermod", {Function[Null, PowerMod[ToExpression[c["a"]], ToExpression[c["b"]], ToExpression[c["m"]]]],
     Function[v, ToString[Mod[v, coreWave1P]]]},
   "divisors", n = ToExpression[c["n"]]; {Function[Null, Divisors[n]], Length},
   "cfrac", n = ToExpression[c["n"]]; {Function[Null, ContinuedFraction[Sqrt[n]]], Function[v, Length[v[[2]]]]},
   "roots", f = te[c["f"]]; {Function[Null, Solve[f == 0, Global`x]], Length},
   "minpoly", e = ToExpression[c["m"], InputForm];
    {Function[Null, MinimalPolynomial[e, Global`x]],
     Function[v, {Exponent[v, Global`x], ToString[Abs[v /. Global`x -> 2]]}]},
   "rootreduce", e = Root[#^5 - # + 1 &, 1] + Root[#^3 - 2 &, 1];
    {Function[Null, RootReduce[e]], Function[v, Exponent[v[[1]][Global`x], Global`x]]},
   "rootN", e = Root[#^5 - # + 1 &, 1];
    {Function[Null, N[e, 2000]], Function[v, StringJoin[ToString /@ RealDigits[v][[1, ;; 40]]]]},
   "rewrite", n = c["n"];
    e = Sum[(i + 1) Sin[Global`u[i] + Global`v[i] + Global`u[Mod[i + 1, n]]], {i, 0, n - 1}];
    {Function[Null, e //. Sin[a_ + b_] :> Sin[a] Cos[b] + Cos[a] Sin[b]], Function[v, Count[v, _Sin, {0, Infinity}]]}
  ]];

coreWave1Case[c_] := Module[{fn, sig, first, v, reps = 1, dt, times},
  {fn, sig} = coreWave1Build[c];
  {first, v} = AbsoluteTiming[fn[]];
  While[True, dt = First[AbsoluteTiming[Do[fn[], {reps}]]]; If[dt >= 0.05 || reps >= 100, Break[]]; reps = Min[100, 2 reps]];
  times = Table[First[AbsoluteTiming[Do[fn[], {reps}]]]/reps, {5}];
  <|"id" -> c["id"], "first_seconds" -> first, "samples_seconds" -> times, "median_seconds" -> Median[times],
    "batch_repetitions" -> reps, "signature" -> sig[v]|>];

coreWave1Groups = <|1 -> Range[1, 10], 2 -> Range[11, 19], 3 -> Range[20, 25]|>;

coreWave1Run[group_] := Module[{rows},
  rows = Table[With[{c = coreWave1Data["cases"][[k]]},
     TimeConstrained[coreWave1Case[c], 120, <|"id" -> c["id"], "timeout" -> True|>]], {k, coreWave1Groups[group]}];
  Scan[(coreWave1Rows[#["id"]] = #) &, rows];
  Grid[Prepend[{#["id"], #["median_seconds"], #["signature"]} & /@ rows, {"Case", "Median s", "Signature"}], Frame -> All]];

coreWave1Export[] := Export[FileNameJoin[{coreWave1Dir, "core_wave1_mathematica.json"}],
  <|"schema" -> "wolfsymb-core-wave1/1", "system" -> "Mathematica", "version" -> $Version, "system_id" -> $SystemID,
    "processor_count" -> $ProcessorCount, "results" -> Values[coreWave1Rows]|>, "RawJSON"];
