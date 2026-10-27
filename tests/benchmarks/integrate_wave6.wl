(* Core plan wave 6 (W6-6) integrals against WolfSymb: tests/benchmarks/integrate_wave6.py has the protocol.
   Evaluate through Wolfbook on the existing kernel:
     Get[".../integrate_wave6.wl"]; integrateWave6Run[{1,2,3,4,5}]; ...; integrateWave6Export[]
   Same timing protocol as WolfSymb: first call, then five warmed batches calibrated to >= 50 ms.
   The signature is Round[10^10 (F[2] - F[1/2])] of the antiderivative. *)

integrateWave6Dir = DirectoryName[$InputFileName];
integrateWave6Data = Import[FileNameJoin[{integrateWave6Dir, "integrate_wave6_inputs.json"}], "RawJSON"];
integrateWave6Rows = <||>;

integrateWave6Case[c_] := Module[{e, fn, first, v, reps = 1, dt, times, sig},
  e = Block[{$ContextPath = {"System`", "Global`"}, $Context = "Global`"}, ToExpression[c["wl_e"], InputForm]];
  fn = Function[Null, Integrate[e, Global`x]];
  {first, v} = AbsoluteTiming[fn[]];
  While[True, dt = First[AbsoluteTiming[Do[fn[], {reps}]]]; If[dt >= 0.05 || reps >= 100, Break[]]; reps = Min[100, 2 reps]];
  times = Table[First[AbsoluteTiming[Do[fn[], {reps}]]]/reps, {5}];
  sig = ToString[Round[Re[N[(v /. Global`x -> 2) - (v /. Global`x -> 1/2), 30]]*10^10]];
  <|"id" -> c["id"], "first_seconds" -> first, "samples_seconds" -> times, "median_seconds" -> Median[times],
    "batch_repetitions" -> reps, "signature" -> sig|>];

integrateWave6Run[ks_List] := Module[{rows},
  rows = Table[With[{c = integrateWave6Data["cases"][[k]]},
     TimeConstrained[integrateWave6Case[c], 60, <|"id" -> c["id"], "timeout" -> True|>]], {k, ks}];
  Scan[(integrateWave6Rows[#["id"]] = #) &, rows];
  Grid[Prepend[{#["id"], Lookup[#, "median_seconds", "timeout"], Lookup[#, "signature", ""]} & /@ rows, {"Case", "Median s", "Signature"}], Frame -> All]];

integrateWave6Export[] := Export[FileNameJoin[{integrateWave6Dir, "integrate_wave6_mathematica.json"}],
  <|"schema" -> "wolfsymb-integrate-wave6/1", "system" -> "Mathematica", "version" -> $Version, "system_id" -> $SystemID,
    "processor_count" -> $ProcessorCount, "results" -> Values[integrateWave6Rows]|>, "RawJSON"];
