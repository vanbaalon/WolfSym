(* Core plan wave 9 (W9-3) definite integrals against WolfSymb: tests/benchmarks/definite_wave9.py has the protocol.
   Evaluate through Wolfbook on the existing kernel (its $Context may be another package's: load in Global`):
     Block[{$Context = "Global`", $ContextPath = {"System`", "Global`"}}, Get[".../definite_wave9.wl"]];
     definiteWave9Run[Range[1, 6]]; ...; definiteWave9Export[]
   First call on the fresh input, then five warmed batches calibrated to >= 50 ms (at most 100 calls).
   The signature is Round[10^20 Re N[value, 40]]. *)

definiteWave9Dir = DirectoryName[$InputFileName];
definiteWave9Data = Import[FileNameJoin[{definiteWave9Dir, "definite_wave9_inputs.json"}], "RawJSON"];
If[! AssociationQ[definiteWave9Rows], definiteWave9Rows = <||>];

definiteWave9Case[c_] := Module[{te, e, lo, hi, fn, first, v, reps = 1, dt, times, sig},
  te[s_String] := Block[{$ContextPath = {"System`", "Global`"}, $Context = "Global`"}, ToExpression[s, InputForm]];
  e = te[c["wl_e"]]; lo = te[c["wl_lo"]]; hi = te[c["wl_hi"]];
  fn = Function[Null, Integrate[e, {Global`x, lo, hi}]];
  {first, v} = AbsoluteTiming[fn[]];
  If[first > 2, times = {first}; reps = 0,         (* slow first call: no warmed batches (time limit) *)
   While[True, dt = First[AbsoluteTiming[Do[fn[], {reps}]]]; If[dt >= 0.05 || reps >= 100, Break[]]; reps = Min[100, 2 reps]];
   times = Table[First[AbsoluteTiming[Do[fn[], {reps}]]]/reps, {5}]];
  sig = ToString[Round[Re[N[v, 40]]*10^20]];
  <|"id" -> c["id"], "first_seconds" -> first, "samples_seconds" -> times, "median_seconds" -> Median[times],
    "batch_repetitions" -> reps, "signature" -> sig, "value" -> ToString[v, InputForm]|>];

definiteWave9Run[ks_List] := Module[{rows},
  rows = Table[With[{c = definiteWave9Data["cases"][[k]]},
     TimeConstrained[definiteWave9Case[c], 60, <|"id" -> c["id"], "timeout" -> True|>]], {k, ks}];
  Scan[(definiteWave9Rows[#["id"]] = #) &, rows];
  {#["id"], Lookup[#, "first_seconds", "timeout"], Lookup[#, "median_seconds", "-"], Lookup[#, "value", ""]} & /@ rows];

definiteWave9Export[] := Export[FileNameJoin[{definiteWave9Dir, "definite_wave9_mathematica.json"}],
  <|"schema" -> "wolfsymb-definite-wave9/1", "system" -> "Mathematica", "version" -> $Version, "system_id" -> $SystemID,
    "processor_count" -> $ProcessorCount, "results" -> Values[definiteWave9Rows]|>, "RawJSON"];
