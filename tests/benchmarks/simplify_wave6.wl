(* Everyday Simplify/FullSimplify on fresh inputs against WolfSymb: tests/benchmarks/simplify_wave6.py has the protocol.
   Evaluate through Wolfbook on the existing kernel, in groups:
     Get[".../simplify_wave6.wl"]; simplifyWave6Run[Range[1, 6]]; ...; simplifyWave6Export[]
   Per case: AbsoluteTiming of the first call on each of the variants (distinct expressions, so no cached result),
   mean over the variants; the signature and the leaf count are those of the first variant's result. *)

simplifyWave6Dir = DirectoryName[$InputFileName];
simplifyWave6Data = Import[FileNameJoin[{simplifyWave6Dir, "simplify_wave6_inputs.json"}], "RawJSON"];
simplifyWave6Rows = <||>;
simplifyWave6Context = "simplifyWave6Symbols`";

simplifyWave6Case[c_] := Module[{te, fn, assume, exprs, times, res, pt, sig},
  (* symbols in a context of their own: Global` symbols of the session may have values *)
  te[s_String] := Block[{$ContextPath = {"System`"}, $Context = simplifyWave6Context}, ToExpression[s, InputForm]];
  fn = If[c["mode"] == "S", Simplify, FullSimplify];
  assume = If[c["wl_assume"] == "", True, te[c["wl_assume"]]];
  exprs = te[#["wl"]] & /@ c["variants"];
  pt = KeyValueMap[te[#1] -> te[#2] &, c["point"]];
  times = Table[First[AbsoluteTiming[r[i] = fn[exprs[[i]], assume]]], {i, Length[exprs]}];
  res = r[1];
  sig = ToString[Round[Re[N[res /. pt, 30]]*10^10]];
  <|"id" -> c["id"], "mean_first_call_seconds" -> Mean[times], "first_call_seconds" -> times,
    "result" -> StringReplace[ToString[res, InputForm], simplifyWave6Context -> ""], "leaf_count" -> LeafCount[res], "signature" -> sig|>];

simplifyWave6Run[ks_List] := Module[{rows},
  rows = Table[With[{c = simplifyWave6Data["cases"][[k]]},
     TimeConstrained[Block[{r}, simplifyWave6Case[c]], 20, <|"id" -> c["id"], "timeout" -> True|>]], {k, ks}];
  Scan[(simplifyWave6Rows[#["id"]] = #) &, rows];
  Grid[Prepend[{#["id"], Lookup[#, "mean_first_call_seconds", "timeout"], Lookup[#, "leaf_count", ""],
      StringTake[Lookup[#, "result", ""], UpTo[40]]} & /@ rows, {"Case", "Mean s", "Leaves", "Result"}], Frame -> All]];

simplifyWave6Export[] := Export[FileNameJoin[{simplifyWave6Dir, "simplify_wave6_mathematica.json"}],
  <|"schema" -> "wolfsymb-simplify-wave6/1", "system" -> "Mathematica", "version" -> $Version, "system_id" -> $SystemID,
    "processor_count" -> $ProcessorCount, "results" -> Values[simplifyWave6Rows]|>, "RawJSON"];
