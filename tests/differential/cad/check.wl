(* Mathematica side of the CAD corpus (core plan C5b). After `.venv/bin/python tests/differential/cad/run.py`:
     Get["<repo>/tests/differential/cad/mathematica_in.wl"]; Get["<repo>/tests/differential/cad/check.wl"];
     cadOut = Map[cadRun, cadCases];
     Export["<repo>/tests/differential/cad/mathematica_raw.json", <|"system" -> $Version, "results" -> cadOut|>, "JSON"]
   Each row: Mathematica's own result and timing (mean of 20 runs when one run is under 50 ms), and the exact check
   Resolve[ForAll[vars, Equivalent[ws, mma]], Reals] (findInstance: the witness substituted into the formula).
   The argument is named cs, not c: the QE formulas use the symbol c. *)
cadRun[cs_] := Module[{t, mm, ws, chk, held, f},
  ws = ToExpression[cs["ws"]];
  {t, mm} = AbsoluteTiming[TimeConstrained[ToExpression[cs["in"]], 20, $TimedOut]];
  If[t < 0.05, t = First[AbsoluteTiming[Do[ToExpression[cs["in"]], {20}]]]/20];
  chk = Which[
    mm === $TimedOut, "mma-timeout",
    cs["kind"] === "fi",
      held = ToExpression[cs["in"], InputForm, Hold]; f = held[[1, 1]];
      If[ws === {} || mm === {}, ws === mm, TrueQ[FullSimplify[RootReduce[f /. First[ws]]]]],
    True, With[{v = cs["vars"]}, TimeConstrained[Resolve[ForAll[v, Equivalent[ws, mm]], Reals], 20, "check-timeout"]]];
  <|"id" -> cs["id"], "mma_seconds" -> t, "check" -> ToString[chk, InputForm], "mma_leaves" -> LeafCount[mm],
    "ws_leaves" -> LeafCount[ws], "mma" -> ToString[mm, InputForm]|>];
