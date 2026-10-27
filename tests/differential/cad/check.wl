(* Mathematica side of the CAD corpus (core plan C5b). After `.venv/bin/python tests/differential/cad/run.py`:
     Get["<repo>/tests/differential/cad/mathematica_in.wl"]; Get["<repo>/tests/differential/cad/check.wl"];
     cadExport["<repo>/tests/differential/cad/mathematica_check.json", cadCheck /@ cadCases]
     (in short batches: cadCheck /@ Select[cadCases, MemberQ[{"cad01", ...}, #["id"]] &])
   and, once per new case (timings are kept), cadExport["<repo>/.../mathematica_time.json", cadTime /@ cases].
   `run.py merge` folds both files into mathematica_raw.json; `run.py compare` prints the table.
   cadCheck: Mathematica's own result and the exact check Resolve[ForAll[vars, Equivalent[ws, mma]], Reals]
   (findInstance: the witness substituted into the formula, which must be True after RootReduce).
   cadTime: AbsoluteTiming, the mean of 20 runs when one run is under 50 ms.
   Every input is read in the private context cadW` so that values of Global` symbols in a shared kernel cannot
   leak into the formulas. *)
cadW`indexedRoot[p_, v_, k_] := Root[Function @@ {v, p}, k];
cadIn[s_String] := Quiet[Block[{$Context = "cadW`", $ContextPath = {"System`", "cadW`"}}, ToExpression[s]], General::shdw];
cadCheck[cs_] := Module[{mm, ws, chk, held, f},
  ws = cadIn[cs["ws"]];
  mm = TimeConstrained[cadIn[cs["in"]], 20, $TimedOut];
  chk = Which[
    mm === $TimedOut, "mma-timeout",
    cs["kind"] === "fi",
      held = Quiet[Block[{$Context = "cadW`", $ContextPath = {"System`", "cadW`"}},
        ToExpression[cs["in"], InputForm, Hold]], General::shdw];
      f = held[[1, 1]];
      If[ws === {} || mm === {}, ws === mm,
        And @@ (TrueQ[FullSimplify[RootReduce[f /. #]]] & /@ ws) && Length[ws] >= 1],
    True, With[{v = cadIn[cs["vars"]]}, TimeConstrained[Resolve[ForAll[v, Equivalent[ws, mm]], Reals], 20, "check-timeout"]]];
  <|"id" -> cs["id"], "check" -> ToString[chk, InputForm], "mma_leaves" -> LeafCount[mm],
    "ws_leaves" -> LeafCount[ws], "mma" -> ToString[mm, InputForm], "ws" -> cs["ws"]|>];
cadTime[cs_] := Module[{t, mm},
  {t, mm} = AbsoluteTiming[TimeConstrained[cadIn[cs["in"]], 20, $TimedOut]];
  If[t < 0.05, t = First[AbsoluteTiming[Do[cadIn[cs["in"]], {20}]]]/20];
  <|"id" -> cs["id"], "mma_seconds" -> If[mm === $TimedOut, 20., t]|>];
cadRun[cs_] := Join[cadCheck[cs], cadTime[cs]];
cadExport[file_, rows_] := Export[file, <|"system" -> $Version, "date" -> DateString["ISODate"], "results" -> rows|>, "JSON"];
