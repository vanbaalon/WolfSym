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
    True, With[{v = cadIn[cs["vars"]]}, Replace[TimeConstrained[Resolve[ForAll[v, Equivalent[ws, mm]], Reals], 20,
      "check-timeout"], "check-timeout" :> cadSplitCheck[ws, If[cs["kind"] === "cd", cadInput[cs], mm], v]]]];
  <|"id" -> cs["id"], "check" -> If[StringQ[chk], chk, ToString[chk, InputForm]], "mma_leaves" -> LeafCount[mm],
    "ws_leaves" -> LeafCount[ws], "mma" -> ToString[mm, InputForm], "ws" -> cs["ws"]|>];
(* When Resolve times out (large 4- and 5-variable decompositions): FindInstance proves ws => g and g => ws (g the
   input formula of a decomposition, else Mathematica's result); g && !ws is split along the top-level disjuncts
   c_i && r_i of ws, c_i the conjuncts in the first variable alone (g && c_i && !r_i for each i, and
   g && !(c_1 || c_2 || ...)). FindInstance over the reals is exact for polynomial input: {} proves emptiness. A point
   found for a piece is a counterexample only if it satisfies g and not ws (checked exactly). *)
cadInput[cs_] := Quiet[Block[{$Context = "cadW`", $ContextPath = {"System`", "cadW`"}},
  ToExpression[cs["in"], InputForm, Hold]], General::shdw] /. Hold[h_[f_, ___]] :> f;
cadTruth[e_, pt_] := TrueQ[FullSimplify[RootReduce[e /. pt]]];
cadSplitCheck[ws_, g_, v_] := Module[{fi, parts, a, b, split, bad},
  fi[e_] := TimeConstrained[FindInstance[e, v, Reals], 30, $TimedOut];
  a = fi[ws && ! g];
  parts = If[Head[ws] === Or, List @@ ws, {ws}];
  split[p_] := If[Head[p] === And,
    With[{c = Select[List @@ p, FreeQ[#, Alternatives @@ Rest[v]] &]},
      {And @@ c, And @@ Complement[List @@ p, c]}], {True, p}];
  b = Join[fi[g && #[[1]] && ! #[[2]]] & /@ (split /@ parts), {fi[g && ! (Or @@ (First /@ (split /@ parts)))]}];
  bad = Select[Join[If[ListQ[a], a, {}], Join @@ Select[b, ListQ]],
    (cadTruth[g, #] =!= cadTruth[ws, #]) &];
  Which[a === {} && AllTrue[b, # === {} &], "True (FindInstance)",
    bad =!= {}, "False (counterexample " <> ToString[First[bad], InputForm] <> ")",
    a === $TimedOut || MemberQ[b, $TimedOut], "check-timeout",
    True, "check-inconclusive"]];
cadTime[cs_] := Module[{t, mm},
  {t, mm} = AbsoluteTiming[TimeConstrained[cadIn[cs["in"]], 20, $TimedOut]];
  If[t < 0.05, t = First[AbsoluteTiming[Do[cadIn[cs["in"]], {20}]]]/20];
  <|"id" -> cs["id"], "mma_seconds" -> If[mm === $TimedOut, 20., t]|>];
cadRun[cs_] := Join[cadCheck[cs], cadTime[cs]];
cadExport[file_, rows_] := Export[file, <|"system" -> $Version, "date" -> DateString["ISODate"], "results" -> rows|>, "JSON"];
