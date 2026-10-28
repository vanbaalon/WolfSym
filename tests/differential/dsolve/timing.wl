(* Mathematica side of timing.py (wave 9, W9-3): DSolve on the corpus equations of mathematica_input.wl.
   "seconds": the median of 5 runs without clearing caches (the first of them included); "cold": the median of 3 runs
   with ClearSystemCache[] before each (ClearSystemCache also drops internal tables, so "cold" overstates Mathematica's
   cost; the comparison uses "seconds"). One run only when the first takes more than 0.5 s. Through Wolfbook (the
   kernel's $Context may be another package's, so load in Global`):
     Block[{$Context = "Global`", $ContextPath = {"System`", "Global`"}}, Get[".../mathematica_input.wl"]; Get[".../timing.wl"]];
     dsolveTimingRun[1, 20]; ...; dsolveTimingExport[] *)
dsolveTimingDir = DirectoryName[$InputFileName];
If[! AssociationQ[dsolveTimingRows], dsolveTimingRows = <||>];

dsolveTimingCase[{name_, eq_, ___}] := Module[{one, t1, ts, cold},
  one[] := First@AbsoluteTiming[TimeConstrained[Quiet@DSolve[eq, y[x], x], 20, $Failed]];
  t1 = one[];
  ts = If[t1 > 0.5, {t1}, Join[{t1}, Table[one[], {4}]]];
  cold = If[t1 > 0.5, {t1}, Table[ClearSystemCache[]; one[], {3}]];
  dsolveTimingRows[name] = <|"name" -> name, "seconds" -> Median[ts], "samples" -> ts, "cold" -> Median[cold]|>;
  {name, Median[ts], Median[cold]}];

dsolveTimingRun[a_, b_] := dsolveTimingCase /@ $cases[[a ;; Min[b, Length[$cases]]]];

dsolveTimingExport[] := Export[FileNameJoin[{dsolveTimingDir, "timing_mathematica.json"}], Values[dsolveTimingRows], "RawJSON"];
