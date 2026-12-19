(* LibraryLink functions: series linear in many parameters, aborts.
   wolframscript -file tests/mathematica/ws_library.wls [path of WolfSymbLink.dylib] *)
If[Length[$ScriptCommandLine] > 1, WolfSymb`$WolfSymbLibrary = $ScriptCommandLine[[2]]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "mathematica", "WolfSymb.wl"}]];
SeedRandom[5];
ansatz[n_] := Sum[cR[i] Sum[RandomInteger[{-99, 99}] S^k T^(8 - k), {k, 0, 8}]/(-S - T)^6, {i, n}];
fails = {};
check[name_, ok_] := (Print[If[TrueQ[ok], "ok    ", "FAIL  "], name]; If[! TrueQ[ok], AppendTo[fails, name]]);

(* feedback item 19: expansion at a regular point and at the pole *)
c = ansatz[20];
check["equals Series at S = 1", Together[Normal[WSSeries[c, {S, 1, 9}]] - Normal[Series[c, {S, 1, 9}]]] === 0];
check["equals Series at the pole", Together[Normal[WSSeries[c, {S, -T, 2}]] - Normal[Series[c, {S, -T, 2}]]] === 0];
Do[c = ansatz[n]; Print["      n = ", n, ": ", First[AbsoluteTiming[r = WSSeries[c, {S, 1, 9}]]], " s"], {n, {5, 40, 160, 640, 1398}}];
check["1398 parameters", Head[r] === SeriesData && Together[
   Coefficient[SeriesCoefficient[r, 3], cR[700]] - SeriesCoefficient[Coefficient[c, cR[700]], {S, 1, 3}]] === 0];

(* TimeConstrained reaches the library; the parameters sit in a denominator, so this one is slow *)
hard = 1/(Sum[cR[i] S^Mod[i, 5] T^Mod[i, 7], {i, 60}])^3;
{t, a} = AbsoluteTiming[TimeConstrained[WSSeries[hard, {S, 1, 9}], 1, "stopped"]];
Print["      stopped after ", t, " s"];
check["TimeConstrained stops the library", a === "stopped" && t < 4];
check["the library works afterwards", Normal[WSSeries[Exp[x], {x, 0, 2}]] === 1 + x + x^2/2];
Print[If[fails === {}, "all passed", Row[{"failed: ", fails}]]];
Exit[Length[fails]];
