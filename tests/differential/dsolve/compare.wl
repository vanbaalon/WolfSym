(* Compare WolfSymb dsolve solutions (mathematica_input.wl, written by run.py) with DSolve on the same equations.
   Load both files in a Wolfbook kernel and run runCases[from, to]; results are collected in $results.
   Agreement: after fixing the constants by initial conditions at the regular point x0 = 2/5 (y(x0) = 2/3 for first
   order; y = 1, y' = 0 and y = 0, y' = 1 for second order) both solutions give the same values at x1 = 3/5
   (implicit WolfSymb solutions: F(x1, y_Mathematica(x1)) = F(x0, y0)). *)
$x0 = 2/5; $x1 = 3/5; $tol = 10^-6;

ClearAll[icValues];
(* values of the general solution `sol` (an expression in x and constants cs) at x1 for the initial data *)
icValues[sol_, cs_List, order_, data_List] := Module[{f, eqs, rules},
  f[t_] = sol /. x -> t;
  eqs = MapIndexed[(Derivative[#2[[1]] - 1][f][$x0] == #1) &, data];
  rules = Quiet@Check[Solve[eqs, cs], $Failed];
  If[rules === $Failed || rules === {} || ! FreeQ[rules, Solve], rules = Quiet@Check[NSolve[N[eqs, 30], cs], $Failed]];
  If[rules === $Failed || rules === {}, Return[$Failed]];
  rules = rules /. (lhs_ -> rhs_) :> (lhs -> (rhs /. ConditionalExpression[v_, _] :> v /. C[_] -> 0));   (* principal branch of periodic parameters *)
  Quiet[N[(sol /. x -> $x1) /. rules, 20]]
];

ClearAll[sameSet];
sameSet[a_List, b_List] := And @@ (Function[v, AnyTrue[b, Abs[v - #] < $tol &]] /@ a) && And @@ (Function[v, AnyTrue[a, Abs[v - #] < $tol &]] /@ b);
subSet[a_List, b_List] := And @@ (Function[v, AnyTrue[b, Abs[v - #] < $tol &]] /@ a);

ClearAll[solveConst, member, firstOrderCmp];
solveConst[expr0_, c_, v0_] := Module[{r},
  r = Quiet@Check[Solve[(expr0 /. x -> $x0) == v0, c], $Failed];
  If[r === $Failed || r === {} || ! FreeQ[r, Solve], r = Quiet@Check[NSolve[N[(expr0 /. x -> $x0) == v0, 30], c], $Failed]];
  If[r === $Failed, $Failed, r /. (l_ -> rr_) :> (l -> (rr /. ConditionalExpression[v_, _] :> v /. C[_] -> 0))]];
(* is every member (constant fixed to a sample value) of family A a member of family B? *)
member[A_List, ca_, B_List, cb_] := Module[{res},
  res = Table[Module[{v0, v1, sols},
     v0 = N[(a /. {ca -> val, x -> $x0}), 30]; v1 = N[(a /. {ca -> val, x -> $x1}), 30];
     sols = Table[solveConst[b, cb, v0], {b, B}];
     If[MemberQ[sols, $Failed], "ic-failed",
      If[AnyTrue[Flatten[Table[Quiet[N[(B[[i]] /. x -> $x1) /. sols[[i]], 20]], {i, Length[B]}]], Abs[# - v1] < $tol &], "yes", "no"]]],
    {a, A}, {val, {2/3, -3/5}}];
  Flatten[res]];
firstOrderCmp[ours_, mSols_] := Module[{a, b},
  a = member[ours, C1, mSols, C[1]]; b = member[mSols, C[1], ours, C1];
  Which[MemberQ[a, "ic-failed"] || MemberQ[b, "ic-failed"], "ic-failed",
   AllTrue[a, # === "yes" &] && AllTrue[b, # === "yes" &], "agree",
   AllTrue[a, # === "yes" &], "ours-subset", AllTrue[b, # === "yes" &], "mathematica-subset", True, "differ"]];

ClearAll[cmpCase];
cmpCase[name_, eq_, ours_List, order_, implicit_] := Module[
  {tm, ds, mStatus, mSols, datas, agree = {}, oursValid = Missing[], verdict, mConsts, oConsts, res},
  {tm, ds} = AbsoluteTiming[TimeConstrained[Quiet@DSolve[eq, y[x], x], 25, $Failed]];
  mStatus = Which[ds === $Failed, "timeout", ds === {} || ! FreeQ[ds, DSolve], "unsolved",
    ! FreeQ[ds, Solve] || ! FreeQ[ds, InverseFunction], "implicit", True, "solved"];
  datas = If[order == 1, {{2/3}}, {{1, 0}, {0, 1}}];
  oConsts = {C1, C2}[[1 ;; order]];
  verdict = "n/a";
  If[mStatus === "implicit" && ours =!= {} && ! implicit && order == 1,
   (* Mathematica's relation G(x, y) == C[1]: G must be constant along each explicit WolfSymb solution *)
   Module[{G, c},
    G = First[Cases[ds, Solve[Equal[l_, _], ___] :> l, Infinity], $Failed];
    verdict = If[G === $Failed, "n/a", If[AllTrue[Flatten[Table[(D[G /. y[x] -> s /. C1 -> 2/3, x] /. x -> #) & /@ {$x0, $x1}, {s, ours}]],
        Abs[N[#, 20]] < $tol &], "agree", "differ"]]]];
  If[mStatus === "solved" && ours =!= {},
   mSols = (y[x] /. ds);
   mConsts = {C[1], C[2]}[[1 ;; order]];
   If[! FreeQ[mSols, Inactive] || ! FreeQ[mSols, Root], verdict = "m-uncomparable",
   If[! implicit && order == 1, verdict = firstOrderCmp[ours, mSols],
   If[! implicit,
    (* explicit: compare value sets for each initial datum *)
    agree = Table[
      Module[{o, m},
       o = Flatten[Table[icValues[s, oConsts, order, d], {s, ours}]];
       m = Flatten[Table[icValues[s, mConsts, order, d], {s, mSols}]];
       If[o === $Failed || m === $Failed || MemberQ[o, $Failed] || MemberQ[m, $Failed], "ic-failed",
        Which[sameSet[o, m], "agree", subSet[o, m], "ours-subset", subSet[m, o], "mathematica-subset", True, "differ"]]],
      {d, datas}];
    verdict = Which[MemberQ[agree, "ic-failed"], "ic-failed", AllTrue[agree, # === "agree" &], "agree",
      AllTrue[agree, MemberTrue[{"agree", "ours-subset", "mathematica-subset"}, #] &], "partial", True, "differ"],
    (* implicit: F(x1, yM(x1)) == F(x0, y0) *)
    Module[{F, c0, vals},
     F = ours[[1]][[1]];
     c0 = N[F /. {x -> $x0, y[x] -> 2/3}, 20];
     (* Mathematica branches at x1 with y(x0) = 2/3 *)
     vals = Flatten[Table[icValues[s, mConsts, 1, {2/3}], {s, mSols}]];
     verdict = If[MemberQ[vals, $Failed], "ic-failed",
       If[AnyTrue[vals, Abs[N[F /. {x -> $x1, y[x] -> #}, 20] - c0] < $tol &], "agree", "differ"]]]]]];
   ];
  <|"name" -> name, "mathematica" -> mStatus, "mSeconds" -> Round[tm, 0.001], "verdict" -> ToString[verdict],
    "detail" -> ToString[agree, InputForm], "mLeafCount" -> If[ds === $Failed, 0, LeafCount[ds]]|>
];
MemberTrue[l_List, e_] := MemberQ[l, e];

saveResults[path_] := Export[path, $results, "JSON"];
