Module[{vs,objective,rows={},answer,times,ok,n,kind,sizes},
 Do[
 sizes=Switch[kind,"diagonal"|"chain",{20,100,300,1000},"band2",{100,300},"dense",{20,100,300}];
 Do[
 vs=Table[Unique["structuredX"],{n}];
 objective=Sum[i(vs[[i]]-1)^2,{i,n}];
 If[MemberQ[{"chain","band2"},kind],objective+=Total[Differences[vs]^2]];
 If[kind=="band2",objective+=Total[(Drop[vs,2]-Drop[vs,-2])^2]];
 If[kind=="dense",objective+=Total[vs-1]^2];
 answer=TimeConstrained[FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8],25,$Failed];
 If[answer===$Failed,AppendTo[rows,<|"name"->kind<>ToString[n],"verified"->False|>];Continue[]];
 times=Table[First@AbsoluteTiming[answer=FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8];],{7}];
 ok=TrueQ[Abs[answer[[1]]]<10^-12 && Max[Abs[(vs/.answer[[2]])-1]]<10^-9 && Max[Abs[D[objective,{vs}]/.answer[[2]]]]<10^-8];
 AppendTo[rows,<|"name"->kind<>ToString[n],"seconds"->Median[times],"samples"->times,"verified"->ok,"point_error"->Max[Abs[(vs/.answer[[2]])-1]]|>],
 {n,sizes}],{kind,{"diagonal","chain","band2","dense"}}];
 Export["/Users/k0959535/Dropbox/Programming/2026 WolfSymb/tests/benchmarks/physics_structured_hessian_mathematica.json",<|"version"->$Version,"system"->$System,"repetitions"->7,"validation"->"Outside timing; FindMinimum does not return a full curvature classification.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["seconds"],#["verified"]}&/@rows),{"case","seconds","verified"}],Frame->All]
]
