Module[{vs,objective,rows={},answer,times,n,kind,cases,aa,bench,first},
 SetAttributes[bench,HoldRest];
 bench[name_,body_,verify_]:=Module[{},
 first=First@AbsoluteTiming[answer=TimeConstrained[body,25,$Failed];];
 If[answer===$Failed,AppendTo[rows,<|"name"->name,"verified"->False,"status"->"first_call_timeout"|>];Return[]];
 If[!TrueQ[verify],AppendTo[rows,<|"name"->name,"verified"->False,"status"->"first_call_validation_failed"|>];Return[]];
 times=Table[First@AbsoluteTiming[answer=body;],{7}];
 AppendTo[rows,<|"name"->name,"first_call_seconds"->first,"seconds"->Median[times],"samples"->times,"verified"->TrueQ[verify]|>]];
 cases={{"diagonal",1000},{"chain",300},{"band2",300},{"dense",20},{"dense",100},{"dense",300},{"dense",400},{"fullDense",100},{"dense",600},{"fullDense",200},{"quartic",40}};
 Do[
 {kind,n}=spec;vs=Table[Unique["traversalPrep"],{n}];
 objective=Sum[i(vs[[i]]-1)^2,{i,n}];
 If[MemberQ[{"chain","band2"},kind],objective+=Total[Differences[vs]^2]];
 If[kind=="band2",objective+=Total[(Drop[vs,2]-Drop[vs,-2])^2]];
 If[kind=="dense",objective+=Total[vs-1]^2];
 If[kind=="quartic",objective+=(Total[vs-1]/n)^4];
 If[kind=="fullDense",
 aa=Table[If[i==j,0,1+Mod[(Min[i,j]+2)(Max[i,j]+7)+i*j,11]],{i,0,n-1},{j,0,n-1}];
 Do[aa[[i,i]]=1+Total[Abs[aa[[i]]]],{i,n}];
 objective=Sum[aa[[i,j]](vs[[i]]-1)(vs[[j]]-1),{i,n},{j,i,n}]];
 bench[kind<>ToString[n],FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]]<10^-10 && Max[Abs[(vs/.answer[[2]])-1]]<10^-9 && Max[Abs[D[objective,{vs}]/.answer[[2]]]]<10^-8],
 {spec,cases}];
 Export["/Users/k0959535/Dropbox/Programming/2026 WolfSymb/tests/benchmarks/physics_preparation_traversal_mathematica.json",<|"version"->$Version,"system"->$System,"repetitions"->7,"methodology"->"Fresh symbols per case; first and seven warm FindMinimum calls. Objective construction and validation outside timing. No full curvature report in the Mathematica timer.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["first_call_seconds"],#["seconds"],#["verified"]}&/@rows),{"case","first seconds","warm seconds","verified"}],Frame->All]
]
