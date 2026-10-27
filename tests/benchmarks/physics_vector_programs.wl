Module[{vs,objective,rows={},answer,times,ok,n,kind,cases,x,y,s,exprs,d,bench},
 SetAttributes[bench,HoldRest];
 bench[name_,body_,verify_]:=Module[{initial},
 initial=TimeConstrained[body,25,$Failed];
 If[initial===$Failed,AppendTo[rows,<|"name"->name,"verified"->False,"status"->"first_call_timeout"|>];Return[]];
 times=Table[First@AbsoluteTiming[answer=body;],{7}];
 AppendTo[rows,<|"name"->name,"seconds"->Median[times],"samples"->times,"verified"->TrueQ[verify]|>]];
 cases={{"diagonal",1000},{"chain",300},{"band2",300},{"dense",20},{"dense",100},{"dense",300},{"dense",400}};
 Do[
 {kind,n}=spec;vs=Table[Unique["vectorBench"],{n}];
 objective=Sum[i(vs[[i]]-1)^2,{i,n}];
 If[MemberQ[{"chain","band2"},kind],objective+=Total[Differences[vs]^2]];
 If[kind=="band2",objective+=Total[(Drop[vs,2]-Drop[vs,-2])^2]];
 If[kind=="dense",objective+=Total[vs-1]^2];
 bench[kind<>ToString[n],FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]]<10^-12 && Max[Abs[(vs/.answer[[2]])-1]]<10^-9 && Max[Abs[D[objective,{vs}]/.answer[[2]]]]<10^-8],
 {spec,cases}];
 s=Sin[x+y]+Cos[x-y];exprs=Table[i*s+s^2,{i,1000}];
 Do[bench["shared1000d"<>ToString[d],N[exprs/.{x->0,y->0},If[d==15,MachinePrecision,d]],Max[Abs[answer-Range[2,1001]]]<10^-12],{d,{15,50}}];
 vs=Table[Unique["vectorIndependent"],{1000}];exprs=Sin[vs]+vs^2;
 bench["independent1000",N[exprs/.Thread[vs->0]],Max[Abs[answer]]<10^-12];
 Export["/Users/k0959535/Dropbox/Programming/2026 WolfSymb/tests/benchmarks/physics_vector_programs_mathematica.json",<|"version"->$Version,"system"->$System,"repetitions"->7,"validation"->"Outside timing; FindMinimum omits the WolfSymb curvature report. Vector cases use N after symbolic replacement, not Compile.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["seconds"],#["verified"]}&/@rows),{"case","seconds","verified"}],Frame->All]
]
