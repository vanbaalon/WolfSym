(* Authored comparisons only: existing Wolfbook kernel; never evaluate source notebooks. *)
Module[{x10,a10,u10,n10,start10,end10,rows10={},make10,run10,v10,t10,exp10},
 make10[name_]:=Switch[name,
 "oscillator",{{{0,1},{-1,0}},0,1},
 "companion8",{Join[Table[Table[Boole[j==i+1],{j,8}],{i,7}],{{-1,0,0,0,0,0,0,0}}],0,1},
 "period4",{Join[Table[Table[Boole[j==i+1],{j,4}],{i,3}],{{24/(625 x10^3 (1-x10)),(1-72 x10/5)/(x10^3 (1-x10)),(7-72 x10/5)/(x10^2 (1-x10)),(6-8 x10)/(x10 (1-x10))}*(-1)}],1/4,1/2}];
 (* Derive the companion directly to prevent hand-transcription errors. *)
 Do[
  {a10,start10,end10}=make10[name10];
  If[name10=="period4",Module[{th10,op10,f10,cs10},
    th10[q_]:=x10 D[q,x10];
    op10=Nest[th10,f10[x10],4]-x10 Fold[(th10[#1]+#2 #1)&,f10[x10],{1/5,2/5,3/5,4/5}];
    cs10=Table[Coefficient[Expand[op10],D[f10[x10],{x10,k}]],{k,0,4}];
    a10[[-1]]=-Most[cs10]/Last[cs10]]];
  n10=Length[a10];
  Do[
    run10[]:=Module[{sol10},sol10=NDSolveValue[{u10'[x10]==a10.u10[x10],u10[start10]==IdentityMatrix[n10]},u10,{x10,start10,end10},WorkingPrecision->(d10+20),AccuracyGoal->(d10+5),PrecisionGoal->(d10+5),Method->"Extrapolation",InterpolationOrder->All,MaxSteps->100000];sol10[end10]];
    v10=Check[run10[],$Failed];If[v10===$Failed,Return["Benchmark failed; no export"]];t10=Median[Table[First[AbsoluteTiming[run10[]]],{5}]];
    exp10=If[name10=="period4",Null,Median[Table[First[AbsoluteTiming[MatrixExp[N[a10*(end10-start10),d10+20]]]],{5}]]];
    AppendTo[rows10,<|"name"->name10,"digits"->d10,"seconds"->t10,"matrix_exp_seconds"->exp10,"values"->Map[ToString[#,InputForm]&,v10,{2}],"matrix"->ToString[a10,InputForm]|>],
    {d10,{30,60}}],{name10,{"oscillator","period4","companion8"}}];
 Export["/Users/k0959535/Dropbox/Programming/2026 WolfSymb/tests/benchmarks/physics_stage10_mathematica.json",<|"version"->$Version,"methodology"->"Prepared matrix, full fundamental transport, median of five warm NDSolveValue solves plus endpoint; Extrapolation, InterpolationOrder All, WP=d+20, goals=d+5; numerical estimates, not certified balls.","rows"->rows10|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["digits"],#["seconds"]}&/@rows10),{"system","target digits","seconds"}],Frame->All]
]
