(* Matched full-output Radau controls. Run via an existing Wolfbook kernel.
   PhysicsN5GCases entries: {states,digits,stages,method}. *)
Module[{run,bounded,rows,old,case,n,d,s,method,one,runs,offset=If[ValueQ[PhysicsN5GGoalOffset],PhysicsN5GGoalOffset,8],path},
 path=FileNameJoin[{DirectoryName[$InputFileName],If[offset==8,"physics_n5g_mathematica.json","physics_n5g_mathematica_qualified.json"]}];
 run[n_,d_,s_,method_] := Module[{u,t,eq,sol,values,xs,end=If[d==200,1/10^6,1/20],elapsed,error,truth,wp=d+Max[25,s+12]},
   elapsed=First@AbsoluteTiming[
     u=Table[Unique["n5gy"],{n}];xs=Table[end*k/64,{k,64}];
     eq=Join[{u[[1]]'[t]==-20*u[[1]][t]},Table[u[[i]]'[t]==-20*u[[i]][t]+u[[i-1]][t],{i,2,n}],Table[u[[i]][0]==1,{i,n}]];
     sol=NDSolveValue[eq,u,{t,0,end},WorkingPrecision->wp,AccuracyGoal->d-offset,PrecisionGoal->d-offset,
       Method->If[method=="Automatic",Automatic,{"Extrapolation",Method->"LinearlyImplicitEuler"}],InterpolationOrder->All,MaxSteps->10000];
     If[!MatchQ[sol,{__InterpolatingFunction}]||!And@@(#["Domain"][[1,1]]<=0 && #["Domain"][[1,2]]>=end-10^(-wp+3)&/@sol),Return[$Failed]];
     values=Table[N[(#[x]&/@sol),d],{x,xs}]];
   truth=Table[With[{xx=N[x,d+50]},Exp[-20*xx]Accumulate[FoldList[#1*xx/#2&,N[1,d+50],Range[n-1]]]],{x,xs}];
   error=Max[Abs[Flatten[values-truth]]];
   <|"seconds"->elapsed,"max_error"->ToString[error,InputForm],"passed"->TrueQ[error<10^(-d+6)],"output_values"->64*n|>
 ];
 bounded[n_,d_,s_,method_] := Block[{$MessageList={}},Module[{r},
   r=TimeConstrained[MemoryConstrained[Quiet[Check[run[n,d,s,method],$Failed]],512*1024^2,"memory_limit"],15,"time_limit"];
   If[AssociationQ[r],r,<|"passed"->False,"reason"->ToString[r,InputForm],"messages"->(ToString[#,InputForm]&/@$MessageList)|>]
 ]];
 old=If[FileExistsQ[path],Import[path,"RawJSON"],<||>];rows=Lookup[old,"cases",{}];
 Do[{n,d,s,method}=case;one=bounded[n,d,s,method];
   If[TrueQ[one["passed"]],runs=Table[bounded[n,d,s,method],{3}];
     one=If[And@@(TrueQ[#["passed"]]&/@runs),<|"status"->"passed","median_seconds"->Median[Lookup[runs,"seconds"]],"runs"->runs|>,
       <|"status"->"failed_or_limited","runs"->runs|>],one=<|"status"->"failed_or_limited","warmup"->one|>];
   one=Join[<|"states"->n,"digits"->d,"stages"->s,"goal"->d-offset,"method"->method|>,one];
   rows=Select[rows,!({#["states"],#["digits"],#["stages"],#["method"]}===case)&];AppendTo[rows,one];
   Export[path,<|"version"->$Version,"date"->"2026-10-28","scope"->"symbolic preparation + NDSolveValue + 64 full-state outputs; analytic oracle outside timing; one warm-up and three measured runs; 15 seconds / 512 MiB additional memory per run","cases"->rows|>,"RawJSON"],
   {case,PhysicsN5GCases}];
 Grid[Prepend[({#["states"],#["digits"],#["stages"],#["method"],#["status"],Lookup[#,"median_seconds","unavailable"]}&/@rows),{"states","digits","stages","method","status","seconds"}],Frame->All]
]
