(* Bounded full-output coupled linear flow; evaluated through the existing Wolfbook kernel.
   Set PhysicsN5ACases to a small list of {dimension, digits} before Get to run a batch. *)
Module[{run,rows={},case,n,d,path=FileNameJoin[{DirectoryName[$InputFileName],"physics_n5a_mathematica.json"}],old,one,results,times,bounded},
 run[n_,d_] := Module[{u,t,eq,sol,values,xs,elapsed,error,truth},
   elapsed=First@AbsoluteTiming[
     u=Table[Unique["n5y"],{n}];xs=Table[k/256,{k,64}];
     eq=Join[{u[[1]]'[t]==u[[1]][t]},Table[u[[i]]'[t]==u[[i]][t]+u[[i-1]][t],{i,2,n}],Table[u[[i]][0]==1,{i,n}]];
     sol=NDSolveValue[eq,u,{t,0,1/4},WorkingPrecision->d+20,AccuracyGoal->d-6,PrecisionGoal->d-6,Method->{"Extrapolation",Method->"ExplicitModifiedMidpoint"},InterpolationOrder->All,MaxSteps->10000];
     If[!MatchQ[sol,{__InterpolatingFunction}]||!And@@(#["Domain"][[1,2]]>=1/4&/@sol),Return[$Failed]];
     values=Table[N[(#[x]&/@sol),d],{x,xs}]];
   truth=Table[With[{xx=N[x,d+50]},Exp[xx]Accumulate[FoldList[#1*xx/#2&,N[1,d+50],Range[n-1]]]],{x,xs}];
   error=Max[Abs[Flatten[values-truth]]];
   <|"states"->n,"digits"->d,"seconds"->elapsed,"max_error"->ToString[error,InputForm],
     "passed"->TrueQ[error<10^(-d+10)],"output_values"->64*n|>
 ];
 bounded[n_,d_] := Block[{$MessageList={}},Module[{r},
   r=TimeConstrained[MemoryConstrained[Quiet[Check[run[n,d],$Failed]],512*1024^2,"memory_limit"],30,"time_limit"];
   If[AssociationQ[r],r,<|"passed"->False,"reason"->ToString[r,InputForm],"messages"->(ToString[#,InputForm]&/@$MessageList)|>]
 ]];
 old=If[FileExistsQ[path],Import[path,"RawJSON"],<||>];rows=Lookup[old,"cases",{}];
 Do[n=case[[1]];d=case[[2]];
   one=bounded[n,d];
   If[AssociationQ[one]&&TrueQ[one["passed"]],
      results=Table[bounded[n,d],{3}];
      one=If[And@@(AssociationQ[#]&&TrueQ[#["passed"]]&/@results),
         <|"states"->n,"digits"->d,"status"->"passed","median_seconds"->Median[Lookup[results,"seconds"]],"runs"->results|>,
         <|"states"->n,"digits"->d,"status"->"failed_or_limited","runs"->results|>],
      one=<|"states"->n,"digits"->d,"status"->"failed_or_limited","warmup"->one|>];
   rows=Select[rows,!(#["states"]==n&&#["digits"]==d)&];AppendTo[rows,one];
   Export[path,<|"version"->$Version,"date"->"2026-10-28","scope"->"symbolic preparation + NDSolveValue Extrapolation/ExplicitModifiedMidpoint integration + 64 full-state outputs; analytic oracle outside timing; 1 warm-up, 3 measured runs; 30 seconds / 512 MiB each","cases"->rows|>,"RawJSON"],
   {case,PhysicsN5ACases}];
 Grid[Prepend[({#["states"],#["digits"],#["status"],Lookup[#,"median_seconds","unavailable"]}&/@rows),{"states","digits","status","seconds"}],Frame->All]
]
