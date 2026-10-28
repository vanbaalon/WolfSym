(* Bounded N5b full-output reference, through the existing Wolfbook kernel.
   PhysicsN5BCases contains {kind,states,digits,method}; method is "Automatic" or "Extrapolation". *)
Module[{run,bounded,rows,old,case,n,d,kind,method,one,runs,path=FileNameJoin[{DirectoryName[$InputFileName],"physics_n5b_mathematica.json"}]},
 run[kind_,n_,d_,method_] := Module[{u,t,eq,sol,values,xs,end,elapsed,error,truth,wp=d+50},
   elapsed=First@AbsoluteTiming[
     end=If[kind=="linear",1/4,1/8];u=Table[Unique["n5by"],{n}];xs=Table[end*k/64,{k,64}];
     eq=Join[If[kind=="linear",Join[{u[[1]]'[t]==u[[1]][t]},Table[u[[i]]'[t]==u[[i]][t]+u[[i-1]][t],{i,2,n}]],
       Table[u[[i]]'[t]==u[[1]][t]*u[[i]][t],{i,n}]],Table[u[[i]][0]==1,{i,n}]];
     sol=NDSolveValue[eq,u,{t,0,end},WorkingPrecision->d+20,AccuracyGoal->d-6,PrecisionGoal->d-6,
       Method->If[method=="Automatic",Automatic,{"Extrapolation",Method->"ExplicitModifiedMidpoint"}],InterpolationOrder->All,MaxSteps->10000];
     If[!MatchQ[sol,{__InterpolatingFunction}]||!And@@(#["Domain"][[1,2]]>=end&/@sol),Return[$Failed]];
     values=Table[N[(#[x]&/@sol),d],{x,xs}]];
   truth=If[kind=="linear",Table[With[{xx=N[x,wp]},Exp[xx]Accumulate[FoldList[#1*xx/#2&,N[1,wp],Range[n-1]]]],{x,xs}],
     Table[ConstantArray[1/(1-N[x,wp]),n],{x,xs}]];
   error=Max[Abs[Flatten[values-truth]]];
   <|"seconds"->elapsed,"max_error"->ToString[error,InputForm],"passed"->TrueQ[error<10^(-d+10)],"output_values"->64*n|>
 ];
 bounded[kind_,n_,d_,method_] := Block[{$MessageList={}},Module[{r},
   r=TimeConstrained[MemoryConstrained[Quiet[Check[run[kind,n,d,method],$Failed]],512*1024^2,"memory_limit"],15,"time_limit"];
   If[AssociationQ[r],r,<|"passed"->False,"reason"->ToString[r,InputForm],"messages"->(ToString[#,InputForm]&/@$MessageList)|>]
 ]];
 old=If[FileExistsQ[path],Import[path,"RawJSON"],<||>];rows=Lookup[old,"cases",{}];
 Do[{kind,n,d,method}=case;one=bounded[kind,n,d,method];
   If[TrueQ[one["passed"]],runs=Table[bounded[kind,n,d,method],{3}];
     one=If[And@@(TrueQ[#["passed"]]&/@runs),<|"status"->"passed","median_seconds"->Median[Lookup[runs,"seconds"]],"runs"->runs|>,
       <|"status"->"failed_or_limited","runs"->runs|>],one=<|"status"->"failed_or_limited","warmup"->one|>];
   one=Join[<|"kind"->kind,"states"->n,"digits"->d,"method"->method|>,one];
   rows=Select[rows,!({#["kind"],#["states"],#["digits"],#["method"]}===case)&];AppendTo[rows,one];
   Export[path,<|"version"->$Version,"date"->"2026-10-28","scope"->"symbolic preparation + NDSolveValue + 64 full-state outputs; oracle outside timing; one warm-up and three measured runs; 15 seconds / 512 MiB additional memory per run","cases"->rows|>,"RawJSON"],
   {case,PhysicsN5BCases}];
 Grid[Prepend[({#["kind"],#["states"],#["digits"],#["method"],#["status"],Lookup[#,"median_seconds","unavailable"]}&/@rows),{"kind","states","digits","method","status","seconds"}],Frame->All]
]
