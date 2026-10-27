(* Authored smooth variational equations; no downloaded notebook execution. *)
Module[{rows={},dir=DirectoryName[$InputFileName],n,d,ps,t,y,ss,rate,rhs,eq,sol,vals,raw,secs,error,xs,init,wp,goal,rep},
 Do[
  ps=Table[Unique["d3p"],{n}];y=Unique["d3y"];ss=Table[Unique["d3s"],{n}];
  rate=Sum[ps[[i]]/i,{i,n}];rhs=rate*y[t]^2;xs=Table[k/192,{k,1,192}];wp=If[d==15,MachinePrecision,d+20];goal=If[d==15,11,24];
  raw=TimeConstrained[MemoryConstrained[
   secs=First@AbsoluteTiming[
    eq=Join[{y'[t]==rhs,y[0]==1},Table[ss[[j]]'[t]==2*rate*y[t]*ss[[j]][t]+D[rhs,ps[[j]]],{j,n}],Table[ss[[j]][0]==0,{j,n}]]/.Thread[ps->ConstantArray[1/(10*n),n]];
    sol=With[{e=eq,u=Join[{y},ss],p=wp,g=goal},NDSolveValue[e,u,{t,0,1},WorkingPrecision->p,AccuracyGoal->g,PrecisionGoal->g,InterpolationOrder->All,MaxSteps->100000]];
    If[!MatchQ[sol,{__InterpolatingFunction}]||!And@@(#["Domain"][[1,2]]>=1&/@sol),Throw["partial"]];
    vals=Table[N[(#[x]&/@Rest[sol]),d],{x,xs}]];
   rate=Sum[1/(10*n*j),{j,n}];
   error=Max[Abs[Flatten[vals-Table[N[x/(j*(1-rate*x)^2),80],{x,xs},{j,n}]]]];
   <|"parameters"->n,"digits"->d,"repeat"->rep,"meets_target"->TrueQ[error<If[d==15,10^-7,10^-20]],"status"->"completed","seconds"->secs,"maxError"->ToString[error,InputForm],"samples"->192|>,512*1024^2,$Aborted],45,$Aborted];
  AppendTo[rows,If[raw===$Aborted,<|"parameters"->n,"digits"->d,"status"->"time_or_memory_limit"|>,raw]];
  Export[FileNameJoin[{dir,"physics_d3_dense_mathematica.json"}],<|"version"->$Version,"date"->"2026-10-27","method"->"NDSolveValue Automatic on authored variational equations; entire preparation/solve/192 sensitivity queries timed", "rows"->rows|>,"RawJSON"],
  {n,{1,4,20}},{d,{15,30}},{rep,0,3}];
 Grid[Prepend[({#["parameters"],#["digits"],#["status"],Lookup[#,"seconds",Null],Lookup[#,"maxError",Null]}&/@rows),{"parameters","digits","status","seconds","error"}],Frame->All]
]
