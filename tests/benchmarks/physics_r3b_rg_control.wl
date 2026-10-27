(* Reviewed authored Stage 7 transcription; frozen spectators, no original events. *)
Module[{directory=DirectoryName[$InputFileName], rows={}, vars, rhs, t, u, v, solution, seconds, wp, eq, raw},
 Block[{PhysicsStage7`rgVariables,PhysicsStage7`rgRhs},
  Get[FileNameJoin[{directory,"physics_stage7_rg_rhs.wl"}]];
  vars=PhysicsStage7`rgVariables;
  rhs=PhysicsStage7`rgRhs[[{5,6}]] /. Thread[Delete[vars,{{5},{6}}]->1];
  rhs=rhs /. {vars[[5]]->u[t],vars[[6]]->v[t]};
  eq=Join[Thread[{u'[t],v'[t]}==rhs],{u[0]==1,v[0]==1}];
  Do[
   raw=TimeConstrained[AbsoluteTiming[
    solution=With[{equations=eq,precision=wp},NDSolveValue[equations,{u,v},{t,-1/10,0},WorkingPrecision->precision,AccuracyGoal->precision-15,PrecisionGoal->precision-15,InterpolationOrder->All]];
    Table[ToString[#[x],InputForm]& /@ solution,{x,{-1/10,-1/15,-1/30}}]],60,$Aborted];
   AppendTo[rows,If[raw===$Aborted,<|"workingPrecision"->wp,"status"->"timeout"|>,<|"workingPrecision"->wp,"status"->"completed","secondsIncludingSamples"->raw[[1]],"values"->raw[[2]],"domains"->ToString[#["Domain"]& /@ solution,InputForm]|>]],
   {wp,{45,65}}]];
 Export[FileNameJoin[{directory,"physics_r3b_rg_mathematica.json"}],<|"version"->$Version,"date"->"2026-10-27","times"->{"-1/10","-1/15","-1/30"},"reduction"->"Normalized yt and yb only; other 18 states frozen at one; gy UV fixed; g2=g3=0; no events; backward 0.1", "rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["workingPrecision"],#["status"],Lookup[#,"secondsIncludingSamples",Missing[]],Lookup[#,"values",Missing[]]}& /@ rows),{"precision","status","seconds","samples"}],Frame->All]
]
