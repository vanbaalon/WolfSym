(* Use Block[{$Context="PhysicsN4AReference`",$ContextPath={"System`"}},Get[path]]
   through Wolfbook. Bounded machine shooting references, not collocation parity. *)
Module[{solve,bench,rows,path},
 solve[which_] := Module[{u,v,z,l,x,s,eq,vars,initial,values,truth,parameter=Null},
   Switch[which,
    "normalized_mode",
      vars={u,v,z,l};eq={u'[x]==v[x],v'[x]==-l[x]u[x],z'[x]==u[x]^2,l'[x]==0,u[0]==0,u[1]==0,z[0]==0,z[1]==1};
      initial={u[0]==0,v[0]==Sqrt[2.]Pi,z[0]==0,l[0]==9.5};truth=Sqrt[2.]Sin[Pi #]&,
    "boundary_layer",
      vars={u,v};eq={u'[x]==v[x],v'[x]==100v[x],u[0]==0,u[1]==1};
      initial={u[1]==1,v[1]==100};truth=(Exp[100(#-1)]-Exp[-100])/(1-Exp[-100])&,
    "unstable",
      vars={u,v};eq={u'[x]==v[x],v'[x]==400(u[x]-Sin[x])-Sin[x],u[0]==0,u[1]==Sin[1.]};
      initial={u[0]==0,v[0]==1};truth=Sin
   ];
   s=Check[NDSolveValue[eq,vars,{x,0,1},Method->{"BoundaryValues"->{"Shooting","StartingInitialConditions"->initial}},AccuracyGoal->11,PrecisionGoal->11,MaxSteps->100000],$Failed];
   If[s===$Failed,Return[$Failed]];
   values=Table[Through[s[t]],{t,0.,1.,.002}];
   If[!MatrixQ[values,NumericQ],Return[$Failed]];
   If[which=="normalized_mode",parameter=s[[4]][0.]];
   <|"max_value_error"->Max[Abs[values[[All,1]]-(truth /@ Range[0.,1.,.002])]],"parameter"->parameter,"full_output_points"->Length[values]|>
 ];
 bench[which_] := Module[{out,times,messages},
   Block[{$MessageList={}},out=TimeConstrained[MemoryConstrained[Quiet[solve[which]],256*1024*1024,$Failed],5,$Failed];messages=ToString[#,InputForm]& /@ $MessageList];
   If[!AssociationQ[out],Return[<|"case"->which,"status"->"failed_or_limited","messages"->messages,"note"->"Warnings, timeout or memory limit invalidate this reference"|>]];
   times=Table[First[AbsoluteTiming[out=TimeConstrained[Quiet[solve[which]],5,$Failed]]],{3}];
   If[!AssociationQ[out],Return[<|"case"->which,"status"->"failed_or_limited","messages"->messages,"note"->"Warnings, timeout or memory limit invalidate this reference"|>]];
   Join[<|"case"->which,"status"->If[out["max_value_error"]<10^-7,"passed_oracle","oracle_failed"],"seconds"->times,"median_seconds"->Median[times],"messages"->messages,"note"->"Warnings, timeout or memory limit invalidate this reference"|>,out]
 ];
 rows=bench /@ {"normalized_mode","boundary_layer","unstable"};
 path=FileNameJoin[{DirectoryName[$InputFileName],"physics_n4a_mathematica.json"}];
 Export[path,<|"version"->$Version,"scope"->"machine NDSolve shooting, warm complete solve plus 501-point state output; 3 repetitions; no independent defect audit","cases"->rows|>,"RawJSON"];
 Grid[Prepend[({#["case"],#["status"],Lookup[#,"median_seconds","unavailable"],Lookup[#,"max_value_error","unavailable"]}& /@ rows),{"Case","Status","Median seconds","Value error"}],Frame->All]
]
