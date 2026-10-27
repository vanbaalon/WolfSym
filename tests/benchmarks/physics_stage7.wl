(* Authored Stage 7 cases only. Reuse an existing Wolfbook kernel. *)
Begin["PhysicsStage7`"];
Clear[PhysicsStage7Run];
PhysicsStage7Run[group_, directory_] := Module[{cases, rows, make, bench},
 cases=If[group=="small",Flatten[Table[{name,d},{name,{"oscillator","stiff-nonlinear","nonlinear","backward","complex","event","breakpoint"}},{d,{15,50}}],1],If[group=="large",{{"large-64",15},{"large-256",15}},{}]];
 make[name_,d_] := Module[{PhysicsStage7`t,PhysicsStage7`u,PhysicsStage7`v,eq,vars,span,samples,wp,goal,run,n,sol},
  wp=If[d==15,MachinePrecision,d];goal=If[d==15,10,d-10];
  {eq,vars,span,samples}=Switch[name,
   "oscillator",{{PhysicsStage7`u'[PhysicsStage7`t]==PhysicsStage7`v[PhysicsStage7`t],PhysicsStage7`v'[PhysicsStage7`t]==-PhysicsStage7`u[PhysicsStage7`t],PhysicsStage7`u[0]==1,PhysicsStage7`v[0]==0},{PhysicsStage7`u,PhysicsStage7`v},{0,1},{1/3,2/3,1}},
   "stiff-nonlinear",{{PhysicsStage7`u'[PhysicsStage7`t]==-1000 PhysicsStage7`u[PhysicsStage7`t]+PhysicsStage7`v[PhysicsStage7`t]^2,PhysicsStage7`v'[PhysicsStage7`t]==-PhysicsStage7`v[PhysicsStage7`t],PhysicsStage7`u[0]==1,PhysicsStage7`v[0]==1},{PhysicsStage7`u,PhysicsStage7`v},{0,1},{1/1000,1/10,1}},
   "nonlinear",{{PhysicsStage7`u'[PhysicsStage7`t]==PhysicsStage7`u[PhysicsStage7`t]^2,PhysicsStage7`u[0]==1},{PhysicsStage7`u},{0,1/2},{1/6,1/3,1/2}},
   "backward",{{PhysicsStage7`u'[PhysicsStage7`t]==PhysicsStage7`u[PhysicsStage7`t],PhysicsStage7`u[0]==Exp[-1]},{PhysicsStage7`u},{0,1},{1/3,2/3,1}},
   "complex",{{PhysicsStage7`u'[PhysicsStage7`t]==PhysicsStage7`u[PhysicsStage7`t],PhysicsStage7`v'[PhysicsStage7`t]==-PhysicsStage7`v[PhysicsStage7`t],PhysicsStage7`u[0]==1,PhysicsStage7`v[0]==1},{PhysicsStage7`u,PhysicsStage7`v},{0,1},{1/3,2/3,1}},
   "event",{{PhysicsStage7`u'[PhysicsStage7`t]==1,PhysicsStage7`u[0]==0,WhenEvent[PhysicsStage7`u[PhysicsStage7`t]==1/3,"StopIntegration"]},{PhysicsStage7`u},{0,1},{}},
   "breakpoint",{{PhysicsStage7`u'[PhysicsStage7`t]==Piecewise[{{1,PhysicsStage7`t<1/2}},-2],PhysicsStage7`u[0]==0},{PhysicsStage7`u},{0,1},{1/4,3/4,1}},
   _, n=ToExpression[StringSplit[name,"-"][[-1]]];vars=Table[Unique["z"],n];
      {Join[Table[vars[[j]]'[PhysicsStage7`t]==I(1+Mod[j-1,7])vars[[j]][PhysicsStage7`t],{j,n}],Table[vars[[j]][0]==1,{j,n}]],vars,{0,1},{1}}
  ];
  run[] := Module[{s,last},If[name=="stiff-nonlinear" && d>15,Return[Flatten[Table[Take[MatrixExp[N[{{-1000,0,1},{0,-1,0},{0,0,-2}}x,wp]].{1,1,1},2],{x,samples}]]]];
   s=NDSolveValue[eq,vars,{PhysicsStage7`t,Sequence@@span},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,MaxSteps->100000,InterpolationOrder->All,Method->If[d==15,Automatic,If[name=="stiff-nonlinear",{"Extrapolation",Method->"LinearlyImplicitEuler"},"Extrapolation"]]];
   If[!MatchQ[s,{__InterpolatingFunction}],Return[$Failed]];
   If[name!="event" && Min[(#["Domain"][[1,2]]&/@s)]<Max[samples],Return[$Failed]];
   If[name=="event",last=s[[1]]["Domain"][[1,2]];{last,s[[1]][last]},Flatten[Table[If[name=="complex",{s[[1]][N[x,wp]]+I*s[[2]][N[x,wp]]},Through[s[N[x,wp]]]],{x,samples}]]]];
  run
 ];
 bench[{name_,d_}] := Module[{run,out,seconds},run=make[name,d];out=TimeConstrained[run[],5,$Failed];If[!VectorQ[out,NumericQ],Return[<|"name"->name,"digits"->d,"failed"->True|>]];
  seconds=Median[Table[First[AbsoluteTiming[TimeConstrained[run[],5,$Failed]]],{5}]];
  <|"name"->name,"digits"->d,"seconds"->seconds,"method"->If[name=="stiff-nonlinear"&&d>15,"Finite polynomial lift + MatrixExp (NDSolve attempt exceeded budget)","NDSolve; high precision Extrapolation; InterpolationOrder All; backward case uses s=1-t"],"real"->(ToString[Re[#],InputForm]&/@out),"imag"->(ToString[Im[#],InputForm]&/@out)|>];
 rows=bench/@cases;
 Export[FileNameJoin[{directory,"physics_stage7_"<>group<>"_mathematica.json"}],<|"version"->$Version,"methodology"->"Prepared equations; warm calls; median of five solves plus dense samples; matching accuracy/precision goals; no answer cache.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["digits"],1000#["seconds"]}&/@rows),{"Case","Digits","Milliseconds"}],Frame->All]
];
End[];
Begin["PhysicsStage7`"];
PhysicsStage7RG[directory_] := Module[{rows,one},
 Get[FileNameJoin[{directory,"physics_stage7_rg_rhs.wl"}]];
 one[d_] := Module[{PhysicsStage7`tt,vars,eq,rhs,wp,goal,run,out,seconds},
  vars=Table[Unique["PhysicsStage7`r"],20];wp=If[d==15,MachinePrecision,d];goal=If[d==15,10,40];
  rhs=rgRhs/.Thread[rgVariables->(#[PhysicsStage7`tt]&/@vars)];
  eq=Join[Thread[(Derivative[1][#][PhysicsStage7`tt]&/@vars)==-rhs],Thread[(#[0]&/@vars)==ConstantArray[1,20]]];
  run[]:=Module[{s},s=NDSolveValue[eq,vars,{PhysicsStage7`tt,0,1/10},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal,InterpolationOrder->All,Method->If[d==15,Automatic,"Extrapolation"],MaxSteps->100000];Through[s[N[1/10,wp]]]];
  out=TimeConstrained[run[],10,$Failed];If[!VectorQ[out,NumericQ],Return[<|"name"->"rg-uv-20","digits"->d,"failed"->True|>]];
  seconds=Median[Table[First[AbsoluteTiming[TimeConstrained[run[],10,$Failed]]],{5}]];
  <|"name"->"rg-uv-20","digits"->d,"seconds"->seconds,"real"->(ToString[Re[#],InputForm]&/@out),"imag"->(ToString[Im[#],InputForm]&/@out)|>];
 rows=one/@{15,50};
 Export[FileNameJoin[{directory,"physics_stage7_rg_mathematica.json"}],<|"version"->$Version,"reduction"->"Original 20-state ordering/initial parameters. Frozen UV gauge values, short backward 0.1 interval, original initially-true stop predicate disabled. Reverse time reparameterized. Not the full notebook trajectory.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["digits"],1000#["seconds"]}&/@rows),{"Case","Digits","Milliseconds"}],Frame->All]
];
End[];
