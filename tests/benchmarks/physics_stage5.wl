(* Authored reductions only. Run through Wolfbook; never evaluate downloaded notebooks. *)
BeginPackage["PhysicsStage5Harness`"];
Begin["`Private`"];
Clear[x,y,measure,solve,rows];
SetAttributes[measure,HoldAll];
measure[expr_]:=Module[{times},expr;times=Table[First@AbsoluteTiming[Do[expr,{10}]]/10,{7}];Median[times]];
solve[name_,d_]:=Module[{wp=If[d==15,MachinePrecision,d],g=d-3},
 Switch[name,
 "cos-newton",{x}/.FindRoot[Cos[x]-x,{x,1},WorkingPrecision->wp,AccuracyGoal->g,PrecisionGoal->g],
 "cos-bracket",{x}/.FindRoot[Cos[x]-x,{x,0,1},Method->"Brent",WorkingPrecision->wp,AccuracyGoal->g,PrecisionGoal->g],
 "complex-root",{x}/.FindRoot[x^2+1,{x,1+I},WorkingPrecision->wp,AccuracyGoal->g,PrecisionGoal->g],
 "coupled-system",{x,y}/.FindRoot[{x^2+y^2-1,x-y},{{x,1},{y,1}},WorkingPrecision->wp,AccuracyGoal->g,PrecisionGoal->g],
 "horizon",{x}/.FindRoot[Gamma[2/3]/Sqrt[Pi]*3^(1/3)*Hypergeometric1F1[-1/6,1/2,-x^2]-2,{x,3},WorkingPrecision->wp,AccuracyGoal->g,PrecisionGoal->g],
 "stiff-step",{x,y}/.FindRoot[{101*x-1-y^2/10,11*y/10-1},{{x,1},{y,1}},WorkingPrecision->wp,AccuracyGoal->g,PrecisionGoal->g]]];
rows=Flatten[Table[Module[{v=solve[name,d]},<|"name"->name,"digits"->d,"real"->(ToString[Re[#],InputForm]&/@v),"imag"->(ToString[Im[#],InputForm]&/@v),"seconds"->measure[solve[name,d]]|>],{name,{"cos-newton","cos-bracket","complex-root","coupled-system","horizon","stiff-step"}},{d,{15,50,80}}],1];
Do[Module[{wp=If[d==15,MachinePrecision,d],data,ip,q,points,v,seconds},
 data=Table[If[kind=="linear",{t,t^3-2*t+1},{{t},t^3-2*t+1,3*t^2-2}],{t,0,8,1/16}];
 ip=Interpolation[N[data,wp],InterpolationOrder->If[kind=="linear",1,3]];q=N[37/32,wp];points=N[Table[37/32+k/10000,{k,0,99}],wp];
 If[kind=="hermite-derivative",v=ip'[q];seconds=measure[Scan[(ip'[#]&),points]]/100,v=ip[q];seconds=measure[Scan[(ip[#]&),points]]/100];
 AppendTo[rows,<|"name"->kind,"digits"->d,"real"->{ToString[Re[v],InputForm]},"imag"->{"0"},"seconds"->seconds|>]],{kind,{"linear","hermite","hermite-derivative"}},{d,{15,50,80}}];
Export[FileNameJoin[{DirectoryName[$InputFileName],"physics_stage5_mathematica.json"}],<|"version"->$Version,"rows"->rows|>,"RawJSON"];
End[];
EndPackage[];
Grid[Prepend[({#["name"],#["digits"],1000000*#["seconds"]}&/@PhysicsStage5Harness`Private`rows),{"Case","Digits","Mathematica microseconds"}],Frame->All]
