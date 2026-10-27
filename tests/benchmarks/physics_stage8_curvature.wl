(* Authored arithmetic and frozen coefficient input; no downloaded code is evaluated. *)
PhysicsStage8Curvature`decimal[s_String]:=Module[{p=StringSplit[s,"e"],m,d},m=First[p];d=If[StringContainsQ[m,"."],StringLength[Last[StringSplit[m,"."]]],0];ToExpression[StringReplace[m,"."->""]]*10^(If[Length[p]==2,ToExpression[Last[p]],0]-d)];
PhysicsStage8Curvature`run[n_,directory_,trials_:3,timeLimit_:20]:=Module[{data,rows,ab,weights,base,top,fun,calc,value,timed,times={},t,result},
 data=Import[FileNameJoin[{directory,"physics_stage8_curvature_coefficients_"<>ToString[n]<>".json"}],"RawJSON"];
 rows=data["rows"];ab=rows[[All,{1,2}]]+1;weights=N[PhysicsStage8Curvature`decimal/@rows[[All,3]],50];base=N[PhysicsStage8Curvature`decimal[data["base"]],30];top=Max[Flatten[ab]];
 fun[a_?NumericQ]:=Module[{bs=ConstantArray[0,top+1],j},bs[[top]]=BesselJ[top-1,4a];bs[[top+1]]=BesselJ[top,4a];Do[bs[[j]]=2j/(4a)*bs[[j+1]]-bs[[j+2]],{j,top-1,1,-1}];Total[weights*bs[[ab[[All,1]]]]*bs[[ab[[All,2]]]]]*Exp[-a]/(1-Exp[-a])/a];
 calc[]:=NIntegrate[fun[t],{t,0,1,2,4,8,16,32,64,96},WorkingPrecision->30,AccuracyGoal->20,PrecisionGoal->20];
 timed=AbsoluteTiming[TimeConstrained[calc[],timeLimit,$Failed]];value=Last[timed];If[trials==0,times={First[timed]}];If[!NumericQ[value],Return[$Failed]];
 Do[timed=AbsoluteTiming[TimeConstrained[calc[],timeLimit,$Failed]];If[!NumericQ[Last[timed]],Return[$Failed]];AppendTo[times,First[timed]],{trials}];
 result=<|"cutoff"->n,"digits"->30,"upper"->96,"value"->ToString[value+base,InputForm],"integral"->ToString[value,InputForm],"seconds"->Median[times],"timed_trials"->Length[times],"warmed"->(trials>0),"version"->$Version,"methodology"->"Authored coefficient input; two Bessel seeds and integer recurrence, matching the Python optimization; NIntegrate (see timed_trials/warmed fields); 20-digit absolute/relative goals."|>;
 Export[FileNameJoin[{directory,"physics_stage8_curvature_mathematica_"<>ToString[n]<>".json"}],result,"RawJSON"];
 Grid[{{"Cutoff",n},{"Value",value+base},{"Seconds",Median[times]}},Frame->All]
];
PhysicsStage8Curvature`verify[directory_]:=Module[{rows,independent,candidates,errors},
 Get[FileNameJoin[{directory,"physics_stage8_curvature_check.wl"}]];
 rows=Import[FileNameJoin[{directory,"physics_stage8_curvature_coefficients_16.json"}],"RawJSON"]["rows"];
 independent=PhysicsStage8Check`check[16];
 errors=Table[candidates=Select[independent,Take[#,2]==Take[row,2]&];If[Length[candidates]!=1,Infinity,Abs[candidates[[1,3]]-PhysicsStage8Curvature`decimal[row[[3]]]]],{row,rows}];
 If[Max[errors]>=10^-55,Return[$Failed]];
 Export[FileNameJoin[{directory,"physics_stage8_curvature_coefficient_check.json"}],<|"cutoff"->16,"coefficients"->Length[rows],"maximum_absolute_difference"->ToString[Max[errors],InputForm],"passed"->True|>,"RawJSON"];
 Grid[{{"Independent Laurent reconstruction",True},{"Coefficients",Length[rows]},{"Maximum difference",Max[errors]}},Frame->All]
];
