BeginPackage["PhysicsSystemAcceleration`"];
Begin["`Private`"];
SetAttributes[measure,HoldAll];measure[e_]:=Module[{t},e;t=Table[First@AbsoluteTiming[e],{5}];Median[t]];
rows={};
Do[Module[{wp=If[d==15,MachinePrecision,d],a,b,exact,result,seconds},
 a=N[Table[4 KroneckerDelta[i,j]+1/(i+j+1),{i,n},{j,n}],wp];exact=N[Range[n]/n,wp];b=a.exact;
 result=LinearSolve[a,b];seconds=measure[LinearSolve[a,b]];
 AppendTo[rows,<|"kind"->"dense","size"->n,"digits"->d,"seconds"->seconds,"error"->ToString[Max[Abs[result-exact]],InputForm]|>]],{n,{16,64,128}},{d,{15,50,80}}];
Do[Module[{a,b,result,seconds},
 a=N[SparseArray[{Band[{1,1}]->4,Band[{1,2}]->-1,Band[{2,1}]->-1},{n,n}]];b=a.ConstantArray[1.,n];
 result=LinearSolve[a,b];seconds=measure[LinearSolve[a,b]];
 AppendTo[rows,<|"kind"->"sparse","size"->n,"digits"->15,"seconds"->seconds,"error"->ToString[Max[Abs[result-1]],InputForm]|>]],{n,{128,512,2048,8192}}];
Export[FileNameJoin[{DirectoryName[$InputFileName],"physics_acceleration_systems_mathematica.json"}],<|"version"->$Version,"rows"->rows|>,"RawJSON"];
End[];EndPackage[];
Grid[Prepend[({#["kind"],#["size"],#["digits"],10^6 #["seconds"]}&/@PhysicsSystemAcceleration`Private`rows),{"Linear step","Size","Digits","Mathematica microseconds"}],Frame->All]
