BeginPackage["PhysicsHalleyAcceleration`"];
Begin["`Private`"];
SetAttributes[measure,HoldAll];measure[e_]:=Module[{t},e;t=Table[First@AbsoluteTiming[Do[e,{20}]]/20,{7}];Median[t]];
Clear[x];
problems={{"cos",Cos[x]-x,1},{"cubic",x^3-2,1},{"exp",Exp[x]-3,1},{"oscillatory",Sin[20x]-1/2,1/40},{"log",Log[x]-1,2},{"stiff-scalar",1001x-1-x^2/10,1}};
solve[p_,d_]:=x/.FindRoot[p[[2]],{x,p[[3]]},WorkingPrecision->If[d==15,MachinePrecision,d],AccuracyGoal->d-3,PrecisionGoal->d-3,MaxIterations->100];
rows=Flatten[Table[Module[{v,converged=True},Quiet[Check[v=solve[p,d],converged=False]];<|"name"->p[[1]],"digits"->d,"converged"->converged,"root"->ToString[v,InputForm],"seconds"->measure[Quiet[solve[p,d]]]|>],{p,problems},{d,{15,50,80}}],1];
Export[FileNameJoin[{DirectoryName[$InputFileName],"physics_acceleration_halley_mathematica.json"}],<|"version"->$Version,"rows"->rows|>,"RawJSON"];
End[];EndPackage[];
Grid[Prepend[({#["name"],#["digits"],#["converged"],10^6 #["seconds"]}&/@PhysicsHalleyAcceleration`Private`rows),{"Root","Digits","Converged","Mathematica microseconds"}],Frame->All]
