BeginPackage["PhysicsRootAcceleration`"];
Begin["`Private`"];
SetAttributes[measure,HoldAll];measure[e_]:=Module[{t},e;t=Table[First@AbsoluteTiming[Do[e,{20}]]/20,{7}];Median[t]];
Clear[x];
problems={{"cos",Cos[x]-x,0,1},{"cubic",x^3-2,0,2},{"exp",Exp[x]-3,0,2},{"flat",(x-1)^7,0,3},{"oscillatory",Sin[20x]-1/2,0,1/20},{"log",Log[x]-1,1,4}};
solve[p_,d_]:=x/.FindRoot[p[[2]],{x,p[[3]],p[[4]]},Method->"Brent",WorkingPrecision->If[d==15,MachinePrecision,d],AccuracyGoal->d-3,PrecisionGoal->d-3,MaxIterations->500];
rows=Flatten[Table[Module[{v,converged=True},Quiet[Check[v=solve[p,d],converged=False]];<|"name"->p[[1]],"digits"->d,"root"->ToString[v,InputForm],"converged"->converged,"seconds"->measure[Quiet[solve[p,d]]]|>],{p,problems},{d,{15,50,80}}],1];
Export[FileNameJoin[{DirectoryName[$InputFileName],"physics_acceleration_roots_mathematica.json"}],<|"version"->$Version,"rows"->rows|>,"RawJSON"];
End[];EndPackage[];
Grid[Prepend[({#["name"],#["digits"],#["converged"],10^6 #["seconds"]}&/@PhysicsRootAcceleration`Private`rows),{"Root","Digits","Converged","Mathematica microseconds"}],Frame->All]
