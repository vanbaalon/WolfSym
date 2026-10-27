(* Authored interpolation workloads; run through Wolfbook on the existing kernel. *)
BeginPackage["PhysicsInterpolationAcceleration`"];
Begin["`Private`"];
SetAttributes[measure,HoldAll];
measure[e_]:=Module[{t},e;t=Table[First@AbsoluteTiming[Do[e,{10}]]/10,{7}];Median[t]];
rows=Flatten[Table[Module[{wp=If[d==15,MachinePrecision,d],data,ip,points,values,seconds},
 data=Table[If[kind=="linear",{t,t^3-2t+1},{{t},t^3-2t+1,3t^2-2}],{t,0,8,1/16}];
 ip=Interpolation[N[data,wp],InterpolationOrder->If[kind=="linear",1,3]];
 points=N[Table[8 Mod[37 k,10007]/10007,{k,0,n-1}],wp];
 If[kind=="hermite-derivative",values=ip'/@points;seconds=measure[ip'/@points],values=ip/@points;seconds=measure[ip/@points]];
 <|"name"->kind,"digits"->d,"size"->n,"seconds"->seconds,"first"->ToString[First[values],InputForm],"last"->ToString[Last[values],InputForm]|>],{kind,{"linear","hermite","hermite-derivative"}},{d,{15,50,80}},{n,{100,10000}}],2];
Export[FileNameJoin[{DirectoryName[$InputFileName],"physics_acceleration_interpolation_mathematica.json"}],<|"version"->$Version,"rows"->rows|>,"RawJSON"];
End[];EndPackage[];
Grid[Prepend[({#["name"],#["digits"],#["size"],10^6 #["seconds"]/#["size"]}&/@PhysicsInterpolationAcceleration`Private`rows),{"Interpolation","Digits","Batch size","Microseconds per point"}],Frame->All]
