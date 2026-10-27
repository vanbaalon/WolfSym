(* Authored comparison fixtures; do not evaluate downloaded notebook code. *)
Begin["PhysicsStage8`"];
PhysicsStage8`run[group_,directory_]:=Module[{cases,one,rows},
 cases=If[group=="small",Flatten[Table[{n,d},{n,{"smooth","endpoint","infinite","pv","contour","callback","nested"}},{d,{15,50}}],1],{{"cube",15},{"oscillatory",15},{"cosmology",15}}];
 one[{name_,digits_}]:=Module[{PhysicsStage8`x,PhysicsStage8`y,PhysicsStage8`z,wp,goal,fun,out,timings,calc,k,q,timed},
 wp=If[digits==15,MachinePrecision,digits];goal=If[digits==15,10,35];
 calc[]:=Switch[name,
 "smooth",NIntegrate[Exp[-PhysicsStage8`x^2],{PhysicsStage8`x,0,1},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "endpoint",NIntegrate[1/Sqrt[PhysicsStage8`x],{PhysicsStage8`x,0,1},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "infinite",NIntegrate[Exp[-PhysicsStage8`x],{PhysicsStage8`x,0,Infinity},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "pv",NIntegrate[(1+PhysicsStage8`x)/PhysicsStage8`x,{PhysicsStage8`x,-1,0,2},PrincipalValue->True,WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "contour",NIntegrate[I Exp[I PhysicsStage8`x]/Exp[I PhysicsStage8`x],{PhysicsStage8`x,0,2 Pi},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "callback",fun[a_?NumericQ]:=Exp[-a^2];NIntegrate[fun[PhysicsStage8`x],{PhysicsStage8`x,0,1},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "nested",NIntegrate[PhysicsStage8`x+PhysicsStage8`y,{PhysicsStage8`x,0,1},{PhysicsStage8`y,0,PhysicsStage8`x},WorkingPrecision->wp,AccuracyGoal->goal,PrecisionGoal->goal],
 "cube",NIntegrate[Exp[-PhysicsStage8`x^2-PhysicsStage8`y^2-PhysicsStage8`z^2],{PhysicsStage8`x,0,1},{PhysicsStage8`y,0,1},{PhysicsStage8`z,0,1},AccuracyGoal->goal,PrecisionGoal->goal],
 "oscillatory",NIntegrate[Exp[-PhysicsStage8`x]Cos[100 PhysicsStage8`x],{PhysicsStage8`x,0,Infinity},AccuracyGoal->goal,PrecisionGoal->goal],
 "cosmology",fun[a_?NumericQ,b_?NumericQ]:=Module[{zz=a+I*b,kk,qq},kk=EllipticK[zz];qq=Exp[-Pi EllipticK[1-zz]/kk];32Abs[qq]/Abs[zz(1-zz)]^2*(Pi/(2Abs[kk]))^4];NIntegrate[fun[PhysicsStage8`x,PhysicsStage8`y],{PhysicsStage8`x,1/10,1/2},{PhysicsStage8`y,0,Sqrt[2 PhysicsStage8`x-PhysicsStage8`x^2]},AccuracyGoal->8,PrecisionGoal->8]
 ];
 out=TimeConstrained[calc[],10,$Failed];If[!NumericQ[out],Return[<|"name"->name,"digits"->digits,"failed"->True|>]];
 timings=Table[timed=AbsoluteTiming[TimeConstrained[calc[],10,$Failed]];If[!NumericQ[Last[timed]],Return[<|"name"->name,"digits"->digits,"failed"->True|>]];First[timed],{3}];
 <|"name"->name,"digits"->digits,"seconds"->Median[timings],"real"->ToString[Re[out],InputForm],"imag"->ToString[Im[out],InputForm]|>];
 rows=one/@cases;Export[FileNameJoin[{directory,"physics_stage8_"<>group<>"_mathematica.json"}],<|"version"->$Version,"methodology"->"Warm public NIntegrate, median of 3. Matching 10/35 digit goals (cosmology 8); authored equations; no answer cache.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["digits"],1000#["seconds"]}&/@rows),{"Case","Working digits","ms"}],Frame->All]
];
End[];
