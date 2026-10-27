(* Authored mathematical fixtures. Cosmology equations/parameters: David Andriot,
   Phantom matters, arXiv:2505.10410v2, ancillary Solutions.nb cell 3.
   Short interval only; no downloaded notebook is evaluated. *)
BeginPackage["PhysicsRound2R1`"];
run::usage="run[name,digits,repeats] evaluates an authored R1 benchmark.";
Begin["`Private`"];
ClearAll[fixture,sample];
ClearAll[PhysicsRound2R1`run];
fixture["oscillator"] := Module[{t,y},
  {{y''[t]==-y[t],y[0]==1,y'[0]==0},{y},{t,-1,1}}];
fixture["cosmology_short"] := Module[{t,h,p,r=1/10000,m=3149/10000,de=6850/10000,
    eos=-76365999931/100000000000,l=Sqrt[2],a=Sqrt[2/3],coupling=1/8,potential},
  potential=3 de (1-eos)/2;
  {{h[t]^2 p''[t]+h[t] h'[t] p'[t]+3 h[t]^2 p'[t]-l potential Exp[-l p[t]]+
      3 m Exp[-3 t] coupling a Exp[-a p[t]]==0,
    2 h[t] h'[t]+4 r Exp[-4 t]+3 m Exp[-3 t](1+coupling(1-Exp[-a p[t]]))+h[t]^2 p'[t]^2==0,
    h[0]==1,p[0]==0,p'[0]==Sqrt[3 de (1+eos)]},{h,p},{t,-1/4,1/4}}];
sample[s_,x_,"oscillator"]:={s[[1]][x],s[[1]]'[x]};
sample[s_,x_,"cosmology_short"]:={s[[1]][x],s[[2]][x],s[[2]]'[x]};
PhysicsRound2R1`run[name_,d_,repeats_:5] := Module[{f=fixture[name],s,ref,times,points,values,error,wp},
  points={f[[3,2]],0,f[[3,3]]};wp=If[d==15,MachinePrecision,d];
  times=Table[First[AbsoluteTiming[
    s=NDSolveValue[f[[1]],f[[2]],f[[3]],WorkingPrecision->wp,AccuracyGoal->d-3,PrecisionGoal->d-3,InterpolationOrder->All,Method->If[d==15,Automatic,"Extrapolation"]];
    values=sample[s,#,name]&/@points;]],{repeats}];
  ref=NDSolveValue[f[[1]],f[[2]],f[[3]],WorkingPrecision->80,AccuracyGoal->60,PrecisionGoal->60,InterpolationOrder->All,Method->"Extrapolation"];
  error=Max[Abs[Flatten[SetPrecision[values,80]-(sample[ref,#,name]&/@points)]]];
  <|"case"->name,"digits"->d,"seconds"->times,"median_seconds"->Median[times],
    "samples"->Map[ToString[#,InputForm]&,values,{2}],"error_against_80_digit_reference"->ToString[error,InputForm],
    "reference_samples"->Map[ToString[#,InputForm]&,sample[ref,#,name]&/@points,{2}]|>];
End[];
EndPackage[];
