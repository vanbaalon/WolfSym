Module[{x,y,g,l,vs,objective,rows={},bench,answer,times,check,omega,jab,jba,f1,f2,tad},
 SetAttributes[bench,HoldRest];
 bench[name_,body_,verify_]:=(answer=TimeConstrained[body,20,$Failed];If[answer===$Failed,Return[$Failed]];times=Table[First@AbsoluteTiming[answer=body;],{7}];check=TrueQ[verify];AppendTo[rows,<|"name"->name,"seconds"->Median[times],"samples"->times,"verified"->check,"result"->ToString[answer,InputForm]|>]);
 bench["reduce6",Reduce[(x^2-2)(x^2-9)/(x^2-1)>=0 && x!=0,x,Reals],FullSimplify[Equivalent[answer,x<=-3 || -Sqrt[2]<=x<-1 || 1<x<=Sqrt[2] || x>=3]]];
 bench["reduce5",Reduce[(x^5-x+1)/(x-2)>0,x,Reals],And@@Table[TrueQ[answer/.x->v]==TrueQ[(v^5-v+1)/(v-2)>0],{v,{-3,-1,0,1,3}}]];
 bench["integer",FindInstance[27 x y==27 && -20<=x<=20 && -20<=y<=20,{x,y},Integers,10],Length[answer]==2 && And@@((27 x y==27)/.#&/@answer)];
 vs=Table[Unique["q"],{20}];objective=Sum[i(vs[[i]]-1)^2,{i,20}];
 bench["quadratic20",FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]]<10^-12 && Max[Abs[D[objective,{vs}]/.answer[[2]]]]<10^-8];
 Do[
 vs=Table[Unique["prepQ"],{nn}];objective=Sum[i(vs[[i]]-1)^2,{i,nn}];
 bench["quadratic"<>ToString[nn],FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]]<10^-12 && Max[Abs[D[objective,{vs}]/.answer[[2]]]]<10^-8],{nn,{63,64,65,100,300}}];
 Do[
 vs=Table[Unique["prepQ"],{nn}];objective=Sum[i(vs[[i]]-1)^2,{i,nn}]+Total[Differences[vs]^2];
 bench["chain"<>ToString[nn],FindMinimum[objective,Evaluate[Sequence@@({#,0}&/@vs)],AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]]<10^-12 && Max[Abs[D[objective,{vs}]/.answer[[2]]]]<10^-8],{nn,{100,300}}];
 bench["boundary",FindMinimum[{(x+1)^2+(y-2)^2,0<=x<=3 && -3<=y<=3},{x,1},{y,0},AccuracyGoal->12,PrecisionGoal->12],Abs[answer[[1]]-1]<10^-8 && Abs[x/.answer[[2]]]<10^-8 && Abs[y-2/.answer[[2]]]<10^-8];
 bench["equality",FindMinimum[{x^2+y^2,x+y==1},{x,0},{y,0},AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]-1/2]<10^-12 && Abs[x+y-1/.answer[[2]]]<10^-10];
 objective=(3-6 g l^2)^2+(1/2-g l)^2;
 bench["vacuum15",FindMinimum[{objective,1/10<=g<=1 && 1/10<=l<=3},{g,2/5},{l,6/5},AccuracyGoal->8,PrecisionGoal->8],Abs[answer[[1]]]<10^-12 && Max[Abs[D[objective,{{g,l}}]/.answer[[2]]]]<10^-7];
 bench["vacuum50",FindMinimum[{objective,1/10<=g<=1 && 1/10<=l<=3},{g,2/5},{l,6/5},WorkingPrecision->50,AccuracyGoal->25,PrecisionGoal->25],Abs[answer[[1]]]<10^-30 && Max[Abs[D[objective,{{g,l}}]/.answer[[2]]]]<10^-20];
 bench["cancellation70",FindMinimum[(x-1-10^-30)^2,{x,1},WorkingPrecision->70,AccuracyGoal->55,PrecisionGoal->55],Abs[x-1-10^-30/.answer[[2]]]<10^-55];
 omega=(-1+I Sqrt[3])/2;jab=3^10 (1-omega^2)^6(1-omega)^3;jba=3^10 (1-omega)^6(1-omega^2)^3;
 f1=-1/1458-I/(486 Sqrt[3]);f2=-1/1458+I/(486 Sqrt[3]);tad=RootReduce[(f1 jab+f2 jba)/729];
 Export["/Users/k0959535/Dropbox/Programming/2026 WolfSymb/tests/benchmarks/physics_preparation_cache_mathematica.json",<|"version"->$Version,"system"->$System,"repetitions"->7,"tadpole"->tad,"rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["seconds"],#["verified"]}&/@rows),{"case","seconds","verified"}],Frame->All]
]
