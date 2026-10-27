(* Warm ordinary Mathematica references, without live transport/observer overhead.
   Algorithm/diagnostic contracts differ; compare usefulness, not equal internals. *)
Module[{x,y,t,root,minimum,quad,bench,rows,path},
 root[] := x /. FindRoot[x^2 == 2, {x,1.}, AccuracyGoal->12, PrecisionGoal->12];
 minimum[] := First[FindMinimum[(1-x)^2+100*(y-x*x)^2,{{x,-1.},{y,1.}},AccuracyGoal->8,PrecisionGoal->8]];
 quad[] := Total[Table[With[{a=k/4.,b=(k+1)/4.},NIntegrate[Exp[-t*t],{t,a,b},AccuracyGoal->10,PrecisionGoal->10]],{k,0,15}]];
 bench[name_,fn_,truth_] := Module[{times,value},fn[];times=Table[First[AbsoluteTiming[Do[value=fn[],{10}]]]/10,{5}];
   <|"case"->name,"seconds"->times,"median_seconds"->Median[times],"value"->value,"absolute_error"->Abs[value-truth]|>];
 rows={bench["root",root,Sqrt[2.]],bench["minimum",minimum,0.],bench["quadrature",quad,N[Sqrt[Pi] Erf[4]/2]]};
 path=FileNameJoin[{DirectoryName[$InputFileName],"physics_n3b_mathematica.json"}];
 Export[path,<|"version"->$Version,"scope"->"warm ordinary FindRoot/FindMinimum/NIntegrate; 5 batches of 10, no observers; algorithms and diagnostics differ","cases"->rows|>,"RawJSON"];
 Grid[Prepend[({#["case"],#["median_seconds"],#["absolute_error"]}& /@ rows),{"Case","Median seconds","Absolute error"}],Frame->All]
]
