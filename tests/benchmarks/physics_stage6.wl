(* Authored Stage-6 benchmark only. Does not load or evaluate downloaded notebooks. *)
BeginPackage["PhysicsStage6`"] ;
PhysicsStage6Run::usage="Run authored spectral comparisons.";
Begin["`Private`"];
Clear[PhysicsStage6Run];
PhysicsStage6Run[group_String, directory_String] := Module[
 {rows={}, add, cases, a, n, p, d, op, name, out, elapsed, samples, q, id, vals},
 add[label_, matrix_, digits_, operation_] := Module[{m, result, timing, reps, fn, value},
  m=If[digits==15,N[matrix],N[matrix,digits]];
  fn=Switch[operation,"spectrum",Function[Eigensystem[m]],"exp",Function[MatrixExp[m]],
    "partial",Function[Module[{rr},rr=Quiet[Eigensystem[{IdentityMatrix[Length[m],SparseArray],m},4,
      Method->{"Arnoldi","MaxIterations"->1000,"Tolerance"->10^-13}],Eigensystem::chnpdef];{1/rr[[1]],rr[[2]]}]],
    "rank",Function[MatrixRank[m,Tolerance->Length[m]*10^-digits]]];
  result=TimeConstrained[fn[],10,$Failed];If[result===$Failed,Return[$Failed]];reps=If[Length[m]>128,1,5];
  timing=Median[Table[First[AbsoluteTiming[Do[fn[],{reps}]]]/reps,{5}]];
  value=Switch[operation,"spectrum"|"partial",First[result],"exp",Flatten[result],"rank",{result}];
  AppendTo[rows,<|"name"->label,"digits"->digits,"operation"->operation,"dimension"->Length[m],"seconds"->timing,
    "real"->(ToString[Re[#],InputForm]& /@ value),"imag"->(ToString[Im[#],InputForm]& /@ value)|>];
 ];
 If[group=="small",
  q=IdentityMatrix[6]-RotateLeft[IdentityMatrix[6]];
  cases={ {"companion",{{0,0,2},{1,0,0},{0,1,0}},"spectrum"},
   {"degenerate",{{2,1,1},{1,2,1},{1,1,2}},"spectrum"},
   {"complex-hermitian",{{2,I},{-I,2}},"spectrum"},
   {"magnon-analogue",5/4 Transpose[q].q,"spectrum"},
   {"mass-stability",{{2,3/2,0,0},{3/2,1,0,0},{0,0,3,0},{0,0,0,4}},"spectrum"},
   {"jordan-exp",IdentityMatrix[6]+SparseArray[Band[{1,2}]->1,{6,6}],"exp"}};
  Do[add[c[[1]],c[[2]],d,c[[3]]],{c,cases},{d,{15,50,80}}]
 ];
 If[group=="dense",
  Do[a=Table[If[i==j,2,1/(1+Abs[i-j])],{i,n},{j,n}];add["dense-"<>ToString[n],a,15,"spectrum"],{n,{64,256,512}}];
  Do[a=Table[If[i==j,2,1/(1+Abs[i-j])],{i,n},{j,n}];add["dense-mp-"<>ToString[n],a,80,"spectrum"],{n,{8,16}}]
 ];
 If[group=="sparse",Do[a=SparseArray[{Band[{1,1}]->2,Band[{1,2}]->-1,Band[{2,1}]->-1},{n,n}];
  add["sparse-"<>ToString[n],a,15,"partial"],{n,{512,4096,8192}}]];
 Export[FileNameJoin[{directory,"physics_stage6_"<>group<>"_mathematica.json"}],
  <|"version"->$Version,"methodology"->"Prepared inputs; public Eigensystem/MatrixExp; warm call, median of five batches. No root/answer cache. Sparse smallest eigenpairs use the reciprocal pencil {I,A}, then reciprocal eigenvalues, equivalent to shift-invert at zero without forming an inverse. The SPD-warning is suppressed only for this analytically positive Dirichlet Laplacian. Earlier direct Arnoldi failures are retained separately.","rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["digits"],#["seconds"]}& /@ rows),{"case","digits","seconds"}],Frame->All]
];

End[]; EndPackage[];
