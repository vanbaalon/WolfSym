(* Original matched controls; explicit documented stiff extrapolation, not downloaded code. *)
Module[{dir=DirectoryName[$InputFileName],rows={},specs,t,vars,lam,phi,e,rhs,initial,exact,
 p,q,eq,span,sol,raw,domains,complete,values,xs,error,st,qt,d,wp,goal,name,k,method},
 specs=Join[Flatten[Table[{f,kk,dd},{f,{"slow","transient"}},{kk,{100,100000}},{dd,{30,50,80}}],2],{{"gamma",100,30},{"coupled",100,30},{"rg2",0,30},{"rg20",0,30},{"rg2",0,50},{"rg20",0,50}}];
 Do[
  {name,k,d}=spec; wp=d+Max[25,Min[41,Max[5,2 Ceiling[d/4]+1]]+12];goal=Switch[d,30,22,50,37,80,62];
  vars=Table[Unique["d2state"],{If[name=="rg20",20,2]}];
  phi=1/(1+t);lam={1,k};p=If[name=="coupled",{{1,1},{1,-1}},IdentityMatrix[2]];
  If[MemberQ[{"rg2","rg20"},name],
   Block[{PhysicsStage7`rgVariables,PhysicsStage7`rgRhs},
    Get[FileNameJoin[{dir,"physics_stage7_rg_rhs.wl"}]];
    If[name=="rg2",
     q=PhysicsStage7`rgVariables;
     rhs=PhysicsStage7`rgRhs[[{5,6}]]/.Thread[Delete[q,{{5},{6}}]->1];
     rhs=rhs/.Thread[q[[{5,6}]]->(#[t]&/@vars)],
     rhs=PhysicsStage7`rgRhs/.Thread[PhysicsStage7`rgVariables->(#[t]&/@vars)]]];
   initial=ConstantArray[1,Length[vars]];span=-1/10;exact=Null;wp=d+25,
   e=Inverse[p].(#[t]&/@vars)-{phi,phi};
   rhs=p.(-{phi^2,phi^2}-lam e-If[name=="gamma",LogGamma[2+#]&/@e,e^2]);
   initial=p.If[name=="transient",{2,2},{1,1}];span=If[name=="transient",10/k,1];
   exact=p.({phi,phi}+If[name=="transient",(# Exp[-# t]/(#+1-Exp[-# t])&/@lam),{0,0}])];
  eq=Join[Thread[(Derivative[1][#][t]&/@vars)==rhs],Thread[(#[0]&/@vars)==initial]];
  xs=Table[j span/192,{j,1,192}];
  Do[
   method=If[m=="Automatic",Automatic,{"Extrapolation",Method->"LinearlyImplicitEuler"}];
   raw=TimeConstrained[MemoryConstrained[
    st=First@AbsoluteTiming[sol=With[{equations=eq,unknowns=vars,right=span,prec=wp,g=goal,mm=method},
     NDSolveValue[equations,unknowns,{t,Min[0,right],Max[0,right]},WorkingPrecision->prec,AccuracyGoal->g,PrecisionGoal->g,Method->mm,InterpolationOrder->All,MaxSteps->100000]]];
    domains=If[MatchQ[sol,{__InterpolatingFunction}],#["Domain"]&/@sol,{}];
    complete=Length[domains]==Length[vars]&&And@@(#[[1,1]]<=Min[0,span]&&#[[1,2]]>=Max[0,span]&/@domains);
    qt=0;error=Null;values={};
    If[complete,
     qt=First@AbsoluteTiming[values=Table[N[(#[N[x,wp]]&/@sol),d],{x,xs}]];
     If[exact=!=Null,error=Max[MapThread[Max[Abs[#1-#2]]/(1+Max[Abs[#2]])&,{values,Table[N[exact/.t->x,wp],{x,xs}]}]]]];
    <|"fixture"->name,"n"->Length[vars],"stiffness"->k,"digits"->d,"method"->m,"status"->If[complete,"completed","partial"],
     "workingPrecision"->wp,"goal"->goal,"solveSeconds"->st,"querySeconds"->qt,"totalSeconds"->st+qt,"sampleCount"->192,
     "scaledSampleError"->ToString[error,InputForm],"domains"->ToString[domains,InputForm],"endpoint"->If[complete,ToString[#,InputForm]&/@Last[values],{}]|>,512*1024^2,$Aborted],60,$Aborted];
   AppendTo[rows,If[raw===$Aborted,<|"fixture"->name,"stiffness"->k,"digits"->d,"method"->m,"status"->"time_or_memory_limit"|>,raw]];
   Export[FileNameJoin[{dir,"physics_d2_mathematica.json"}],<|"date"->"2026-10-27","version"->$Version,"system"->$SystemID,"limits"->"60 seconds / 512 MiB additional kernel memory per case","rows"->rows|>,"RawJSON"],
   {m,If[MemberQ[{"rg2","rg20"},name],{"Automatic"},{"stiff-extrapolation"}]}],
  {spec,specs}];
 Grid[Prepend[({#["fixture"],#["digits"],#["stiffness"],#["status"],Lookup[#,"totalSeconds",Null],Lookup[#,"scaledSampleError",Null]}&/@rows),{"case","digits","stiffness","status","solve + queries","scaled error"}],Frame->All]
]
