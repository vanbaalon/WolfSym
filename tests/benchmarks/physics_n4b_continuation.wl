(* Authored PALC reference using NDSolve shooting. Run only through Wolfbook.
   Independent Bratu identity checks; one scalar continuation parameter. *)
Module[{run,audit,rows,times,out,path,timed,valid},
 run[] := Module[{u,v,z,l,x,solveFixed,prev,cur,next,p0=0.,p1=.1,cp,ds=.2,dist,tp,ty1,ty2,
                  integral,points={},profiles={},values,arc,err,t,truth,maxerr=0.,maxperr=0.,norms={},output},
   integral[f_] := NIntegrate[f,{x,0,1},Method->{"GlobalAdaptive","SymbolicProcessing"->0},AccuracyGoal->10,PrecisionGoal->10];
   solveFixed[p_] := NDSolveValue[{u'[x]==v[x],v'[x]==-p Exp[u[x]],u[0]==0,u[1]==0},{u,v},{x,0,1},
       Method->{"BoundaryValues"->{"Shooting","StartingInitialConditions"->{u[0]==0,v[0]==p/2}}},AccuracyGoal->11,PrecisionGoal->11];
   prev=solveFixed[p0];cur=solveFixed[p1];
   points={{p0,prev[[1]][.5]},{p1,cur[[1]][.5]}};
   profiles={Table[Through[prev[q]],{q,0.,1.,.002}],Table[Through[cur[q]],{q,0.,1.,.002}]};
   Do[
     dist=Sqrt[integral[.25 ((cur[[1]][x]-prev[[1]][x])^2+(cur[[2]][x]-prev[[2]][x])^2)]+.5(p1-p0)^2];
     tp=(p1-p0)/dist;
     ty1=(cur[[1]][x]-prev[[1]][x])/dist;ty2=(cur[[2]][x]-prev[[2]][x])/dist;
     next=NDSolveValue[{u'[x]==v[x],v'[x]==-l[x]Exp[u[x]],l'[x]==0,
         z'[x]==.25 ((u[x]-cur[[1]][x])ty1+(v[x]-cur[[2]][x])ty2),
         u[0]==0,u[1]==0,z[0]==0,z[1]+.5(l[1]-p1)tp==ds},{u,v,z,l},{x,0,1},
         Method->{"BoundaryValues"->{"Shooting","StartingInitialConditions"->{u[0]==0,
             v[0]==cur[[2]][0]+ds(ty2/.x->0),z[0]==0,l[0]==p1+ds tp}}},
         AccuracyGoal->11,PrecisionGoal->11,MaxSteps->10000];
     If[!MatchQ[next,{_InterpolatingFunction,_InterpolatingFunction,_InterpolatingFunction,_InterpolatingFunction}],Return[$Failed]];
     cp=next[[4]][0.];values=Table[Through[next[[{1,2}]][q]],{q,0.,1.,.002}];
     arc=Abs[integral[.25 ((next[[1]][x]-cur[[1]][x])ty1+(next[[2]][x]-cur[[2]][x])ty2)]+.5(cp-p1)tp-ds];
     err=Sqrt[integral[.25 ((next[[1]][x]-cur[[1]][x]-ds ty1)^2+(next[[2]][x]-cur[[2]][x]-ds ty2)^2)]+.5(cp-p1-ds tp)^2];
     If[!NumberQ[arc]||arc>10^-7||err>.5ds,Return[$Failed]];
     AppendTo[norms,arc];AppendTo[points,{cp,next[[1]][.5]}];AppendTo[profiles,values];
     prev=cur;cur=next[[{1,2}]];p0=p1;p1=cp,
     {24}];
   <|"points"->Length[points],"max_arc_residual"->Max[norms],"path"->points,"profiles"->profiles|>
 ];
 audit[data_] := Module[{points,profiles,t,truth,maxerr=0.,maxperr=0.},
   If[!AssociationQ[data],Return[$Failed]];
   points=data["path"];profiles=data["profiles"];
   Do[t=2ArcCosh[Exp[Max[0.,points[[i,2]]]/2]];
      truth=Table[{2Log[Cosh[t/2]/Cosh[t(q-.5)]],-2t Tanh[t(q-.5)]},{q,0.,1.,.002}];
      maxerr=Max[maxerr,Max[Abs[profiles[[i]]-truth]]];
      maxperr=Max[maxperr,Abs[points[[i,1]]-2t^2/Cosh[t/2]^2]],{i,Length[points]}];
   Join[KeyDrop[data,"profiles"],<|"max_state_error"->maxerr,"max_parameter_error"->maxperr,
     "passed"->(maxerr<10^-6&&maxperr<10^-6&&Max[points[[All,1]]]>3.5&&Last[points][[2]]>2)|>]
 ];
 out=TimeConstrained[MemoryConstrained[Quiet[Check[run[],$Failed]],256*1024*1024,$Failed],15,$Failed];
 out=audit[out];
 If[AssociationQ[out]&&TrueQ[out["passed"]],
   times={};valid=True;
   Do[timed=AbsoluteTiming[TimeConstrained[MemoryConstrained[Quiet[Check[run[],$Failed]],256*1024*1024,$Failed],15,$Failed]];
      out=audit[timed[[2]]];AppendTo[times,timed[[1]]];
      If[!AssociationQ[out]||!TrueQ[out["passed"]],valid=False;Break[]],{3}];
   rows=If[valid&&AssociationQ[out]&&TrueQ[out["passed"]],Join[<|"status"->"passed","seconds"->times,"median_seconds"->Median[times]|>,out],<|"status"->"failed_or_limited"|>],
   rows=<|"status"->"failed_or_limited"|>];
 path=FileNameJoin[{DirectoryName[$InputFileName],"physics_n4b_mathematica.json"}];
 Export[path,<|"version"->$Version,"scope"->"2 seed solves + 24 fixed .2 PALC steps, NDSolve machine shooting, 501-point full-state output per point, arclength audits included, analytic oracles outside timing; warnings invalidate; 15 sec / 256 MiB each run","result"->rows|>,"RawJSON"];
 Grid[{{"Reference status",rows["status"]},{"Median seconds",Lookup[rows,"median_seconds","unavailable"]},{"Full-state error",Lookup[rows,"max_state_error","unavailable"]}},Frame->All]
]
