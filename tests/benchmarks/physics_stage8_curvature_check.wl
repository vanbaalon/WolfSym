(* Independent authored coefficient check; no imported notebook definitions. *)
Begin["PhysicsStage8Check`"];
check[n_] := Module[{xx,yy,gg=2,bi,s0x,s0y,s1x,s1y,aa,bb,p,jac,terms,rows,fold,total},
 bi=Table[N[BesselI[k,8 Pi],70],{k,0,n}];
 s0x=Sum[bi[[k+1]]xx^-k,{k,1,n,2}];s0y=s0x/.xx->yy;
 s1x=Sum[k*bi[[k+1]]xx^-k/Pi,{k,2,n,2}];s1y=s1x/.xx->yy;
 aa=(xx-yy)(xx yy+1);bb=(xx+yy)(xx yy-1);
 p=((xx^4-1)(yy^4-1)bi[[2]]*(2gg^2*s0x^2*aa^2+2gg*s0x*(gg*s0y*bb^2+2xx yy*(s1x*aa+s1y*bb))+xx^2 yy^2*s1y^2)-2gg*(xx^2+1)(yy^2+1)bi[[2]]^2*aa*bb*(gg*s0x*aa-xx yy*s1y)-2xx yy*(xx^2+1)(yy^2+1)bi[[3]]*s0x*bb*(gg*s0x*aa+xx yy*(s1x-s1y))/Pi)*gg/(xx^5 yy^5 bi[[2]]^3);
 jac=Sum[xx^(-2k),{k,0,Floor[n/2]}];
 terms=List@@Expand[p*jac];
 rows=Table[With[{a=Exponent[term,xx],b=Exponent[term,yy]}, {a,b,term/(xx^a yy^b)}],{term,terms}];
 rows=Select[rows,#[[1]]+#[[2]]>=-n&];rows=({#[[1]]-1,#[[2]],#[[1]]*#[[3]]}&/@rows);
 rows=Select[rows,Abs[#[[1]]]+Abs[#[[2]]]<=n&];
 fold[{a_,b_,v_}]:=Module[{r=If[a<-1,-a-2,a],s=If[b<-1,-b-2,b],h=v},If[r<s,{r,s}={s,r};h=-h];If[{r,s}=={0,-1},h=0];{r+1,s+1,-2Sin[Pi(r-s)/2]*h}];
 rows=fold/@rows;total=GatherBy[rows,Take[#,2]&];
 Sort[({#[[1,1]],#[[1,2]],Total[#[[All,3]]]}&/@total)]
];
End[];
