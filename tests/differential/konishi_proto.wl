(* The Konishi pipeline of N. Gromov's WeakCoupling4.nb (cells 3, 8, 17-20, 31, 109-168), verbatim
   apart from progress printing, for the timing comparison with examples/konishi_qsc.py
   (docs/docs/konishi-port.md). It reads QSCWeakCoupling2.m from the IntegrabilityProjects folder.

   Usage, in a kernel where HPL 2.0 is loaded first (it needs Global`$HPLPath):
     Global`$HPLPath = ".../2024_ABA_BFKL/SimonLongPaper/LongPaperNotes/HPL-2.0";
     Block[{$ContextPath = {"System`"}}, Get[ToFileName[{Global`$HPLPath}, "HPL.m"]]];
     Block[{$ContextPath = {"HPL`", "System`"}, $Context = "KonishiProto`"}, Get["konishi_proto.wl"]];
     KonishiProto`RunOrder /@ {2, 4, 6}  (* {ord, {Iterate, Purification, GluingAll s}, test, Delta} *)
   Everything lives in the context KonishiProto`. HPL's BeginPackage["HPL`", {"Global`"}] leaves
   Global` on the context path, so the path is reset below before QSCWeakCoupling2.m is read. *)

J1=2;J2=0;J3=0;
\[Chi]up={{0,0,0,-1},{0,0,1,0},{0,-1,0,0},{1,0,0,0}};
cutP=12;

Mt={(1)/(2)(J1+J2-J3+2),(1)/(2)(J1-J2+J3),(1)/(2)(-J1+J2+J3+2),(1)/(2)(-J1-J2-J3)};
Mh={(1)/(2)(\[CapitalDelta]-S+2-n),(1)/(2)(\[CapitalDelta]+S+n),(1)/(2)(-\[CapitalDelta]-S+2+n),(1)/(2)(-\[CapitalDelta]+S-n)}/.n->\[DoubleStruckCapitalN];
powp=-Mt;
powq=Series[Mh-1,{g,0,10}]//FullSimplify//Normal;
AAs=Table[I (Product[Mt[[a0]]-Mh[[j]],{j,4}]/Product[If[b != a0,Mt[[a0]]-Mt[[b]],1],{b,4}]),{a0,4}]/.n->\[DoubleStruckCapitalN];
BBs=Table[-I (Product[Mh[[a0]]-Mt[[j]],{j,4}]/Product[If[b != a0,Mh[[a0]]-Mh[[b]],1],{b,4}]),{a0,4}]/.n->\[DoubleStruckCapitalN];
Ad[1]=-AAs[[1]];Ad[2]=AAs[[2]];Ad[3]=1;Ad[4]=1;
X[u_]=(u+g Sqrt[(u)/(g)-2] Sqrt[(u)/(g)+2])/(2 g);

(* tools, cells 109-116 *)
(* HPL 2.0 is loaded beforehand (it needs Global`$HPLPath); only its context is put on the path *)
$ContextPath={"HPL`","System`"};
Get["/Users/k0959535/Dropbox/IntegrabilityProjects/2025 Norm/Kolya/QSCWeakCoupling2.m"];
Load\[CapitalSigma]tools;
LoadLarge\[Eta];
zetasimplify=(#//.\[Zeta][a___] :> MZV[{a}]//.MZV[{a__}] -> \[Zeta][a]/.HPL[{1},1] -> \[Zeta][1]/.\[Zeta][1] -> EulerGamma)&;
slpsi={PolyGamma[0,-I u]->-I \[Eta][{1},{1}][u]};
FFF=(#/.FF[a_] -> a)&;
ToFF=(#/.{a_Complex -> FF[a],a_Real -> FF[a]})&;
PR=(Null)&;

(* P ansatz, cells 121-132; Delta = 4 + 12 g^2 + ... (one loop from cell 95) *)
\[CapitalDelta]K=4+12 g^2;
Clear[cd];
cd[2,1,0]=-18;cd[3,1,0]=1;cd[4,1,0]=1/2;cd[4,2,0]=2;cd[4,3,0]=1/2;
cutcd=14;
slan={Table[cd[1,n]->g^(2n-1)Sum[g^(4+2m)( cd[1,n,m]+(\[Omega])/(g^2) d[1,n,m]),{m,0,cutcd}],{n,1,cutcd}],
Table[cd[2,1]->g^(2n-2)Sum[g^(2+2m)( cd[2,n,m]+\[Omega] d[2,n,m]),{m,0,cutcd}],{n,1,1}],
Table[cd[2,n]->g^(2n-2)Sum[g^(4+2m) ( cd[2,n,m]+\[Omega] d[2,n,m]),{m,0,cutcd}],{n,2,cutcd}],
Table[cd[3,1]->g^(2n-1)Sum[g^(2+2m) ( cd[3,n,m]+\[Omega] d[3,n,m]),{m,0,cutcd}],{n,1,1}],
Table[cd[3,n]->g^(2n-1)Sum[g^(4+2m) ( cd[3,n,m]+\[Omega] d[3,n,m]),{m,0,cutcd}],{n,2,cutcd}],
Table[cd[4,n]->g^(2n-2)Sum[g^(2m) ( cd[4,n,m]+\[Omega] d[4,n,m]),{m,0,cutcd}],{n,1,3}],
Table[cd[4,n]->g^2g^(2n-2)Sum[g^(2m) ( cd[4,n,m]+\[Omega] d[4,n,m]),{m,0,cutcd}],{n,4,cutcd}]}//Flatten//ExpandAll;
sld\[Omega]=\[CapitalDelta]->Normal[Series[Rationalize[\[CapitalDelta]K],{g,0,2}]]+Sum[(\[Delta][n]+\[Omega] \[Delta]\[Omega][n])g^(2n),{n,2,cutcd}]+\[Omega];
sld=sld\[Omega]/.\[Omega]->0;
PSdn={
(Ad[1])/(g x)+I Sum[(cd[1,n])/(x^(2n+1)),{n,cutP}],
Ad[2]+I Sum[(cd[2,n])/(x^(2n)),{n,cutP}],
Ad[3](x g)+Sum[(cd[3,n])/(x^(2n+1)),{n,cutP}],
Ad[4](x g)^2+Sum[(cd[4,n])/(x^(2n-2)),{n,cutP}]
};
PXs=Series[(g x)^(-J1/2)PSdn/.\[DoubleStruckCapitalN]->0/.S->2+\[Omega]/.sld/.slan,{\[Omega],0,1}]//Normal;
PD[u_]=Series[PXs/.x->X[u],{g,0,6}]//Simplify;
maxord=12;
PXS=Series[PXs/{g^2,1,1,1}/.x -> X[u],{g,0,maxord}]{g^2,1,1,1}//Simplify//Normal;
PXs0=Series[(PD[u])/({g^2,1,1,1})/.\[Omega]->0,{g,0,0}]{g^2,1,1,1}//Normal;

(* leading order, cells 134-142 *)
slpsi1=Solve[D[(slpsi/.u->u+I/2//ExpandAll),u]/.Rule->Equal,PolyGamma[1,1/2-I u]][[1]];
Qai0[u_]={{-6 I g^2,-18 I g^2 u,(3 g^2 u^2)/(2)-(g^2)/(8),g^2 u^3+(7 g^2 u)/(4)},{(72)/(5) I g^2 u,(3)/(10) I (12 u^2-1),-(1)/(5) (2 u^3)-(u)/(10),(1)/(160) (-(48 u^4)-72 u^2+1)},{-360 I g^2 u PolyGamma[1,(1)/(2)-I u]+(-360*g^2 - (60*I)*g^2*\[Eta][{1}, {3}][u+I/2]),-(90 u)-(15)/(2) I (12 u^2-1) PolyGamma[1,(1)/(2)-I u],(5)/(6) (3 (4 u^3+u) PolyGamma[1,(1)/(2)-I u]-4 I (3 u^2+1)),(5)/(32) ((48 u^4+72 u^2-1) PolyGamma[1,(1)/(2)-I u]-4 I u (12 u^2+19))},{0,0,0,-(I)/(6 g^2)}}\[Transpose]/.slpsi1/.etapp[u];
rascaleG=DiagonalMatrix[{1/g^2,1,1,g^2}];
QDN0=Collect[Qai0[u-I/2].rascaleG,g];
Qs0=PXs0.\[Chi]up.QDN0//Simplify;
qdn[0]=QDN0;
Qs=Qs0;
invpp0=Transpose[\[Chi]up.QDN0.\[Chi]up]/.u -> u+I//.etamm[u+I]//ExpandAll;
powQ=powq/.S->2;

(* main functions, cells 152, 157, 160, 161 (verbatim apart from progress printing) *)
Iterate[ord_]:=Block[{},QDN=ExpandAll[Sum[qdn[n],{n,0,ord/2-1}]]/.Sl;lhs=ExpandAll[(QDN/. u -> u+I//. etamm[u+I])-QDN];killg=#1/. g^a_ :> 0/;a>ord&;PXSord=killg[ExpandAll[Normal[PXS]]]/.Sl/.\[Omega]->0;Qstmp=killg[ExpandAll[Collect[-(\[Chi]up.PXSord).QDN,g]]]/.Sl;rhs=ExpandAll[killg[Collect[KroneckerProduct[PXSord,-Qstmp],g]]];dS=-ExpandAll[lhs+rhs]/.Sl;dSi=Table[ExpandAll[Sum[Transpose[dS][[a,b]] Transpose[invpp0][[b,c]],{b,4}]],{a,4},{c,4}];dSi=ExpandAll[dSi//. etacomb];dif=ExpandAll[Collect[dSi,{g,\[Eta][__][__],u}]];Bs=Table[\[CapitalSigma]f[dif[[AA0,BB0]]],{AA0,4},{BB0,4}];Bs=ExpandAll[FFF[ExpandAll[Bs+g^ord Table[bb[ord][i,j] ,{i,4},{j,4}]]]];
mat=Transpose[Table[ExpandAll[Sum[Bs[[a,b]] Transpose[QDN0][[b,c]],{b,4}]],{a,4},{c,4}]];
eee=Table[killg[ExpandAll[mat[[AA0,BB0]]]],{AA0,4},{BB0,4}];
qdn[(ord)/(2)]=Table[(Collect[eee[[AA0,BB0]],\[Eta][__][__],Collect[#,\[Eta][__][__],GG]&]//Expand)//.etacomb/.GG[a_]:>a,{AA0,4},{BB0,4}];
QDN=ExpandAll[Sum[qdn[n],{n,0,ord/2}]];Qs=killg[ExpandAll[-(\[Chi]up.PXSord).QDN]];lhs=ExpandAll[(QDN/. u -> u+I//. etamm[u+I])-QDN];rhs=ExpandAll[killg[Collect[KroneckerProduct[PXSord,killg[-Qs]],g]]];iterTest[ord]=Union[Flatten[ExpandAll[ExpandAll[lhs+rhs]/. g^ord -> 0]]]==={0};]

Purification[ord_]:=Block[{},killg=#1/. g^a_ :> 0/;a>ord&;killg0=#1/. g^a_ :> 0/;a>ord-2&;BBBs={-BBs[[1]],-BBs[[2]],1,-1};Qasm=ExpandAll[Normal[Series[rascaleG.BBBs u^powQ/. sld/. S -> 2/. L -> 2,{g,0,ord}]]];Qexp=ExpandAll[Normal[Qs/. \[Eta][bbb___,{aaa__}][u] :> etal[aaa]]];eq0=ExpandAll[FFF[Normal[Series[ExpandAll[Normal[Series[Normal[(Collect[ToFF[Qexp],g])/(Collect[ToFF[Qasm],g])-1],{g,0,ord}]]],{u,Infinity,14},Assumptions -> u>0]]]];eq0={eq0[[1]],eq0[[2]],eq0[[3]],killg0[eq0[[4]]]};eq1=CoefficientList[Normal[eq0]/. Log[u] -> 0/. u^a_ :> 0/;a<0,u];eq2=CoefficientList[u^100 (Normal[eq0]/. Log[u] -> 0/. u^a_ :> 0/;EvenQ[a]),u];eq3=Table[Coefficient[Normal[eq0]/. Log[u] -> lu/. Log[(1)/(u)] -> -lu,lu,ii],{ii,ord}];bbs=Union[Cases[QDN,bb[__][__],Infinity]~Join~Cases[QDN,\[Delta][__],Infinity]];
Quiet[
slb1=Solve[LogicalExpand[Series[{eq1,eq2}/.Sl,{g,0,ord}] == 0],bbs][[1]];slb2=Solve[LogicalExpand[Series[eq3/.Sl/. slb1,{u,0,10}] == 0],bbs][[1]];slbs=Solve[Flatten[{slb1,slb2}/. Rule -> Equal],bbs][[1]];];
Sl=Flatten[{Sl,slbs}/.Rule->Equal]//Solve//Last;
Do[qdn[(oo)/(2)]=ExpandAll[qdn[(oo)/(2)]/.Sl//. slbs],{oo,2,ord,2}];
Qs=ExpandAll[Qs//. slbs];purBB[ord]=Union[Cases[Qs,bb[__][__],Infinity]];]

PSt0=Normal[Simplify[Series[(PXs)/({g^2,1,1,1})/. x -> (1)/(X[u])/.\[Omega]->0,{g,0,cutcd}] {g^2,1,1,1}]];

GluingAll[upw_,ord_]:=Block[{},QDN=ExpandAll[Sum[qdn[n],{n,0,ord/2}]/. Sl];
PSt=PSt0/.Sl;
qtFromP=Collect[PSt.\[Chi]up.(QDN/. u -> u+I),g]/. g^a_ :> 0/;a>ord;
gluing\[Alpha]=g^2 Sum[\[Alpha][i] g^(2 i),{i,0,ord+4}];
gluing\[Alpha]Inv=Normal[Simplify[Series[(1)/(gluing\[Alpha]),{g,0,10}]]];
Qs6lower=Collect[Qs,g]/. g^a_ :> 0/;a>ord-six+2;
qtmu[1]=gluing\[Alpha] Qs6lower[[3]]//. etapp[u];qtmu[2]=-gluing\[Alpha] Qs6lower[[4]]//. etapp[u];qtmu[3]=gluing\[Alpha]Inv Qs6lower[[1]]//. etapp[u];qtmu[4]=-gluing\[Alpha]Inv Qs6lower[[2]]//. etapp[u];qtFrimGluing=Table[Normal[ExpandAll[zetasimplify[Series[Collect[qtmu[aa],\[Eta][__][__]],{u,0,upw}]//. Sl]]]/. u -> -u,{aa,4}]/. g^a_ :> 0/;a>ord;nn=ord-2;
difq=Collect[qtFrimGluing-qtFromP,g];
slg[-2]={};
Do[
slg[nn]=Simplify[Last[Solve[LogicalExpand[ExpandAll[zetasimplify[0 == Series[Collect[Coefficient[difq,g,nnn],{u,\[Eta][__][__]},ExpandAll]/. Sl//. Flatten[Table[slg[mm],{mm,-2,nnn-2,2}]],{u,0,upw}]]]]//ExpandAll]]],{nnn,0,nn,2}];Sl=Last[Solve[Flatten[{Sl,Table[slg[mm],{mm,-2,nn,2}]}]/. Rule -> Equal]]//Expand;Do[qdn[(oo)/(2)]=ExpandAll[qdn[(oo)/(2)]//. Sl],{oo,2,ord+2,2}];Slord[ord]=Sl;]

Sl={};
qdn[0]=QDN0;
Qs=Qs0;
pwu=6;
timings=<||>;
RunOrder[ord_]:=Module[{t1,t2,t3},
  t1=First@AbsoluteTiming[Iterate[ord]];
  t2=First@AbsoluteTiming[Purification[ord]];
  t3=First@AbsoluteTiming[GluingAll[pwu,ord]];
  timings[ord]={t1,t2,t3};
  {ord,{t1,t2,t3},iterTest[ord],Collect[Normal[Series[\[CapitalDelta]/.sld/.Sl,{g,0,ord+2}]],g,Simplify]}];
