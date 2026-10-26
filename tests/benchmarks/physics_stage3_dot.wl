(* Generated exact benchmark; evaluate via Wolfbook, not a headless kernel. *)
Module[{data, rows, run, path, result},
 path = DirectoryName[$InputFileName];
 data = Import[FileNameJoin[{path,"physics_stage3_dot_inputs.json"}],"RawJSON"];
 run[c_] := Module[{a,b,fn,v,first,times,batch,dt,reps=1,valid,signature,signatureFile,signatureHash,rank,n,setup=0,op=c["op"],convert},
   convert[z_String] := ToExpression[z,InputForm]; convert[z_List] := convert /@ z; convert[z_] := z;
   a=convert[c["A"]]; b=convert[c["B"]];
   If[KeyExistsQ[c,"sparse_shape"],a=SparseArray[(#[[1;;2]]+1 -> #[[3]])& /@ a,c["sparse_shape"]]];
   Switch[op,
     "solve", fn=Function[Null,LinearSolve[a,b]],
     "rank", fn=Function[Null,MatrixRank[a]],
     "null", fn=Function[Null,NullSpace[a]],
     "rref", fn=Function[Null,RowReduce[a]],
     "det", fn=Function[Null,Det[a]],
     "dot", fn=Function[Null,a.b],
     "chain", fn=Function[Null,(a.b).a],
     "power", fn=Function[Null,MatrixPower[a,c["exponent"]]],
     "coeff", fn=Function[Null,CoefficientArrays[a,{x1,x2,x3,x4,x5,x6}]],
     "lll", fn=Function[Null,LatticeReduce[a]],
     "reuse", setup=First[AbsoluteTiming[With[{f=LinearSolve[a]},fn=Function[Null,f[b]]]]]
   ];
   {first,v}=AbsoluteTiming[fn[]];
   While[True,dt=First[AbsoluteTiming[Do[fn[],{reps}]]];If[dt>=0.05||reps>=100,Break[]];reps=Min[100,2*reps]];
   times=Table[First[AbsoluteTiming[Do[fn[],{reps}]]]/reps,{5}];
   valid=Switch[op,
     "solve"|"reuse",And@@(TrueQ[Together[#]==0]& /@ Flatten[Normal[a.v-b]]),
     "rank",v==Length[a],
     "null",Length[v]==Last[Dimensions[a]]-Length[a]&&MatrixRank[v]==Length[v]&&And@@(TrueQ[#==0]& /@ Flatten[a.Transpose[v]]),
     "rref",n=Length[a];v[[All,1;;n]]==IdentityMatrix[n]&&And@@(TrueQ[#==0]& /@ Flatten[a.Join[-v[[All,n+1;;]],IdentityMatrix[Last[Dimensions[a]]-n]]]),
     "coeff",And@@(TrueQ[Expand[#]==0]& /@ (Normal[v[[1]]]+v[[2]].{x1,x2,x3,x4,x5,x6}+v[[3]].{x1,x2,x3,x4,x5,x6}.{x1,x2,x3,x4,x5,x6}+v[[4]].{x1,x2,x3,x4,x5,x6}.{x1,x2,x3,x4,x5,x6}.{x1,x2,x3,x4,x5,x6}-a)),
     "lll",Det[v.Transpose[v]]==Det[a.Transpose[a]],
     _,True];
   signature=Switch[op,"null",{Length[v]},"coeff",{Length[v]},"lll",{Det[v.Transpose[v]]},_,Flatten[{Normal[v]}]];
   signature=ToString[#,InputForm]& /@ (Together[signature/.{g->3,x1->2,x2->3,x3->5,x4->7,x5->11,x6->13}]);
   signatureFile=FileNameJoin[{path,"physics_stage3_dot_signature.tmp"}];
   Export[signatureFile,StringRiffle[signature,"\n"]<>"\n","Text",CharacterEncoding->"UTF8"];
   signatureHash=FileHash[signatureFile,"SHA256","HexString"];DeleteFile[signatureFile];
   <|"id"->c["id"],"first_seconds"->first,"operator_setup_seconds"->setup,"samples_seconds"->times,"median_seconds"->Median[times],"batch_repetitions"->reps,"valid"->valid,"signature_sha256"->signatureHash,"signature_count"->Length[signature]|>
 ];
 rows=Table[TimeConstrained[run[c],180,<|"id"->c["id"],"timeout"->True|>],{c,data["cases"]}];
 result=<|"schema"->"wolfsymb-physics-matrix-benchmark/1","system"->"Mathematica","version"->$Version,"system_id"->$SystemID,"processor_count"->$ProcessorCount,"input_sha256"->FileHash[FileNameJoin[{path,"physics_stage3_dot_inputs.json"}],"SHA256","HexString"],"results"->rows|>;
 Export[FileNameJoin[{path,"physics_stage3_dot_mathematica.json"}],result,"RawJSON"];
 Grid[Prepend[({#["id"],#["median_seconds"],#["valid"]}& /@ rows),{"Task","Seconds (median)","Checked"}],Frame->All]
]
