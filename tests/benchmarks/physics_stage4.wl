(* Authored numeric gate. Run through Wolfbook on an existing idle kernel. *)
Block[{$MaxExtraPrecision=1000},Module[{base=DirectoryName[$InputFileName],cases,rows={},expr,v,direct,method,times,cold,d,k},
 cases=Import[FileNameJoin[{base,"physics_stage4_inputs.json"}],"RawJSON"];
 Do[
  expr=ToExpression[c["mathematica"],InputForm];
  Do[
   direct=N[expr,d+60];v=direct;method="direct N";
   If[c["name"]=="harmonic-order-near-one",
    v=N[Sum[(-1)^k (StieltjesGamma[k]-StieltjesGamma[k,5/3]) (10^-40)^k/k!,{k,0,5}],d+60];method="Laurent difference through order 5"];
   If[c["name"]=="hurwitz-near-pole",
    v=N[10^20+Sum[(-1)^k StieltjesGamma[k,2/3] (10^-20)^k/k!,{k,0,8}],d+60];method="Laurent through order 8"];
   N[expr,d];
   times=Table[First[AbsoluteTiming[Do[N[expr,d],{10}]]]/10,{7}];
   cold=Table[ClearSystemCache[];First[AbsoluteTiming[N[expr,d]]],{7}];
   AppendTo[rows,<|"name"->c["name"],"digits"->d,"real"->ToString[Re[v],InputForm],"imag"->ToString[Im[v],InputForm],"reference_method"->method,"direct_real"->ToString[Re[direct],InputForm],"direct_imag"->ToString[Im[direct],InputForm],"seconds"->Median[cold],"cached_seconds"->Median[times]|>],
   {d,{50,80}}],{c,cases}];
 Export[FileNameJoin[{base,"physics_stage4_mathematica.json"}],<|"version"->$Version,"rows"->rows|>,"RawJSON"];
 Grid[Prepend[({#["name"],#["digits"],#["seconds"]}& /@ rows),{"Case","Digits","Seconds per N"}],Frame->All,Alignment->Left]
]]
