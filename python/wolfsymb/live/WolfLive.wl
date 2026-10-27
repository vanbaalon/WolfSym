(* Original read-only bridge to Wolfbook WBPrint. No new kernel or worker. *)
BeginPackage["WolfLive`"];
WolfLiveWatch::usage="WolfLiveWatch[path, seconds:30] watches an atomic WolfSymb live JSON snapshot and updates one WBPrint output. Returns the last snapshot; no controls or process execution. Text, metrics, progress, tables and sampled series are rendered; portable figure specs remain available for offline HTML.";
WolfLiveWatch::bad="Invalid live snapshot or unavailable WBPrint: `1`.";
Begin["`Private`"];
valid[s_]:=AssociationQ[s]&&Lookup[s,"schema",""]==="wolfsymb.live/1"&&StringQ[Lookup[s,"run_id",0]]&&
 StringQ[Lookup[s,"title",None]]&&MemberQ[{"running","completed","failed","cancelled"},Lookup[s,"status",None]]&&
 IntegerQ[Lookup[s,"sequence",None]]&&s["sequence"]>=0&&AssociationQ[Lookup[s,"slots",None]]&&Length[s["slots"]]<=256;
metric[v_]:=If[AssociationQ[v]&&KeyExistsQ[v,"numeric_value"],With[{n=v["numeric_value"]},Row[{n["real"],If[Lookup[n,"imag","0"]==="0","", " + ("<>ToString[n["imag"]]<>") I"]," (",n["digits"]," digits; ",n["source"],")"}]],v];
slot[k_,v_]:=Row[{Style[k<>"  ",Bold],Switch[Lookup[v,"kind",""],
 "text",Lookup[v,"text",""],"metric",metric[Lookup[v,"value",""]],
 "progress",Row[{Lookup[v,"label",""]," ",If[NumericQ[v["value"]],ToString[Round[100 v["value"],.1]]<>"%","working"]}],
 "table",Grid[Prepend[v["rows"],v["columns"]],Frame->All],
 "series",If[ListQ[v["points"]]&&Length[v["points"]]<=10000,ListLinePlot[v["points"],ImageSize->400,PlotRange->All,AxesLabel->{"x","y"}],"Invalid series"],
 "figure","Portable figure retained; open the exported HTML view",_,"Unsupported slot"]}];
WolfLiveWatch[path_String,seconds_:30]:=Module[{file=ExpandFileName[path],stop,last=Missing["NoSnapshot"],s,id=None,seq=-1},
 If[!NumericQ[seconds]||!TrueQ[0<seconds<=3600]||Length[DownValues[Global`WBPrint]]==0,Message[WolfLiveWatch::bad,path];Return[$Failed]];
 stop=AbsoluteTime[]+seconds;
 While[AbsoluteTime[]<stop,
  If[FileExistsQ[file]&&FileByteCount[file]<=64*1024^2,
   s=Quiet@Check[Import[file,"RawJSON"],$Failed];
   If[valid[s]&&(id===None||s["run_id"]===id)&&s["sequence"]>seq,
    id=s["run_id"];seq=s["sequence"];last=s;
    Global`WBPrint["sequence=",ToString[seq]," status=",s["status"]," ",Column[Prepend[KeyValueMap[slot,s["slots"]],Style[s["title"],Bold]]]];
    If[MemberQ[{"completed","failed","cancelled"},s["status"]],Break[]]
   ]
  ];Pause[.1]
 ];last
];
End[];
EndPackage[];
