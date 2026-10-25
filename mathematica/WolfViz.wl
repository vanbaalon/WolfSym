(* Portable WolfSymb figures in Wolfbook/Wolfram notebooks. No symbolic evaluation
   or external fetch occurs when opening a saved publication bundle. *)
BeginPackage["WolfViz`"];
WolfVizFigure::usage="WolfVizFigure[directory] displays a saved WolfSymb publication SVG with a link to the offline interactive HTML. It verifies recorded file hashes before display.";
WolfVizScript::usage="WolfVizScript[path, python] runs a core WolfSymb .ws script with --figures and returns its saved figures. python is the WolfSymb environment executable.";
WolfVizFigure::bad="Invalid or altered WolfSymb publication bundle: `1`.";
WolfVizScript::bad="WolfSymb script failed: `1`.";
Begin["`Private`"];
WolfVizFigure[path_String]:=Module[{dir=ExpandFileName[path],m,names,ok,svg},
 If[FileType[dir]===File,dir=DirectoryName[dir]];
 m=Quiet@Check[Import[FileNameJoin[{dir,"manifest.json"}],"RawJSON"],$Failed];
 If[!AssociationQ[m]||Lookup[m,"format",""]=!="wolfviz.publication/1",Message[WolfVizFigure::bad,path];Return[$Failed]];
 names=Keys[m["files"]];
 ok=And@@(MemberQ[{"figure.html","figure.json","figure.svg","figure.pdf","figure.png"},#]&&FileExistsQ[FileNameJoin[{dir,#}]]&&
    IntegerString[FileHash[FileNameJoin[{dir,#}],"SHA256"],16,64]===m["files"][#]["sha256"]&/@names);
 If[!TrueQ[ok],Message[WolfVizFigure::bad,path];Return[$Failed]];
 svg=If[MemberQ[names,"figure.svg"],Quiet@Check[Import[FileNameJoin[{dir,"figure.svg"}]],Style["SVG preview unavailable",Gray]],Style["Open the interactive figure",Gray]];
 Grid[{{svg},{Hyperlink["Open interactive WolfSymb figure",URLBuild[<|"Scheme"->"file","Path"->FileNameSplit[FileNameJoin[{dir,"figure.html"}]]|>]]},
 {Style["Saved offline view; numerical trust and source are retained in the manifest.",10,Gray]}},Alignment->Left]
];
WolfVizScript[path_String,python_String:"python3"]:=Module[{full=ExpandFileName[path],run,dir,sub},
 run=RunProcess[{python,"-m","wolfsymb","run","--figures",full}];
 If[run["ExitCode"]=!=0,Message[WolfVizScript::bad,run["StandardError"]];Return[$Failed]];
 dir=FileNameJoin[{DirectoryName[full],FileBaseName[full]<>"-figures"}];
 sub=Sort[FileNames["figure-*",dir]];
 Grid[Prepend[({WolfVizFigure[#]}&/@sub),{Style["WolfSymb script figures",Bold]}],Alignment->Left]
];
End[];
EndPackage[];
