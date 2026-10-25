(* ::Package:: *)
(* WolfSymb LibraryLink bridge: call the WolfSymb kernel from Mathematica.

   Get["/path/to/WolfSymb/mathematica/WolfSymb.wl"]
   WSSeries[Exp[Sin[x]], {x, 0, 400}]
   WolfSymbRun[Together[1/(x + I) + 1/(x - I)]]

   The library is WolfSymbLink.dylib (.so, .dll) built by CMake
   (target wolfsymb_librarylink); set $WolfSymbLibrary to its path if it
   is not in .build/native/librarylink/ next to this package. *)

BeginPackage["WolfSymb`"];

WolfSymbRun::usage = "WolfSymbRun[expr] evaluates expr (Series, Limit, Expand, Together, Cancel, Factor, D, N, Normal, SeriesCoefficient) in the WolfSymb kernel; expr is held unevaluated. WolfSymbRun[\"text\"] sends InputForm text.";
WSSeries::usage = "WSSeries[f, {x, x0, n}] is Series computed by WolfSymb.";
WSLimit::usage = "WSLimit[f, x -> x0] is Limit computed by WolfSymb.";
WSTogether::usage = "WSTogether[e]: Together by WolfSymb.";
WSCancel::usage = "WSCancel[e]: Cancel by WolfSymb.";
WSFactor::usage = "WSFactor[e]: Factor by WolfSymb (over Q, or Q(i) for non-real coefficients).";
WSExpand::usage = "WSExpand[e]: Expand by WolfSymb.";
WSD::usage = "WSD[f, x] or WSD[f, {x, n}]: derivatives by WolfSymb.";
WolfSymbVersion::usage = "WolfSymbVersion[] is the version of the loaded WolfSymb library.";
$WolfSymbLibrary::usage = "Path of the WolfSymb LibraryLink library.";
WolfSymb::err = "WolfSymb error `1`: `2`";

Begin["`Private`"];

$here = DirectoryName[$InputFileName];
If[!StringQ[$WolfSymbLibrary],
  $WolfSymbLibrary = SelectFirst[
    {FileNameJoin[{$here, "..", ".build", "native", "librarylink", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "..", ".build", "legacy", "build-rel", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "..", "build-rel", "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}],
     FileNameJoin[{$here, "WolfSymbLink." <> Internal`DynamicLibraryExtension[]}]},
    FileExistsQ, $Failed]];

run := run = LibraryFunctionLoad[$WolfSymbLibrary, "wolfsymb_run", {"UTF8String"}, "UTF8String"];
version := version = LibraryFunctionLoad[$WolfSymbLibrary, "wolfsymb_version", {}, "UTF8String"];

result[s_String, back_List : {}] := Module[{r = ToExpression[s, InputForm]},
  r = r /. back;
  Quiet[Remove @@ (ToString /@ back[[All, 1]])];
  If[MatchQ[r, $Failed["WolfSymb", _, _]], Message[WolfSymb::err, r[[2]], r[[3]]]; $Failed, r]];

(* Symbols whose names are not WolfSymb identifiers (Module variables like
   x$123, contexts) travel under temporary names and are mapped back. *)
validName[s_Symbol] := StringMatchQ[SymbolName[s], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &&
  MemberQ[{"Global`", $Context}, Context[s]];
rename[held_Hold] := Module[{syms, tmp},
  syms = DeleteDuplicates@Cases[held, s_Symbol /; Context[s] =!= "System`" && !validName[s], {0, Infinity}, Heads -> False];
  tmp = Table[Symbol["wsTmp" <> ToString[k] <> "z" <> ToString[$ModuleNumber]], {k, Length[syms]}];
  {held /. Thread[syms -> tmp], Thread[tmp -> syms]}];

send[held_Hold] := Module[{h, back}, {h, back} = rename[held];
  result[run[StringTake[ToString[h, InputForm], {6, -2}]], back]];  (* drop the Hold[ ] wrapper *)

SetAttributes[WolfSymbRun, HoldAll];
WolfSymbRun[s_String] := result[run[s]];
WolfSymbRun[e_] := send[Hold[e]];

call[head_String, args__] := With[{h = Symbol[head]}, send[Hold[h[args]]]];

WSSeries[f_, spec_List] := call["Series", f, spec];
WSLimit[f_, rule_Rule, opts___] := call["Limit", f, rule, opts];
WSTogether[e_] := call["Together", e];
WSCancel[e_] := call["Cancel", e];
WSFactor[e_] := call["Factor", e];
WSExpand[e_] := call["Expand", e];
WSD[f_, spec_] := call["D", f, spec];
WolfSymbVersion[] := version[];

End[];
EndPackage[];
