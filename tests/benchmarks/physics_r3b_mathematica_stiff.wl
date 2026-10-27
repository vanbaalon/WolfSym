(* Authored analytic controls. No archived notebook code is evaluated. *)
Module[{rows = {}, specs, t, vars, lambdas, phi, e, rhs, initial, exact,
  transform, inverse, equations, span, sol, seconds, samples, errors, steps,
  raw, name, stiffness, goal, repetition, path, complete, domains},
 path = FileNameJoin[{DirectoryName[$InputFileName], "physics_r3b_mathematica_stiff.json"}];
 specs = Join[Flatten[Table[{name, k}, {name, {"slow", "gamma", "transient", "coupled"}}, {k, {100, 100000}}], 1], {{"slow", 1}}];
 Do[
  {name, stiffness} = spec;
  vars = {Unique["r3bu"], Unique["r3bv"]};
  lambdas = {1, stiffness}; phi = 1/(1+t);
  transform = If[name == "coupled", {{1,1},{1,-1}}, IdentityMatrix[2]];
  inverse = Inverse[transform];
  e = inverse . (#[t]& /@ vars) - {phi,phi};
  rhs = transform . (-{phi^2,phi^2} - lambdas e - If[name == "gamma", LogGamma[2+#]& /@ e, e^2]);
  initial = transform . If[name == "transient", {2,2}, {1,1}];
  exact = transform . ({phi,phi} + If[name == "transient", (# Exp[-# t]/(# + 1 - Exp[-# t])& /@ lambdas), {0,0}]);
  span = If[name == "transient", 10/stiffness, 1];
  equations = Join[Thread[(Derivative[1][#][t]& /@ vars) == rhs], Thread[(#[0]& /@ vars) == initial]];
  samples = DeleteDuplicates[Join[Table[k span/64, {k,1,64}], Flatten[Table[(k+q) span/64, {k,0,63}, {q,{1/3,2/3}}]]]];
  Do[
   steps = 0;
   raw = TimeConstrained[
     AbsoluteTiming[
       sol = With[{eq = equations, unknowns = vars, right = span},
         NDSolveValue[eq, unknowns, {t,0,right}, WorkingPrecision->45,
          AccuracyGoal->24, PrecisionGoal->24, InterpolationOrder->All, Method->"StiffnessSwitching",
          MaxSteps->100000, StepMonitor :> steps++]];
       domains = If[MatchQ[sol,{_InterpolatingFunction,_InterpolatingFunction}], #["Domain"]& /@ sol, {}];
       complete = Length[domains]==2 && And@@(#[[1,1]]<=0 && #[[1,2]]>=span& /@ domains);
       errors = If[complete, Table[With[{truth=N[exact /. t->x,45], value=(#[N[x,45]]& /@ sol)}, Max[Abs[value-truth]]/(1+Max[Abs[truth]])], {x,samples}], {}];
       If[complete,Max[errors],Null]
     ], 15, $Aborted];
   AppendTo[rows, If[raw === $Aborted,
     <|"fixture"->name,"stiffness"->stiffness,"repetition"->repetition,"status"->"timeout"|>,
     <|"fixture"->name,"stiffness"->stiffness,"repetition"->repetition,"status"->If[complete && NumericQ[raw[[2]]],"completed","incomplete"],
       "secondsIncludingValidation"->raw[[1]],"scaledSampleError"->ToString[raw[[2]],InputForm],"steps"->steps,
       "domains"->ToString[domains,InputForm],"workingPrecision"->45,"accuracyGoal"->24,"precisionGoal"->24,"sampleCount"->Length[samples]|>]];
   Export[path,<|"date"->"2026-10-27","version"->$Version,"system"->$SystemID,"method"->"StiffnessSwitching; InterpolationOrder All; independent authored analytic controls", "rows"->rows|>,"RawJSON"],
   {repetition,1,1}],
  {spec,specs}];
 Grid[Prepend[({#["fixture"],#["stiffness"],#["repetition"],#["status"],Lookup[#,"secondsIncludingValidation",Missing[]],Lookup[#,"scaledSampleError",Missing[]]}& /@ rows),
 {"fixture","parameter","repeat","status","seconds with validation","scaled error"}],Frame->All]
]
