(* Evaluate through Wolfbook on the existing physics benchmark kernel.
   Endpoints requested; NDSolve still constructs its interpolating solution.
   No observer/UI overhead, and no claim of identical internal methods. *)
Module[{one, records, path},
 one[end_] := Module[{x, v, t, solve, times, value},
   solve[] := Module[{s}, s = NDSolveValue[{x'[t] == v[t], v'[t] == -x[t], x[0] == 1., v[0] == 0.}, {x, v}, {t, 0., end}, AccuracyGoal -> 12, PrecisionGoal -> 9, MaxStepSize -> .02, MaxSteps -> 100000]; Through[s[end]]];
   solve[];
   times = Table[First[AbsoluteTiming[value = solve[]]], {5}];
   <|"end" -> end, "max_step" -> .02, "seconds" -> times, "median_seconds" -> Median[times], "endpoint" -> value, "max_absolute_error" -> Max[Abs[value - {Cos[end], -Sin[end]}]]|>];
 records = <|"version" -> $Version, "system" -> $SystemID, "scope" -> "warm NDSolveValue endpoint, no UI; dense solution internally retained; automatic method", "cases" -> (one /@ {10., 100.})|>;
 path = FileNameJoin[{DirectoryName[$InputFileName], "physics_n3_jobs_mathematica.json"}];
 Export[path, records, "RawJSON"];
 Grid[Prepend[({#["end"], #["median_seconds"], #["max_absolute_error"]} & /@ records["cases"]), {"End time", "Median seconds", "Endpoint error"}], Frame -> All]
]
