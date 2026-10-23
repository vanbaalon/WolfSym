(* Evaluation only. Run in Wolfbook. No reference result is a training label. *)
BeginPackage["WolfSymbNeuralBenchmark`"];
RunSuite::usage = "RunSuite[suitePath, reportPath] evaluates a frozen synthetic suite and writes JSON.";
Begin["`Private`"];
$runnerDigest = IntegerString[FileHash[$InputFileName, "SHA256"], 16, 64];

safeRead[text_String] := Module[{heads},
  If[!StringMatchQ[text, RegularExpression["[A-Za-z0-9\\[\\], \\-]+"]], Return[$Failed]];
  heads = StringCases[text, RegularExpression["[A-Za-z][A-Za-z0-9]*(?=\\s*\\[)"]];
  If[!AllTrue[heads, MemberQ[{"Plus", "Times", "Power", "Rational"}, #] &], Return[$Failed]];
  TimeConstrained[MemoryConstrained[ToExpression[text, InputForm], 512*1024^2, $Failed], 5, $Failed]
];

checkedEqual[left_, right_, seconds_] := TrueQ[
  TimeConstrained[MemoryConstrained[Together[left - right] === 0, 512*1024^2, False], seconds, False]
];

SetAttributes[measureOperation, HoldFirst];
measureOperation[expression_, seconds_, megabytes_] := Module[{timing, result, status},
  {timing, result} = AbsoluteTiming[
    Quiet[Check[TimeConstrained[
      MemoryConstrained[expression, megabytes*1024^2, "WSN_MEMORY"], seconds, "WSN_TIMEOUT"], $Failed]]
  ];
  status = Which[result === "WSN_TIMEOUT", "timeout", result === "WSN_MEMORY", "memory_limit",
                 result === $Failed || result === $Aborted, "error", True, "ok"];
  {timing, result, status}
];

RunSuite[suitePath_String, reportPath_String] := Block[
  {$Context = "WolfSymbNeuralEvaluation" <> StringReplace[CreateUUID[], "-" -> ""] <> "`",
   $ContextPath = {"System`", "WolfSymbNeuralBenchmark`"}},
  Module[{suite, config, moduleChecks = {}, observations = {}, input, value, operation, measured,
          warmup, row, report, verifySeconds, task, output, name, limit, mode},
    suite = Import[suitePath, "RawJSON"];
    If[!AssociationQ[suite] || suite["schema"] =!= "mathematica-suite/1" ||
       suite["purpose"] =!= "evaluation_only", Return[$Failed]];
    config = suite["config"];
    If[!AllTrue[config["operations"], MemberQ[{"Simplify", "FullSimplify"}, #] &] ||
       !AllTrue[config["time_limits"], NumberQ[#] && 0 < # <= 300 &] ||
       !AllTrue[config["cache_modes"], MemberQ[{"cold", "warm"}, #] &] ||
       !IntegerQ[config["memory_limit_mb"]] || !(1 <= config["memory_limit_mb"] <= 512), Return[$Failed]];
    verifySeconds = Min[5, config["verification_seconds"]];
    Do[
      input = safeRead[task["input_fullform"]];
      If[input === $Failed, Return[$Failed]];
      Do[
        value = safeRead[output["fullform"]];
        If[value === $Failed, Return[$Failed]];
        AppendTo[moduleChecks, <|"task_id" -> task["id"], "strategy" -> output["strategy"],
          "leaf_count" -> LeafCount[value], "equivalent" -> checkedEqual[input, value, verifySeconds]|>],
        {output, task["module_outputs"]}];
      Do[
        operation = If[name === "Simplify", Simplify, FullSimplify];
        (* Both regimes start cold; warm does one unmeasured priming call. *)
        ClearSystemCache[];
        warmup = If[mode === "warm", measureOperation[operation[input], limit, config["memory_limit_mb"]], {0., Null, "not_run"}];
        measured = measureOperation[operation[input], limit, config["memory_limit_mb"]];
        row = <|"task_id" -> task["id"], "operation" -> name, "time_limit" -> limit,
          "cache_mode" -> mode, "seconds" -> measured[[1]], "status" -> measured[[3]],
          "warmup_seconds" -> warmup[[1]], "warmup_status" -> warmup[[3]], "input_leaf_count" -> LeafCount[input],
          "leaf_count" -> Null, "equivalent" -> False, "output_input_form" -> Null|>;
        If[measured[[3]] === "ok", row["leaf_count"] = LeafCount[measured[[2]]];
          row["equivalent"] = checkedEqual[input, measured[[2]], verifySeconds];
          row["output_input_form"] = ToString[measured[[2]], InputForm]];
        AppendTo[observations, row],
        {name, config["operations"]}, {limit, config["time_limits"]}, {mode, config["cache_modes"]}],
      {task, suite["tasks"]}];
    report = <|"schema" -> "mathematica-report/1", "purpose" -> "evaluation_only",
      "suite_id" -> suite["suite_id"], "suite_sha256" -> IntegerString[FileHash[suitePath, "SHA256"], 16, 64],
      "runner_sha256" -> $runnerDigest,
      "wolfram_version" -> $Version, "system_id" -> $SystemID,
      "machine" -> <|"processor" -> $ProcessorType, "processor_count" -> $ProcessorCount,
                      "kernel_memory_bytes" -> MemoryInUse[], "kernel_peak_bytes" -> MaxMemoryUsed[]|>,
      "module_checks" -> moduleChecks, "runs" -> observations|>;
    Export[reportPath, report, "RawJSON"];
    Grid[{{"Tasks", Length[suite["tasks"]]}, {"Reference observations", Length[observations]},
      {"Module checks passed", Count[moduleChecks, item_ /; TrueQ[item["equivalent"]]]},
      {"Unchecked returned reference results", Count[observations, item_ /; item["status"] === "ok" && !TrueQ[item["equivalent"]]]},
      {"Report", reportPath}}, Frame -> All, Alignment -> Left]
  ]
];
End[];
EndPackage[];
