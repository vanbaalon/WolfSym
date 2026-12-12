# Converter changes made by the core sessions (December 2026)

This note is for the owner of the converter (`python/wolfsymb/convert.py`, physics roadmap stage 1). It lists the
changes the core sessions made to the converter, and one change they need but did not make.

## Changes made

| Commit | Change | Why |
|---|---|---|
| 1705fc9 | `f[n_] := f[n] = rhs` is kept as written: the inner assignment becomes `setCase(f(n), rhs)` | The memo values stay stored like Mathematica's DownValues (the script functions' automatic cache is cleared by every global assignment) |
| 1705fc9 | `x_Integer` (and `_Integer`) in a definition adds the guard `headQ(x, "Integer")` | The definition applies only to arguments with that head, as in Mathematica |
| 1705fc9 | `Print` converts to `mmaPrint` (was `show`) | Output reaches the Mathematica side as Mathematica prints it |
| 1705fc9 | `LeafCount`, `ByteCount`, `StringLength`, `ExpressionSize` map to their script functions | VS-bootstrap feedback |
| 1705fc9 | `CoefficientRules[Expand[e], ...]` drops the `Expand` | `coefficientRules` normalises first; expanding first only builds a large intermediate |
| 2e21709 | `Import`, `Export`, `ImportString`, `ExportString` map to `readData`, `writeData`, `parseData`, `formatData` | The data I/O stage IO1; since IO2/IO3 these also read CSV, TSV, tables, NPY, NPZ, Matrix Market and WXF |

## Parallel heads (applied 2026-12-12, user-approved)

The open-items plan (E1) added worker-process parallel forms to the script language. They are `parallelTable`,
`parallelSum` and `parallelMap` (module `wolfsymb.parallel`). The converter still maps Mathematica's parallel
functions as follows (before this change they went to the sequential forms):

| Mathematica | Before | Now |
|---|---|---|
| `ParallelTable[body, iter...]` | `table` | `parallelTable` for the outermost iterator, `table` for inner ones |
| `ParallelSum[body, iter...]` | `sum` | `parallelSum` for the outermost iterator, `sum` for inner ones |
| `ParallelMap[f, list]` | `map` | `parallelMap` |
| `ParallelDo` | `do` | unchanged (its body works by side effects) |

The change: `binder_form` takes `outer=` (the head of the outermost iterator); `ParallelTable` and `ParallelSum`
pass `"parallelTable"` and `"parallelSum"`, and the name table maps `"ParallelMap"` to `"parallelMap"`. Test:
`tests/unit/test_convert.py::test_parallel_heads_become_parallel_forms`.

## ProductLog (2026-12-12)

`ProductLog[z]` and `ProductLog[k, z]` map to `productLog`, now a kernel function (derivative, Arb values,
integration by w = W(u)). One entry in the `_SAME` table.
