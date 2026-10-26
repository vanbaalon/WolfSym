# Physics-roadmap compatibility fixtures

`baseline.json` identifies the installed extension and Python sources before the
Stage 1 implementation. Its 21 probes reproduce the earlier notebook-gap audit.
`cases.json` classifies all 21 and adds six acceptance tasks. The three successful
audit tasks use the positive-root identity, a finite replacement chain, and the
eigenvalues 3 and 1 of the symmetric two-by-two matrix. New expectations check
replacement budgets, immediate/delayed evaluation, the known decimal expansion of
pi, and a basis-label transformation.

The baseline and saved Stage 1 run are historical. The current `cases.json`
promotes three probes after Stage 2: negative-root FullSimplify, Refine and
ComplexExpand. `cases-stage2.json` adds 13 scoped-assumption and branch tasks;
`physics_stage2_source.json` documents the authored two-particle-threshold analogue
and its independent rational-point oracle. Select that manifest with `--manifest`.

Stage 3 promotes LinearSolve, NullSpace and CoefficientArrays in `cases.json`.
The cubic Eigenvalues case now expects its documented `E_UNSUPPORTED_DOMAIN`
degree limit rather than the old internal Python failure. `cases-stage3.json`
adds 17 matrix/sparse/lattice and boundary tasks. Its physics fixtures are authored
IBP-style coefficient relations and an exact exchange-symmetry sector; neither
claims original notebook replay. `physics_stage3_source.json` records independent
Cramer-formula/rational-point and symmetry oracles. Native unit tests additionally
check lattice transformations exactly and Python tests verify LLL inequalities.

The reduced physics task substitutes the explicit seven-index pattern separately
into each of two integral labels; linearity gives the expected two-term result.
The runner checks that expression and a zero residual. This validates the label
transformation, not an integration-by-parts identity or integral value.

`physics_source.json` contains the complete relevant input cells recovered from
the original A2Zdbox notebook using Wolfbook, its SHA-256, dependencies, and the
flattening adaptation required by the current expression representation. Original
archive notebooks and external package initialization are never executed by the
runner. The selected reduced task needs no FIRE/LiteRed installation or data files.

Run `.venv/bin/python tools/run_compatibility_fixtures.py --output report.json`
from the repository root. Exit 0 means the expected outcomes were observed; inspect
the separate validation counts before making computational coverage claims.
