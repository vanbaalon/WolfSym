# Physics notebook gap analysis — 26 October 2026

**Next numerical round (27 October 2026):** [body-based gap review and R1–R10 plan](physics-numerics-round2-plan.md), with 100 hash-verified notebooks, 137 reviewed code cells across 33 numerical-workflow notebooks, 13 authored API probes, and a [primary-source algorithm/package and credit ledger](physics-numerics-round2-literature.md). First priorities are ODE formulation/composition and fitting; these are planned work, not completed capabilities.

WolfSymb's most valuable next work is calculation semantics, matrix interfaces, and a numerical solver layer. The corpus does not justify rebuilding the polynomial, series, integration, tensor or polylogarithm engines: substantial implementations already exist. It does justify making those engines usable in complete physics workflows and filling several small but consequential special-function gaps.

This is an implementation audit and prioritization, not an end-to-end notebook success benchmark. No downloaded calculation was executed and no implementation was changed.

Implementation roadmap: [ten-stage physics workflow plan](physics-roadmap-10-stages.md), with scoped tickets, dependencies, acceptance calculations and explicit limits for every stage.

## Evidence and scope

- 100 original notebooks from 84 papers; all 100 SHA-256 hashes match the existing held-input extraction.
- 7,768 input/code cells; 7,554 extracted statement units, of which 4,775 were parsed, 2,631 approximate, and 148 filtered/unaccounted for by the saved extraction counters. These units are not interchangeable with cells.
- `system_heads` actually counts System-context **symbol occurrences**, including options, constants, and symbols passed as arguments. Presence is useful evidence; it is not a count of executed function calls.
- Below, `P / P+A` means notebooks containing a symbol in parsed input / notebooks including additional approximate-text sightings. The second number is lower-confidence lexical evidence, which can include strings or comments. Neither number estimates full-corpus execution coverage.
- Existing excerpts are capped at 1,500 characters, 700 parsed entries and 150 approximate entries per notebook. Counts use the saved full parsed-symbol aggregates; absence from excerpts does not imply absence from the notebook.
- Selection was a hep-th notebook search with at most two files per paper and a 5 MiB file cap. This favors particular subfields; counts are not a survey of all theoretical physics. Paper IDs/titles below come from the local archive metadata.
- The current checkout contains pre-existing modifications. Source was inspected as found; runtime probes use the installed local extension, whose hash is recorded separately. No claim is made that this binary was rebuilt from every current C++ edit.

The [machine-readable audit](notebook-gap-audit-2026-10-26.json) contains symbol counts, supporting filenames, source hashes and 21 isolated authored probes. Reproduce it with:

```sh
.venv/bin/python tools/audit_notebook_gaps.py --output docs_external/development/notebook-gap-audit-2026-10-26.json
```

The [audit script](../../tools/audit_notebook_gaps.py) reads existing extraction JSON and verifies notebook hashes. Its probes use fresh Python processes and tiny authored inputs through `convert_text` → `run_text`. They are not Mathematica differential tests. Representative original notebooks were also inspected read-only with Wolfbook: RG-flow cell 57 and Curvature cell 2.

## Ranked work packages

Ranking combines observed use, whether the gap blocks a calculation, and how much existing machinery can be reused. It is an engineering judgment, not a frequency-derived score.

| Priority | Functions / feature | Corpus evidence, P / P+A | Current state | Physics value and first useful target |
|---|---|---|---|---|
| 1 | `FullSimplify`, `Assuming`, `Refine`, `ComplexExpand`; domain conditions | FullSimplify 21/29; Assumptions 6/8; ComplexExpand 2/5 | Strong algebraic simplification, but the compatibility assumption wrapper handles only a narrow positivity case. Refine/ComplexExpand remain generic heads in probes. | Real kinematics, positive masses, integer indices, branch choices and vacuum constraints. First support real/integer/positive/negative/nonnegative facts, bounded intervals, and conditions on expressions; apply them consistently to simplification, integration and solutions. |
| 2 | `LinearSolve`, `NullSpace`, `MatrixRank`, `CoefficientArrays`, `SparseArray`, `Eigensystem` | LinearSolve 3/4; NullSpace 1/4; MatrixRank 1/5; CoefficientArrays 4/4; SparseArray 4/4; Eigensystem 1/5 | Exact `solve_linear` already works, including free variables, rank and sparse algorithms. Matrix-facing conversion is missing. Eigenvalues and MatrixExp have restricted characteristic-polynomial support; no general public eigensystem was found. | IBP/coefficient matching, flux constraints, mass matrices, spin-chain spectra. First add wrappers and exact nullspaces; then dense numerical eigenpairs and generalized eigenproblems, followed by sparse partial spectra. |
| 3 | `FindRoot`, `NDSolve`, `Interpolation` | FindRoot 2/2; NDSolve 5/7; Interpolation 2/4 | General public APIs absent. Symbolic `dsolve` and specialized hypergeometric ODE continuation already exist, but do not supply these workflows. | RG trajectories, cosmological backgrounds, shooting methods and mode matching. Start with real/complex nonlinear roots and coupled ODE initial-value problems; include dense output, tolerances, event stopping and stiffness support. Add boundary-value shooting next. |
| 4 | `NIntegrate` interface and numerical composition | NIntegrate 6/7; WorkingPrecision 8/11 | Existing one-dimensional Arb quadrature is substantial; `NIntegrate` conversion fails. The public integrator consumes a symbolic expression, not a general numeric callback. | Integrated correlators, conformal-block integrals, spectral integrals and loop checks. First expose existing quadrature with precision controls; then callbacks/interpolated functions, explicit breakpoints and nested/multidimensional domains with propagated errors. |
| 5 | `HarmonicNumber`, `HurwitzZeta`, `BarnesG`, `EllipticTheta` | 4/4, 1/2, 3/3, 2/2 respectively | No public computational implementation found; tiny probes preserve these as unevaluated generic heads. Gamma/polygamma/zeta and internal theta evaluations already provide useful building blocks. | Harmonic-number tails and epsilon expansions; shifted spectral sums; Liouville/string amplitudes and torus quantities. Implement exact special cases, numerical values, derivatives and series together. HarmonicNumber is a good first increment; Barnes G and theta deserve separate numerical/branch contracts. |
| 6 | `FunctionExpand` and special-function identities | FunctionExpand 3/4; PolyGamma 9/10; Hypergeometric2F1 9/10 | Dedicated hypergeometric simplification/shift tools exist. There is no general FunctionExpand dispatcher; the Gamma-ratio probe stays unevaluated under that head. | Simplify perturbative coefficients and verify analytic ODE solutions. Route through existing Gamma/polygamma shifts and hypergeometric transforms; add conditional reductions and parameter derivatives where concrete notebook cases require them. |
| 7 | `Reduce`, `FindInstance`, `FindMinimum`, `NMinimize` | Reduce 2/3; FindInstance 1/3; FindMinimum 3/4; NMinimize 1/3 | Polynomial equality solving is implemented; a general inequality/domain solver and constrained numerical optimizer were not found. | Physical vacuum selection, positive Hessians, allowed fluxes and extremization. Begin with real univariate polynomial inequalities and constrained local minimization. Integer feasibility and multivariate semialgebraic solving are distinct, larger tasks. |
| 8 | Broader `DSolve` / local differential-system tools | DSolve 7/8 | Already supports several first/second-order classes and recognized hypergeometric equations of higher order. It is not a general coupled ODE/PDE solver. | Picard–Fuchs periods and master-integral differential equations. Prioritize coupled linear systems, Frobenius bases with resonances/logarithms, recurrences and connection data. Extend existing holonomic machinery rather than duplicate it. |

An additional cross-cutting **correctness task should precede all eight**: preserve replacement rules and calculation options during conversion. `ReplaceRepeated` occurs in 17 parsed notebooks and `RuleDelayed` in 34. Losing these semantics can alter a calculation even when every mathematical head exists.

## Concrete evidence behind the priorities

### 1. Assumptions are narrower than the interface suggests

`FullSimplify` maps to `simplify` in [convert.py](../../python/wolfsymb/convert.py). The search in [api.py](../../python/wolfsymb/api.py) already has exact algebraic moves, trigonometric simplification and assumption-guarded rewrites. The gap is not the absence of simplification.

The script `_sp_assuming` in [script.py](../../python/wolfsymb/script.py) evaluates its body first, then handles selected positivity assumptions only when the body is a direct `simplify` call. Other conditions do not affect the result. Observed probe:

```text
FullSimplify[Sqrt[x^2], x < 0]  -> sqrt(x^2)   (target: -x)
Simplify[Sqrt[x^2], x > 0]      -> x           (existing positive control)
```

The source also groups `x >= 0` with strict positivity. That deserves boundary-specific verification before broadening the assumption API. The original-domain exclusions lost through cancellation need preservation too; [domain.py](../../python/wolfsymb/domain.py) explicitly describes this limitation. `simplify(report=True)` records some transformation conditions, so build on that rather than starting from nothing.

### 2. Reuse linear algebra, then extend spectra

[solve_linear](../reference/solve_linear.md) already returns pivot solutions, free variables, rank and consistency, with modular/Dixon/interpolation/elimination paths. `LinearSolve[{{2,1},{1,2}},{1,0}]`, however, fails at the converted script interface. `NullSpace` and `CoefficientArrays` fail similarly. These are high-value interface additions around existing mathematics.

The [eigenvalues contract](../reference/eigenvalues.md) only covers characteristic polynomials whose irreducible factors have degree at most two. `MatrixExp` uses the same machinery. A simple 2×2 eigenvalue control succeeds; a 3×3 matrix with characteristic polynomial x³−2 currently fails with a TypeError in this environment, before producing the intended unsupported-degree diagnostic. A numerical eigensolver would remove the mathematical restriction; the diagnostic failure is a separate bug.

Examples: `2412.02741/HigherMagnonChecks.nb` uses Eigensystem; `2503.16599/dS1_9vfinal.nb` selects an eigenspace of an involution (approximate excerpt); `2501.17231/rotating_qBTZ_QNMs_Public.nb` combines linear solves, interpolation and Hessian eigenvalues. Generalized eigenproblems are a recommended extension, not a claim that every one of these notebooks calls that form. Mathematica explicitly supports them in [Eigensystem](https://reference.wolfram.com/language/ref/Eigensystem.html).

### 3. A numerical solution must remain usable downstream

The original `2507.18304/RG-flow-Integration_v2.nb`, cell 57, defines a solver for 20 Yukawa/mixing functions. It invokes NDSolve with `WorkingPrecision`, an event that stops near a Landau pole, and `StiffnessSwitching`. A basic fixed-step integrator would not cover that usage.

The first target should return an interpolated solution with a documented domain and derivative evaluation, so users can substitute it into observables, integrate it, and perform root finding. Validate with residuals, tolerance/precision refinement and boundary matching. General ODE numerical solutions must distinguish error estimates from certificates. Mathematica's [NDSolve](https://reference.wolfram.com/language/ref/NDSolve.html) provides initial/boundary-value workflows; matching all its PDE functionality is not needed for the first useful release.

`FindRoot` is absent despite existing polynomial `solve`. [nsolve](../reference/nsolve.md) merely evaluates exact solve results at 20 digits, so it does not fill the transcendental/local-root gap.

### 4. Numerical integration is partly an interface gap, partly a composition gap

The original `2211.03203/Curvature.nb`, cell 2, evaluates an infinite-range integral with explicit WorkingPrecision, MaxRecursion and GaussKronrodRule. This is directly relevant to integrability, not a generic numerical example.

The string-cosmology notebook `2304.13043/2Dcosmo_torus1pt_arxiv.nb` uses NumericQ-guarded functions, numerical block evaluations and shifted complex arguments inside NIntegrate (approximate extraction). That workflow needs callable numerical integrands and nested precision management, not just a new spelling for `integrate`.

Existing [integrate_numeric](../reference/integration.integrate_numeric.md) already handles one-dimensional endpoint singularities, kinks, infinite intervals and certified Arb integration where applicable; some fallback estimates are explicitly uncertified. Preserve those strengths. The multidimensional and oscillatory methods in Mathematica's [NIntegrate](https://reference.wolfram.com/language/ref/NIntegrate.html) are later scope targets, not evidence that the current WolfSymb quadrature is missing entirely.

### 5. Small function additions should follow actual uses

- `2607.12151/Computing_PN_Tails.nb` uses HarmonicNumber with polygamma in logarithmic late-time-tail transforms. `2503.02079/Ladders_Rainbows_in_MS.nb` also uses HarmonicNumber. Start with integer/generalized harmonic sums and analytic continuation through polygamma/Hurwitz zeta where valid.
- `2402.13835/Solver*.nb` uses HurwitzZeta at shifted complex arguments in weak-coupling formulas. Plain Riemann zeta is not equivalent.
- The three BarnesG notebooks are `2201.05621`, `2302.06625`, `2304.13043`; two of these also use EllipticTheta. These are a coherent Liouville/string-cosmology target set.
- WhittakerW appears in `2109.07481/Ax-solutions.nb`; its reduction to the existing confluent hypergeometric U machinery is a plausible small follow-up. HeunG appears only in approximate excerpts of that notebook and needs a much larger capability decision.
- ChebyshevT occurs in one parsed notebook, GegenbauerC in one approximate excerpt. Add polynomial/terminating-hypergeometric wrappers when needed; this evidence does not justify putting a complete orthogonal-function library before the above work.
- LatticeReduce appears in three notebooks from two papers. Integer-relation search already uses FLINT LLL in [relations.py](../../python/wolfsymb/relations.py); a general lattice-basis API is a separate useful wrapper, not a missing LLL engine.

### 6. Conversion must not silently change a problem

Authored probes reproduce the following:

| Input | Observed result | Required distinction |
|---|---|---|
| `x //. {x->y,y->z}` | `y` | Fixed-point replacement should reach `z`; translator currently emits one ReplaceAll. |
| `NSolve[x^2==2,x,WorkingPrecision->50]` | 20-digit values | The precision option is discarded; preserve it or report unsupported behavior. |
| `Integrate[1/x,{x,-1,1},PrincipalValue->True]` | Converted to an integral with no principal-value flag; not executed | Ordinary improper and principal-value integrals are different questions. |
| `HarmonicNumber[5]` | Unevaluated `HarmonicNumber(5)` | Accepting an unknown scalar head does not implement its mathematics. |
| `FunctionExpand[Gamma[z+1]/Gamma[z]]` | Unevaluated FunctionExpand wrapper | A recognized spelling must dispatch to a computation or clearly report unsupported scope. |

The converter also maps RuleDelayed to Rule, treats Hold/Unevaluated as identity wrappers and skips package imports. These deserve explicit compatibility contracts and focused regression cases; source mappings alone do not establish which notebooks fail. Do not attempt blanket Wolfram Language emulation as one task.

### 7. Equation solving and admissible physical solutions are distinct

`2403.07065/MSSS_classicality_check_-_sol_14.nb` uses constrained FindMinimum with AccuracyGoal and PrecisionGoal, and an approximate NMinimize global-search setup. `2503.16599/dS1_9vfinal.nb` contains an integer FindInstance request for a tadpole constraint (approximate excerpt). These cannot be replaced by ordinary polynomial equalities alone.

Mathematica's [Reduce](https://reference.wolfram.com/language/ref/Reduce.html) solves logical combinations of equations/inequalities over explicit domains. WolfSymb's existing parametric polynomial solutions are useful foundations, but a result for generic parameters is not automatically a complete physical-domain classification.

## Features not ranked as immediate new engines

- **Series, integration, sums, residues, hypergeometric functions, HPL/MPL/MZV, tensors and noncommutative algebra:** already substantial. Treat narrower failures as capability extensions and measure them on extracted tasks before calling whole areas absent. In parsed input, Series appears in 31 notebooks, Sum in 42, Integrate in 15 and D in 33.
- **General Fourier/Laplace/distribution machinery:** useful in physics, but no parsed-symbol or retained approximate-text sightings for the checked transform names or DiracDelta. That is limited negative evidence, not proof of absence from the full notebooks. Tail-transform rules in Computing_PN_Tails motivate targeted transform work; a broad transform engine ranks below observed blockers.
- **Package ecosystems:** FeynCalc, FIRE/LiteRed, xAct/FieldsX and HPL/PolyLogTools occur in imports or package workflows. Their functions are not Mathematica built-ins. Existing WolfSymb tensor/polylog/linear algebra components do not imply package-level compatibility. Prioritize a few end-to-end tasks: a Ward-identity/tensor reduction, a small IBP system, and a curvature calculation. Treat missing ancillary data and package definitions as dependencies, not missing core functions.
- **Graphics/frontend options:** excluded from the calculation ranking. Their frequency is not evidence that they block the underlying mathematics.

## Suggested implementation order and acceptance tasks

1. **Semantics and interfaces:** fix repeated replacement and option handling; extend assumptions; expose LinearSolve, coefficient arrays, nullspaces and rank. Acceptance: fixed-point rewrite, negative-real square root, principal-value distinction, and exact underdetermined coefficient system.
2. **Targeted special functions:** HarmonicNumber and HurwitzZeta first, then BarnesG/theta and a FunctionExpand dispatcher. Acceptance: a tail-transform coefficient, a shifted-zeta coefficient and a torus-block ingredient, with exact identities and high-precision cross-checks.
3. **Numerical workflow layer:** FindRoot, interpolation/dense output, ODE integration, numerical eigenpairs and NIntegrate composition. Acceptance: a reduced RG-flow system with event stopping, a shooting eigenvalue and a curvature integral with precision refinement.
4. **Broader symbolic constraints and differential systems:** real inequalities, constrained optimization, coupled Frobenius systems and selected package workflows. Acceptance: a vacuum admissibility region and a resonant Picard–Fuchs basis checked by substitution and independent numerical continuation.

If choosing just one larger feature, choose **coupled numerical ODE solving with usable interpolated solutions**. If choosing the quickest gains for symbolic theoretical physics, choose **assumptions/conversion correctness, matrix wrappers, and harmonic/shifted-zeta functions**.
