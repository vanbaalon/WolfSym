# Physics Stage 8 — numerical observables

Implemented 2026-10-27. Public [quadrature guide](../reference/guide-numeric-quadrature.md),
[NIntegrate adapter](../reference/nintegrate.md), [credits](numerical-methods-credits.md).

## Delivered scope

`nintegrate` composes scalar expressions, NumericFunction callbacks, vectors,
complex contours, interpolation and ODE dense output. One to three iterators are
outermost first; inner endpoints may depend on preceding coordinates. Ordinary
rational poles are distinguished from explicitly requested Cauchy principal
values. The PV subset subtracts simple interior rational poles and adds analytic
log-distance residue corrections. Endpoint singularities, infinite intervals,
orientation and an explicit sine/cosine amplitude class are covered.

Exact scalar expressions reuse the native Arb integrator. Exact iterated
polynomial moments reduce symbolically before one enclosing evaluation. Machine
point callbacks use QUADPACK; multiprecision uses mpmath tanh–sinh/Gauss–Legendre.
Rectangular 2D/3D machine cubature uses SciPy Genz–Malik and a NumPy batch evaluator
for supported elementary expression DAGs. Values are cached only within a call,
with coordinates and working precision in the key. No solved answer cache or GPU
backend is used.

`QuadratureResult` separates quadrature, propagated inner, source, interpolation
and truncation errors. `converged` describes quadrature, whereas `accuracy_met`
also requires every error contribution known and their sum within tolerance.
Point sampling is not certification. Native segment centers/radii are summed
exactly before final conversion, so cancellation between large segments does not
silently lose the enclosure. Generic callback and ODE source errors remain unknown;
interpolant uniform error estimates are multiplied by interval length. Model
truncation must be declared unknown if no bound exists.

The strict converted/script subset supports NumericQ guards, local iterator
binding, WorkingPrecision, AccuracyGoal, PrecisionGoal, MaxRecursion, Method and
PrincipalValue. MaxRecursion maps to a global interval budget, not Wolfram's depth
semantics. Unsupported methods and precision promotion fail explicitly. Native
Arb does not expose work counters/limits; nondefault controls with explicit Arb or
PV are rejected. Sampled routes expose evaluation limits and cooperative cancellation.
MP subdivision counts describe explicit segments, not hidden rule nodes; infinite
MP oscillation reports no subdivision count and rejects custom degree/panel controls.

## Matched performance

[Authored notebook](../../tests/benchmarks/physics_stage8.wb),
[Python driver](../../tests/benchmarks/physics_stage8.py),
[Wolfram driver](../../tests/benchmarks/physics_stage8.wl),
[raw results](../../tests/benchmarks/physics_stage8_results.json).
Use the same installed native extension plus NumPy, SciPy (cubature available)
and mpmath. This run used Python 3.14 and SciPy 1.18.1 on macOS ARM64; Mathematica's
full version is frozen beside each baseline. Prepared expressions/callbacks;
median of three warm public calls. Both systems use 10-digit goals at machine
precision, 35 at 50 working digits, and 8 for the reduced cosmology integral.
Accuracy was independently checked against analytic truths where available and
all 17 frozen Mathematica values. Speedup is Mathematica time / WolfSymb time.

| Case | Working digits | WolfSymb ms | Mathematica ms | Speedup |
|---|---:|---:|---:|---:|
| smooth | 15 | 0.204 | 1.095 | 5.36× |
| endpoint | 15 | 0.444 | 0.808 | 1.82× |
| infinite | 15 | 0.760 | 0.985 | 1.30× |
| pv | 15 | 0.635 | 2.690 | 4.24× |
| contour | 15 | 0.090 | 0.604 | 6.74× |
| callback | 15 | 0.098 | 0.616 | 6.27× |
| nested | 15 | 0.050 | 0.663 | 13.22× |
| smooth | 50 | 0.490 | 1.668 | 3.40× |
| endpoint | 50 | 0.609 | 5.838 | 9.58× |
| infinite | 50 | 3.676 | 4.630 | 1.26× |
| pv | 50 | 0.941 | 6.904 | 7.33× |
| contour | 50 | 0.279 | 1.349 | 4.84× |
| callback | 50 | 4.750 | 1.390 | 0.29× |
| nested | 50 | 0.228 | 0.674 | 2.96× |
| cube | 15 | 161.783 | 185.682 | 1.15× |
| oscillatory | 15 | 0.294 | 2.954 | 10.03× |
| cosmology | 15 | 17.877 | 34.785 | 1.95× |

These 16 wins and one loss are workload-specific, not a universal speed claim.
The 50-digit callback remains about 3.4× slower. Exact polynomial moments cut the
nested 50-digit example from about 446 ms to 0.228 ms. NumPy batches cut the
3D symbolic example from about 328 ms to 162 ms; its lead over Mathematica is
only 15%, sensitive to timing variation. The cosmology callback uses Carlson
elliptic integrals at machine precision and mpmath at higher precision.

## Curvature: reduced and selected full observable

Source: Cavaglià, Gromov, Julius and Preti, arXiv:2211.03203, `Curvature.nb`.
Read-only snapshot SHA-256:
`c5301860b84d930e5c4804a222b0b7a7a2a5bcc4a710080b15cac5a68a3a8812`.
[Source manifest](../../tests/benchmarks/physics_stage8_sources.json) and
[saved output evidence](../../tests/benchmarks/physics_stage8_source_evidence.json).
No downloaded code was evaluated.

The [authored reconstruction](../../tests/benchmarks/physics_stage8_curvature.py)
forms Laurent coefficients, applies the source's simultaneous-degree cutoff
before differentiation, folds G indices and evaluates the finite Bessel-product
integral. The Zhukovsky Jacobian is x²/[g(x²−1)]. Only the third numerator term
is divided by pi; an initial transcription grouped this incorrectly and was
corrected after inspecting the original box grouping. This was our transcription
error, not a defect in the notebook.

At g=2, an independent authored Wolfram Laurent expansion checks all 31 nonzero
cutoff-16 coefficients to better than 10^-55. A fresh cutoff-16 Mathematica integral gives −0.00475219231593645139328568018, agreeing to 5.1e-23 with the Python result at matched 20-digit goals; its single unwarmed 0.619 s timing is recorded separately from the warm table. The source's saved cutoff-100 point is
0.159853271624875042473890199288… . Our cutoff-100 value is
0.159853271624875042473890146180… . The difference is about 5.3e-26, well below
its stated useful precision. The historical source timing (52.25 s) is not a
fresh comparable benchmark.

| Laurent cutoff | Working digits | Tail endpoint | Observable |
|---:|---:|---:|---|
| 16 | 30 | 64 | −0.00475219231593645139333573897 |
| 32 | 30 | 64 | 0.16380958087254284869544841576 |
| 64 | 30 | 96 | 0.15985328036743466153190394412 |
| 100 | 30 | 96 | 0.15985327162487504247389014618 |
| 100 | 50 | 160 | 0.1598532716248750424738901461802844887539301887908 |
| 120 | 50 | 160 | 0.1598532716248750419857131840653044944627560085573 |

[Refinement data](../../tests/benchmarks/physics_stage8_curvature_results.json)
retain preparation time, quadrature estimate, evaluation count and the finite-sum
tail bound. For integer-order Bessel functions at real arguments, |J_n|≤1 gives
`sum(abs(coeff))*exp(-T)/(T*(1-exp(-T)))`; at cutoff 100/T=160 this is 2.6e-66.
This bounds only the integration tail of the finite coefficient sum. The shift
of 4.9e-19 between cutoffs 100 and 120 is truncation sensitivity, not a proved
bound on the infinite-cutoff observable. No 50-digit physical accuracy is claimed.
Coefficients are prepared with at least 70 digits; callbacks refuse requests
beyond their stored coefficient precision. Two Bessel seeds and integer recurrence
avoid evaluating every order independently at each multiprecision point.

Fresh full-point Mathematica attempts at 30 digits initially exceeded a 20-second
per-call bound, with both direct Bessel orders and the matching two-seed recurrence.
A final single-call attempt with a 60-second bound also timed out. Those incomplete attempts are not timing comparisons or reference values.

## Reduced cosmology conformal-block integral

Source: Victor A. Rodriguez, arXiv:2302.06625,
`2Dstringcosmo_code_arxiv.nb`, SHA-256
`b7c74c171159b64bfe8d46887e7ca907e1ced3541c65b3a3fb150a530a3e09a9`.
Selected block and region-one source cells were read without execution. The
reduction sets Q=2, Qhat=0, P=p=1/2 and matched external Liouville weights, and
uses H=1 (the leading elliptic block). It is explicitly not the full wavefunction.
With q(z)=exp(−pi K(1−z)/K(z)), the density is
`32*abs(q)/abs(z*(1-z))**2 * (pi/(2*abs(K(z))))**4`.
Integrate x from 1/10 to 1/2 and y from 0 to sqrt(2x−x²), including the source's
factor two. The independent unit-square map uses x=1/10+2u/5,
y=v sqrt(2x−x²), with its Jacobian.

Both parameterizations at 30 digits give
`1.94078010995056238479747277111`; direct 50-digit refinement gives
`1.9407801099505623847974727711066362093124717672876`.
The matched machine Mathematica result differs by about 5e-12 from the refined
value. [Refinement data](../../tests/benchmarks/physics_stage8_cosmology_results.json)
record inner and outer estimates. H=1 model error remains unknown; raising
working precision does not remove it.

## Validation and remaining limits

The focused suite covers endpoint/infinite/reversed intervals, PV versus
ordinary divergence, contour/polygon orientation, nested polynomial/point
integration, complex/vector callbacks, ODE/interpolation error separation,
oscillation, precision rejection, numeric guards, global-variable shadowing,
work budgets, cancellation and cancellation between large symbolic segments.
All new reference examples execute during generation. W-functions, VS Code
names/grammar, runtime help and compatibility audit row 10 are regenerated.

The broad selected run passes 271 tests, with one unrelated existing Friedmann
example native crash reproduced on the unchanged Stage 7 tree. The staged gate
excludes that known crash and the old all-stage audit expectation test. Six old
audit expectations (12–16 and 19) remain stale; the new NIntegrate row passes.
Help tests pass 9/10; the remaining pre-existing failure is the missing
stieltjes_gamma record. No native kernel changes are made in Stage 8.

```sh
python -m pytest -q tests/unit/test_numerics_quadrature.py
python tests/benchmarks/physics_stage8.py --verify-only
python tests/benchmarks/physics_stage8_refinement.py
```

General multidimensional Monte Carlo, distribution integrals, arbitrary PV pole
structures, high-precision cubature and certified callback/nested integration
remain outside this stage. Unknown nonrational singularities can escape point
sampling; convergence estimates are evidence rather than proofs.
