# Physics Stage 4: special functions and controlled identities

Implemented on 2026-10-27, following Stage 3 (`e80dec4`) and the core engines in `01cff78`.
This is the bounded scalar-function milestone in the [roadmap](physics-roadmap-10-stages.md).
It does not claim complete execution of the downloaded notebooks.

## Operations and conventions

All native heads round-trip through text, Mathematica and CBOR. Python, camelCase script names,
Mathematica conversion, W-functions, catalogue and runnable reference pages are included.

| Function | Exact reduction | Differentiation | Series | Certified numerics |
|---|---|---|---|---|
| `harmonic_number(n,r=None)` | Integer n>=0, n<=100000 and integer abs(r)<=32 in the public constructor; native L0 n<=64. Negative orders -32..-1 use Bernoulli polynomials. | n derivative via polygamma / Hurwitz zeta; general order derivatives remain formal. | Taylor in n; finite sums for order expansion at integer n<=1000; analytic order expansion at r=1 using Stieltjes constants. | Digamma at r=1; deflated zeta difference elsewhere, stable near r=1. |
| `hurwitz_zeta(s,a)` | Polynomial for integer -32<=s<=0. FunctionExpand: positive integer shift <=128; integer order 2..32 to polygamma; even-order constants from Bernoulli values. | d/da=-s*zeta(s+1,a); d/ds formal. | Taylor in regular a; Laurent at s=1. Singular-shift series rejected. | `acb_hurwitz_zeta`; principal branch in a. |
| `barnes_g(z)` | Nonpositive integer zeros; positive integer products through 32. | G times digamma formula; use series at removable singularities of that representation. | Regular Taylor; recurrence at centers 0,-1,...,-32. | `acb_barnes_g`, entire function. `log(G)` is a separate principal logarithm. |
| `elliptic_theta(j,z,q)` / `(j,q)` | j=1..4; zero nome; theta1(0,q)=0. | z jets through order 64; first q derivative via heat equation. Higher q derivatives may remain formal. At q=0 use series for removable factors. | Fourier/Puiseux in q at zero; Taylor in z. Simultaneous z/q expansions rejected. | `acb_modular_theta_jet`, abs(q)<1. |
| `stieltjes_gamma(n,a=None)` | gamma0=EulerGamma; gamma0(a)=-psi(a). | General derivatives formal. | Supplies Laurent coefficients; general parameter expansions unsupported. | `acb_dirichlet_stieltjes`, nonnegative integer n. |
| `whittaker_w(k,m,z)` | Explicit exp(-z/2) z^(m+1/2) U(m-k+1/2,1+2m,z). | Inherits U support. | Inherits U support and limitations. | Existing certified U engine, principal powers. |
| Chebyshev T/U and Gegenbauer C | Explicit polynomial recurrence, integer degree 0..256. Two-argument Gegenbauer is 2*T_n(x)/n, n>=1. | Ordinary polynomial calculus. | Ordinary polynomial calculus. | Ordinary expression evaluation. |

The theta adapter is essential: Mathematica's classical z is passed as z/pi to Arb, with
`tau=Log(q)/(i*pi)`. Theta 1 and 2 use the principal fourth root of q. Tests cover negative nomes,
both sides of their cut, q=0.999, the pi period, the pi*tau quasi-period, the heat equation and
z derivatives. No continuation outside abs(q)<1 is claimed. See the [FLINT adapter documentation](https://flintlib.org/doc/acb_modular.html).

`function_expand` coordinates the existing hypergeometric engine, Gamma/polygamma shift reduction
and C4 special-values registry. New Hurwitz values register with that registry; Bernoulli calculations
reuse the native Hurwitz polynomial reduction. Derivative heads are not rewritten as function values.
`report=True` separates typed `required_conditions` from C3's explanatory `identity_conditions` and
retains `source_domain`, including cuts. A default expression result retains the source domain implicitly;
use the report when carrying conditions into another calculation. No unrestricted identity search is implied.

The Hurwitz shift, polynomial values and Laurent convention follow [DLMF 25.11](https://dlmf.nist.gov/25.11).
Barnes recurrence and normalization follow [DLMF 5.17](https://dlmf.nist.gov/5.17).

## Physics ingredients recovered from the downloaded notebooks

Full selected source cells, archive hashes and extraction warnings are frozen in
[physics_stage4_sources.json](../../tests/benchmarks/physics_stage4_sources.json). Wolfbook read these
files without evaluating them. The tests reimplement selected formulas with explicit parameters;
they do not load the original notebooks or their packages.

| Notebook / saved cell | Convention and reproduced calculation | Independent validation |
|---|---|---|
| `2607.12151/Computing_PN_Tails.nb`, cell 18 | For exp(-t*sigma)*sigma^n*log(sigma), coefficient n!*t^(-n-1)*(H_n-EulerGamma-log(t)). Test n=5,t=2, also the log-squared rule including psi1(n+1). | Mathematica symbolic integral; independent mpmath quadrature at 80 digits. |
| `2402.13835/Solver.nb`, cell 44 | gammaExpl[4] with shifts 1±iM and prefactor -48, preserving the sign of the difference. Its M^2 coefficient is -960*zeta(5); numeric value at M=1/3. | Mathematica SeriesCoefficient and 50/80-digit direct values. |
| `2304.13043/2Dcosmo_torus1pt_arxiv.nb`, cell 5 | myGamma1(z)=(2*pi)^(z/2)/(G(z)*sqrt(2*pi)); myUpsilon1(z)=1/(myGamma1(z)*myGamma1(2-z))=G(z)G(2-z). Test z=2/3+i/5. | Mathematica and independent mpmath Barnes products. |

The last equality cancels only powers of the positive constant 2*pi. It does not apply a generic
complex log-product identity. No torus integral, conformal-block recursion, complete tail calculation
or complete weak-coupling solver is claimed.

## Accuracy and performance evidence

The reproducible corpus is [physics_stage4.py](../../tests/benchmarks/physics_stage4.py), its
[Mathematica source](../../tests/benchmarks/physics_stage4.wl), and the visible
[Wolfbook notebook](../../tests/benchmarks/physics_stage4.wb). Exact identities include H5=137/60,
zeta(2,3)=pi^2/6-5/4 and G(5)=12. Native and Python tests additionally cover finite sums, recurrence,
branches, zeros, series, contexts, bridge options and conditional rewrites.

Timings measure the public numeric operations, including WolfSymb's certified ball construction.
Input construction, printing and JSON serialization are excluded. WolfSymb has no expression-result
cache here: seven batches of ten calls are timed. A bounded per-thread cache retains ordinary Stieltjes
constants (indices <=32, requested precision <=4096 bits); it is warm in these timings. Mathematica
cache clearing can also discard internal constants, so both fresh and cached timings must be read together. Mathematica's median of seven fresh `N` calls is
recorded with `ClearSystemCache[]` **outside** each timed region; seven batches of ten cached calls
are recorded separately. Cached calls are a different workload and are substantially faster in
Mathematica. These measurements do not establish a universal speed advantage.

Two direct Mathematica 15.0.1 evaluations in this session lost accuracy near singular limits:
H(2/3,1+10^-40) differs by about 2.96e-10; the finite part of zeta(1+10^-20,2/3) differs by about
3.87e-10. Raising `$MaxExtraPrecision` and supplying 150-digit arguments did not resolve the observed
discrepancy. Both direct results remain in the frozen JSON. References for these two cases use
Mathematica's Stieltjes Laurent coefficients (through order 5 / 8), cross-checked against independent
150-digit mpmath evaluation. All other cases use direct Mathematica `N` with 60 guard digits.
This is an observed behavior in the recorded version/session, not a claim about every Mathematica version.

Arb agrees with the independent Laurent references. Direct Mathematica timings for these four
case/precision pairs are retained but excluded from accuracy-qualified speedup statistics.
GPU acceleration is not used: these are scalar arbitrary-precision complex functions evaluated
by FLINT/Arb, not large machine-precision arrays.

Measured on the local Apple Silicon host, Mathematica 15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026):

- **76/76** numerical accuracy checks pass at 50/80 digits against the validated references.
- **72/72** accuracy-qualified fresh evaluations are faster; median **12.84x**, range **1.67–2840.88x**.
- Cached Mathematica N takes a median **0.027** of WolfSymb's evaluation time. Full expression-result caching is a separate future optimization.

| Family | Accurate case/precision pairs | Median fresh-computation speedup |
|---|---:|---:|
| harmonic | 6 | 28.87x |
| hurwitz | 4 | 31.05x |
| stieltjes | 4 | 1179.89x |
| barnes | 8 | 50.33x |
| theta | 40 | 2.71x |
| whittaker | 2 | 40.80x |
| tail | 4 | 19.84x |
| weak | 2 | 20.32x |
| liouville | 2 | 88.73x |

Integer-shift Stieltjes evaluation was the slower new case: gamma_1(3) at 80 digits initially took
about 162 microseconds versus Mathematica's 43. The exact shift recurrence reduced it to about
55 microseconds; reusing the bounded ordinary-constant balls reduces warm evaluations to about
2.4 microseconds. Complex shifts still use the general Arb routine. This is constant reuse, not
memoization of arbitrary expressions or user arguments.

Results: [validated values and both timings](../../tests/benchmarks/physics_stage4_results.json),
[raw Mathematica references](../../tests/benchmarks/physics_stage4_mathematica.json).

Validation of the isolated commit: 1,240 Python tests; 135 C++ assertions in 23 cases; 10 generated
reference pages with executed examples; 76 frozen-reference checks. The commit contains only
Stage 4 changes and builds against committed core engines, independently of remaining shared-tree work.

Reproduce the accuracy gate without rewriting frozen timings:
`uv run --no-sync python tests/benchmarks/physics_stage4.py --verify`.
