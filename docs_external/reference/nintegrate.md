# nintegrate

> `nintegrate(function, *ranges, digits=15, method="auto", atol=None, rtol=None, max_evaluations=100000, max_subdivisions=1000, max_degree=8, principal_value=False, poles=(), oscillation=None, inner_atol=None, source_error=None, interpolation_error=None, truncation_error=0)`  
> Integrate an expression, NumericFunction, interpolant or ODE solution and return QuadratureResult.

*Module:* `wolfsymb`

## Details

- One to three iterators (symbol,start,breakpoint,...,end), outermost first. Inner endpoints may depend only on preceding variables. Finite/infinite real intervals, reverse orientation, piecewise straight complex paths and Contour parameterizations are supported. Supply exact endpoints at high precision; machine input cannot be padded into more digits.
- auto uses existing integrate_numeric for scalar 1D expressions with default work controls. For iterated polynomials it first attempts exact moment reduction. Other machine integrals use Gauss–Kronrod (SciPy QUADPACK); arbitrary precision uses mpmath tanh–sinh. Explicit methods: arb, gauss-kronrod, tanh-sinh, gauss-legendre, cubature, oscillatory. cubature is machine-only 2D/3D with constant rectangular real bounds (possibly infinite). Its supported elementary symbolic DAG is evaluated in NumPy batches. Unsupported methods are rejected.
- Callbacks must be NumericFunction with explicit dimension, scalar/vector shape and precision contract. Arbitrary callbacks use ctx at the internally elevated precision. Complex/vector outputs share sampled points locally. No answer is cached between calls. Declared function domains are enforced by sampled auto evaluation; explicit Arb/PV with point-domain contracts is rejected. nonfinite evaluations fail.
- principal_value=True supports scalar rational expressions with simple interior poles on a finite real interval. Poles are subtracted analytically and logarithmic residue corrections added. Optional poles must match all found poles. Higher-order poles are rejected. Known rational interior poles in ordinary integrals are rejected; this is not a general singularity detector. Endpoint singularities reuse the established symbolic integrator or callback rules.
- oscillation=("sin" or "cos",omega) means the supplied function is the amplitude, multiplied by that weight. Requires one real interval without breakpoints and nonzero real omega. Machine precision uses QUADPACK weighted rules; finite multiprecision splits at half-periods; infinite multiprecision uses mpmath quadosc with precision refinement. Tail extrapolation is an estimate, not a rigorous bound.
- Defaults atol=rtol=10^(-max(3,digits-5)); digits is 2..200. Convergence compares estimated quadrature plus propagated inner error with atol+rtol*max(abs(value)). Inner absolute tolerance defaults to atol/10, or rtol/10 if atol is zero. Inner error estimates are integrated as an extra outer channel. Source/interpolation/truncation errors do not disappear when quadrature converges. Explicit error overrides are absolute contributions to the final integral, not pointwise densities. Set truncation_error=None when a model/series truncation has no bound.
- Interpolant uniform error metadata are multiplied by interval length; known knots and accepted ODE step endpoints split integration. ODE source and dense interpolation errors remain unknown. Generic callback source error is unknown unless supplied explicitly. Only enclosed scalar symbolic evaluation with no external uncertainty can be certified.
- Evaluation budgets count point calls (batch cubature counts all batch points); cancellation is cooperative. Native Arb exposes neither node counts nor work controls: nondefault controls with explicit arb or PV are rejected, while auto switches to point quadrature. mpmath subinterval counts cover explicit segments, not internal rule nodes; max_degree controls refinement. Budget exhaustion returns converged=False with reason/failed_regions. No general high-dimensional Monte Carlo or distribution integration is provided.
- Script nintegrate / converted NIntegrate returns the value and raises on nonconvergence. Supported options: WorkingPrecision, AccuracyGoal, PrecisionGoal, MaxRecursion, Method, PrincipalValue. Infinity goals select zero absolute/relative tolerance; both cannot be zero. MaxRecursion 0..20 maps to a global 2^n interval budget, not Mathematica recursion-depth semantics. Method aliases: GaussKronrodRule, DoubleExponential, GaussLegendreRule, GlobalAdaptive, GenzMalik. NumericQ-guarded scalar script functions are evaluated only at numeric nodes; iterator variables shadow global values. Inspect the Python result for detailed error evidence.

## Examples

### Basic examples

```python
r=nintegrate(1/sqrt(x),(x,0,1),digits=30); r.converged,r.certified,r.value
```
```text
= (True, True, NumericValue(real='2.0', imag='0.0', digits=30, error='4.0e-29', certified=True, source='quadrature; separate error evidence'))
```

```python
r=nintegrate(x+y,(x,0,1),(y,0,x)); r.value,r.method
```
```text
= (NumericValue(real='0.5', imag='0', digits=15, error='1.5e-14', certified=True, source='quadrature; separate error evidence'), 'exact polynomial moments')
```

```python
r=nintegrate((1+x)/x,(x,-1,2),principal_value=True,poles=[0]); r.converged
```
```text
= True
```

```python
f=NumericFunction(lambda a,ctx:[a*a,ctx.j*a],shape=(2,),precision="arbitrary"); r=nintegrate(f,(x,0,1),digits=30,method="gauss-legendre",atol=Fraction(1,10**20),rtol=Fraction(1,10**20),max_evaluations=10000,max_subdivisions=1000,max_degree=7,inner_atol=Fraction(1,10**21),source_error=0,interpolation_error=0,truncation_error=0); r.converged,r.value.shape
```
```text
= (True, (2,))
```

```python
r=nintegrate(NumericFunction(exp(-x),[x]),(x,0,oo),oscillation=("cos",100)); r.converged
```
```text
= True
```

```ws
nintegrate(x^2,{x,0,1},WorkingPrecision->30)
```
```text
0.333333333333333333333333333333
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `15` | correct significant digits of numerical results |
| `method` |  | `'auto'` |  |
| `atol` |  | `None` |  |
| `rtol` |  | `None` |  |
| `max_evaluations` |  | `100000` |  |
| `max_subdivisions` |  | `1000` |  |
| `max_degree` |  | `8` |  |
| `principal_value` |  | `False` |  |
| `poles` |  | `'()'` |  |
| `oscillation` |  | `None` | Contour supplies an explicit symbolic path and Jacobian. oscillation=('sin'\|'cos', frequency) integrates an amplitude times that weight. Error overrides are absolute contributions to the final integral, not densities. observer(event) requires explicit machine gauss-kronrod over one finite real iterator. |
| `inner_atol` |  | `None` |  |
| `source_error` |  | `None` |  |
| `interpolation_error` |  | `None` |  |
| `truncation_error` |  | `0` |  |
| `observer` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported method, singularity, domain or precision promotion
- `E_NUMERICAL_PRECISION`: failed script quadrature

## Algorithms and credits

See the [Stage 8 report](../development/physics-stage8-report.md) and [method credits](../development/numerical-methods-credits.md). Scalar symbolic integration reuses Arb; callbacks use SciPy QUADPACK or mpmath. Rectangular cubature uses SciPy Genz–Malik. Polynomial moments are reduced exactly before numerical evaluation.

## Related functions

[`nintegrate`](nintegrate.md) · [`Contour`](Contour.md) · [`QuadratureResult`](QuadratureResult.md) · [`numericQ`](numericQ.md) · [`integration.integrate_numeric`](integration.integrate_numeric.md) · [`numeric_function`](numeric_function.md) · [`solve_ivp`](solve_ivp.md)

## Guides

[Numerical integration and observables](guide-numeric-quadrature.md)
