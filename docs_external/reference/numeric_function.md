# numeric_function

> `numeric_function(function, variables=None, **contract)`  
> Adapt exact expressions, compiled functions, callbacks or interpolants.

*Module:* `wolfsymb`

## Details

- Returns NumericFunction with dimension, scalar/vector shape, domain intervals, precision_limit, holomorphic flag and derivative_method. Call f(*coordinates,digits=...) for NumericValue/Array output. All free variables must be bound.
- Exact expression DAGs use a cached straight-line numerical program and analytic derivatives; unsupported heads go through existing Arb point evaluation. The approximate output discards the enclosure: use f.enclose(*exact_coordinates,digits=...) for an actual certified Arb Ball.
- Scalar machine expressions with 256..32768 instructions may use a bounded native arithmetic interpreter for finite real constants, ordered sums/products and constant integer powers of absolute exponent at most 1024. Its 250000-operand/input limits and retained storage participate in the existing program budget. Complex points and nonfinite intermediate results retry the portable evaluator; other heads, precision contexts and older extensions retain the portable route. No runtime compiler or GPU is required. See the [measured crossover and contracts](../development/physics-machine-program.md).
- Expression programs use a thread-local weighted LRU with a 16 MiB accounted-storage budget and 4096-entry ceiling. Keys retain native context, variable ordering, arithmetic context/precision and scoped assumptions. The budget is an estimate of retained code/node storage, not a total heap/RSS limit. Oversized programs bypass admission; domains and cancellation are checked on every evaluation. No function values are cached.
- Vectors share one numerical program across their outputs, evaluating identical expression nodes once per point without reassociating arithmetic. This also accelerates optimizer gradient vectors. Preparation is capped at 4096 outputs, 20000 unique nodes and 250000 argument edges; unsupported or oversized vectors retain the scalar/Arb path. A shared program exceeding the existing cache budget is discarded. Machine and arbitrary precision preserve their separate contexts; this is CPU evaluation, not a GPU or native compiled backend.
- Large expression functions may retain immutable structural inspection for reuse in compilation: at least 4096 unique nodes, at most 250000 edges and 4096 outputs, within a 2 MiB accounted-metadata limit per function. Smaller or oversized graphs keep transient inspection. Vector compilation still applies its own stricter limits. This stores no rounded constants or point values and does not bypass precision, assumption, domain or cancellation checks. Optimizer bundles include retained inspection in their existing preparation budget.
- CompiledFunction adapters support machine precision only and reuse compiled symbolic Jacobians when supplied. Python callbacks default to precision="machine". Arbitrary precision callbacks must declare precision="arbitrary", accept ctx=, and compute with that provided context. Returning machine or lower-context data at high precision is rejected.
- Callbacks use f(*coordinates); a supplied jacobian returns an output-by-input matrix (a scalar is allowed for 1x1). Machine Jacobians may be NumPy arrays or SciPy sparse matrices; sparse storage is preserved. Arbitrary-precision sparse Jacobians are currently unsupported. Without derivatives, centered finite differences at two step sizes report their discrepancy as an error estimate, not a bound. Call f.jacobian(...) to inspect its JacobianEstimate: values, method, error_estimate and certified=False.
- An arbitrary callback cannot become certified merely by running inside another algorithm. Callback enclose requests are rejected. f.compose(inner) preserves the weaker precision limit and evaluates in the active context; inner must have scalar output and outer one input.
- Internal expression contexts are thread-local and bounded; callback contexts are private. Function preparation is cached, not computed answers. Complex callbacks are split into real/imaginary coordinates unless explicitly declared holomorphic.

## Examples

### Basic examples

```ws
f := numericFunction(cos(x)-x,{x})
numericEvaluate(f,1,50)
```
```text
-0.45969769413186028259906339255702339626768957938208
```

```python
f=numeric_function([x*x+y,cos(y)],variables=[x,y]); f(1,2,digits=50)
```
```text
= NumericArray(shape=(2,), values=(NumericValue(real='3.0', imag='0.0', digits=50, error=None, certified=False, source='function evaluation (not certified)'), NumericValue(real='-0.41614683654714238699756822950076218976600077107555', imag='0.0', digits=50, error=None, certified=False, source='function evaluation (not certified)')))
```

```python
numeric_function(cos(x),x).enclose(Fraction(1,3),digits=50)
```
```text
= 0.94495694631473766438828400767588060784585269956514
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variables` |  | `None` | numeric_function(function, variables=None, **contract) Adapt exact expressions, compiled functions, callbacks or interpolants. Options: variables=None Example: f := numericFunction(cos(x)-x,{x}) numericEvaluate(f,1,50) = -0.45969769413186028259906339255702339626768957938208 More: help('numeric_function', full=True) |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
