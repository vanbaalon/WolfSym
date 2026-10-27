# approx

> `approx(value, *, digits=None)`  
> Adapt approximate real/complex data with explicit provenance.

*Module:* `wolfsymb`

## Details

- Returns NumericValue(real, imag, digits, error, certified, source). It is separate from exact Expr and is not a second symbolic arithmetic system. float(value) and complex(value) explicitly discard precision metadata.
- Machine floats/complex values provide at most 15 decimal digits; NumPy float16/float32 inputs provide at most 3/6 digits. Decimal strings and Decimal inputs carry the number of digits supplied. More requested digits raise E_DOMAIN. Exact integers, Fractions and Expr can be evaluated at a requested precision.
- Raw mpmath values require an explicit digits declaration no larger than their source context. This declaration is the caller's provenance assertion; it cannot detect values originally computed in a lower-precision context.
- Adapting an Arb Ball requires digits and includes the printed midpoint rounding in its radius. Certified=True is inherited only from a certified Ball; requesting more midpoint digits requires reevaluating the exact expression.
- NumericValue.digits describes its representation/declared source precision. error=None means unknown error; it does not assert that every displayed digit is accurate.

## Examples

### Basic examples

```ws
approx(1/3,30)
machineNumber(1/10)
```
```text
0.333333333333333333333333333333
0.1
```

```python
approx(0.1)
```
```text
= 0.1
```

```python
approx("1.234567890123456789")
```
```text
= 1.234567890123456789
```

```python
approx(evaluate(sqrt(2),backend="arb",digits=60),digits=40)
```
```text
= 1.41421356237309504880168872420969807857
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `None` | correct significant digits of numerical results |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
