# numeric_array

> `numeric_array(values, *, digits=None)`  
> Build a rectangular array of approximate scalars.

*Module:* `wolfsymb`

## Details

- NumericArray carries shape and flat NumericValue entries. Ragged data are rejected. One-dimensional indexing is supported; values gives flat access at higher dimensions.
- to_numpy() is an explicit machine-precision conversion. It does not modify the source metadata. Array construction preserves each input's precision contract.

## Examples

### Basic examples

```python
numeric_array([[1.,2.],[3.,4.]]).shape
```
```text
= (2, 2)
```

```python
numeric_array([1.,2.]).to_numpy()
```
```text
= [1. 2.]
```

```python
numeric_array([1,2],digits=50)
```
```text
= NumericArray(shape=(2,), values=(NumericValue(real='1.0', imag='0.0', digits=50, error=None, certified=False, source='declared data'), NumericValue(real='2.0', imag='0.0', digits=50, error=None, certified=False, source='declared data')))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `None` | numeric_array(values, *, digits=None) Build a rectangular array of approximate scalars. Options: digits=None Example: numeric_array([[1.,2.],[3.,4.]]).shape = (2, 2) More: help('numeric_array', full=True) |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
