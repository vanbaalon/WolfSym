# function_catalogue

> `function_catalogue()`  
> for every typed function head: identity, arity, domain, branch convention and the evaluators that implement it.

*Module:* `wolfsymb`

## Details

- A JSON-compatible dict keyed by the native head name (`exp`, `Gamma`, `re`, `lt`, `piecewise`, `hpl`, ...) with `mathematica`, `arity` (−1: variadic), `kind`, `domain`, `branch`, `trust` and `evaluators`: `exact`, `arb_real`, `arb_complex`, `codegen_real`, `codegen_complex`, `series`, `diff` (True, "real-variable", "derivative head" or False). `"declared"` describes `function(...)` heads: symbolic objects without a numerical implementation.
- Every claim is checked against the dispatch by the test suite (each claimed backend is called, each denied one must raise). Browser support is not described: the graphics layer publishes its own table against these identities. `capabilities()['function_catalogue']` points here.

## Examples

### Basic examples

```python
cat = function_catalogue()
cat['Gamma']['evaluators']
```
```text
= {'exact': True, 'arb_real': True, 'arb_complex': True, 'codegen_real': True, 'codegen_complex': False, 'series': True, 'diff': True}
```

```python
cat['arg']['branch']
```
```text
= principal; arg(-1) = pi (the negative real axis belongs to the upper side); arg(0) undefined (UndefinedValueError, NAN in C); C keeps signed zeros (carg(-1 - 0i) = -pi)
```

```python
sorted(k for k, v in cat.items() if v['evaluators']['codegen_complex'] is True)[:8]
```
```text
= ['abs', 'acos', 'acosh', 'and', 'arg', 'asin', 'asinh', 'atan']
```

## Related functions

[`evaluate`](evaluate.md) · [`arg`](arg.md) · [`piecewise`](piecewise.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
