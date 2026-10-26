# hypergeom.fast.fast_evaluate_batch

> `fast_evaluate_batch(outputs, inputs, points, digits=12)`  
> an api.BatchResult computed by the fast path when every output is a hypergeometric head with numeric or input parameters (None otherwise): the adapter for evaluate_batch.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- Fast points are `finite` with `certified=False` and the error estimate as radius; Arb points `finite` with `certified=True`; points that reach neither `precisionExhausted`; poles `nonfinite`; no method `unsupported`. `digits` ≤ 15.

## Examples

### Basic examples

```python
outs = [G, hypergeometric2F1(a, rational(1, 2), rational(5, 4), z)]
b = fast_evaluate_batch(outs, [z, a], [[0.5, 0.25], [2.0, 0.3], [1.0, 0.5]])
b, b.values[1], b.certified[2]
```
```text
= (BatchResult(3 points x 2 outputs, {'finite': 6}), array([1.09309123-0.47781127j, 1.09962058-0.42635661j]), array([ True,  True]))
```

```python
# the certified batch gives the same statuses and values to 12 digits
c = evaluate_batch(outs, [z, a], [[0.5, 0.25], [2.0, 0.3], [1.0, 0.5]], digits=15)
np.max(np.abs(b.values - c.values) / np.abs(c.values))
```
```text
= 1.209839973342526e-15
```

### Options

```python
fast_evaluate_batch([G], [z], [[0.5], [3.0]], digits=10, tol=1e-11, threads=1,
                    fallback='flag').counts()
```
```text
= {'finite': 2, 'domainInvalid': 0, 'nonfinite': 0, 'unsupported': 0, 'precisionExhausted': 0, 'cancelled': 0}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `12` | Statuses: fast points are ``finite`` with ``certified=False`` and the error estimate as radius; Arb points are ``finite`` with ``certified=True`` (the Arb radius plus the rounding of the midpoint); points that reach neither are ``precisionExhausted`` (value and estimate kept), poles ``nonfinite``, no method ``unsupported``. ``digits`` (at most 15) sets tol = 10^-digits unless ``tol`` is given. |
| `tol` | float \| None | `None` | Statuses: fast points are ``finite`` with ``certified=False`` and the error estimate as radius; Arb points are ``finite`` with ``certified=True`` (the Arb radius plus the rounding of the midpoint); points that reach neither are ``precisionExhausted`` (value and estimate kept), poles ``nonfinite``, no method ``unsupported``. ``digits`` (at most 15) sets tol = 10^-digits unless ``tol`` is given. |
| `threads` |  | `None` |  |
| `fallback` | str | `'arb'` |  |

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
