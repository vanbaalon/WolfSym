# hypergeom.fast.FastResult

> `FastResult`  
> the result of the fast path: values, error estimates, statuses and routes per point (numpy arrays of the broadcast shape of z).

*Module:* `wolfsymb.hypergeom.fast`

## Details

- `values` (complex128), `error` (absolute estimate; for Arb points the ball radius plus the rounding of the midpoint), `status` (indices into FAST_STATUS = fast, arb, inexact, nonfinite, unsupported), `method` (indices into FAST_METHODS: exact, direct, pfaff, one_minus_z, inv_z, inv_one_minus_z, one_minus_inv_z, ode, asymptotic, kummer, connection, terminating, arb, none, planner).
- `ok`: the value meets `tol` (fast or Arb); `certified`: it came from Arb (a certified ball); `masked()`: values with NaN where not ok; `counts()`, `method_counts()`, `method_names()`; `seconds`, `throughput`.
- Fast points are estimates, not proofs: the estimate covers rounding, truncation and cancellation, and the validation corpus never found an actual error above 1.5 times it (where above 1e−14).

## Examples

### Basic examples

```python
r = hyper_fast('2f1', (1/3, 1/2, 5/4), np.array([0.5, 2.0, 1.0]))
r.ok, r.certified, [FAST_STATUS[s] for s in r.status]
```
```text
= (array([ True,  True,  True]), array([False, False,  True]), ['fast', 'fast', 'arb'])
```

```python
list(r.method_names()), r.masked()
```
```text
= (['direct', 'inv_z', 'arb'], array([1.08837484+0.j        , 1.09309123-0.47781127j,
       1.49087457+0.j        ]))
```

### Options

```python
# filled by hyper_fast; dataclasses.replace makes a modified copy
import dataclasses
r2 = dataclasses.replace(r, kind=r.kind, seconds=0.0, params=r.params)
r2.kind, r2.params
```
```text
= ('2f1', (0.3333333333333333, 0.5, 1.25))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `kind` | str | `''` | the function evaluated ('2f1', '1f1', 'u', '0f1', 'pfq') |
| `seconds` | float | `0.0` | wall time of the evaluation |
| `params` | tuple | `'()'` | the parameters as given |

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md) · [`hypergeom.fast.fast_evaluate_batch`](hypergeom.fast.fast_evaluate_batch.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
