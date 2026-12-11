# manybody.cc_evaluate

> `cc_evaluate(result, arrays, external=None)`  
> the numeric value of a residual for numpy arrays f, v (all orbitals, occupied first), t1 (nv × no) and t2 (nv × nv × no × no).

*Module:* `wolfsymb.manybody`

## Details

- `external` maps the external index names to orbital numbers within their space.

## Examples

### Basic examples

```python
f = np.eye(4); v = np.zeros((4, 4, 4, 4)); t1 = np.ones((2, 2)); t2 = np.zeros((2, 2, 2, 2))
cc_evaluate(eq['t1'], {'f': f, 'v': v, 't1': t1, 't2': t2}, {'i': 0, 'a': 1})
```
```text
= 0.0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `external` |  | `None` | The numeric value of a residual: ``arrays`` maps "f", "v" (full orbital index range, occupied first) and "t1" (shape (nv, no)), "t2" (shape (nv, nv, no, no)) to numpy arrays; ``external`` gives the values of the external indices (orbital numbers within their space). |
| `occupied` |  | `'ijklmn'` |  |
| `virtual` |  | `'abcdeg'` |  |

## Related functions

[`manybody.cc_equations`](manybody.cc_equations.md)

## Guides

[Coupled-cluster equations (Wick's theorem)](guide-manybody.md)
