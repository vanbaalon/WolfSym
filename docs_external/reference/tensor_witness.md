# tensor_witness

> `tensor_witness(expr, dims=None, seed=0)`  
> exact component arrays and a nonzero component disproving expr = 0, or None.

*Module:* `wolfsymb.tensor`

## Details

- Riemann-type heads (Riemann symmetry with the cyclic identity) get random algebraic curvature tensors: sums of Kulkarni–Nomizu products of random symmetric integer matrices, which have every Riemann symmetry and satisfy the first Bianchi identity. Heads with mono-term symmetries only get random arrays averaged over their symmetry group. Other multi-term identities have no sampler: the result is None.
- The result {"dimension", "component", "value", "seed"} is reproducible from its seed; the components are computed exactly (`tensor_components`, Euclidean metric).

## Examples

### Basic examples

```python
tensor_witness(R(a, b, c, d) * R(-a, -b, -c, -d))
```
```text
= {'dimension': 2, 'component': (), 'value': Fraction(16, 1), 'seed': 20}
```

```python
tensor_witness(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c)) is None
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dims` |  | `None` | ``dims``: the dimensions to try (the space's own when it is an integer, else 2..7). |
| `seed` | int | `0` |  |
| `tries` | int | `3` |  |

## Related functions

[`tensor_equal`](tensor_equal.md) · [`tensor_components`](tensor_components.md)

## Guides

[Indexed tensors](guide-tensors.md)
