# riemann_tensor

> `riemann_tensor(space, name="R")`  
> the Riemann tensor of the Levi-Civita connection of a space with a metric.

*Module:* `wolfsymb.tensor`

## Details

- Riemann slot symmetries and the first Bianchi identity, plus, for heads made by `covariant_derivative`, the second Bianchi identity ∇_[e R_ab]cd = 0 and the commutators (∇_a∇_b − ∇_b∇_a) ω_c = R_abc^d ω_d (Wald's convention; upper indices get the opposite sign).
- Registered as the curvature of the space: commutators of derivatives of any tensor of the space use it.

## Examples

### Basic examples

```python
Rm = riemann_tensor(L, 'Rm')
tensor_reduce(Rm(a, b, c, d) + Rm(a, c, d, b) + Rm(a, d, b, c))
```
```text
= 0
```

### Options

```python
riemann_tensor(index_space('N', dim=4), name='Riem')
```
```text
= TensorHead('Riem', ['N', 'N', 'N', 'N'])
```

### Applications

the contracted Bianchi identity: nabla^a R_ab = (1/2) nabla_b R


```python
Rm = riemann_tensor(L, 'Rm')
ric = lambda i, j, k: Rm(k, i, -k, j)
tensor_reduce(covariant_derivative(ric(a, -b, c), -a) - covariant_derivative(Rm(d, e, -d, -e), -b) / 2)
```
```text
= 0
```

### Scripts

```ws
L := indexSpace("L", 4)
indices(L, a, b, c, d)
R := riemannTensor(L)
tensorReduce(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))
```
```text
0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` | str | `'R'` | the display name of the result |

## Related functions

[`covariant_derivative`](covariant_derivative.md) · [`tensor_basis`](tensor_basis.md) · [`tensor_reduce`](tensor_reduce.md)

## Guides

[Indexed tensors](guide-tensors.md)
