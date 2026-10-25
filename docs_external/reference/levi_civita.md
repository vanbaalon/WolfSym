# levi_civita

> `levi_civita(space, signature)`  
> the Levi-Civita tensor of a space with an integer dimension and a metric.

*Module:* `wolfsymb.tensor`

## Details

- Totally antisymmetric in its n slots. A product of two is replaced by the generalised Kronecker delta: ε^{a1…an} ε_{b1…bn} = signature · δ^{a1…an}_{b1…bn}, with the metric for pairs of equal variance.
- `signature` (+1 Euclidean, −1 Lorentzian: the sign of the metric determinant) is a convention and must be given; without it `ConventionRequiredError` is raised.
- Antisymmetrisation over n + 1 indices (Schouten identities) is applied by `tensor_reduce`.

## Examples

### Basic examples

```python
L3 = index_space('L3', dim=3)
p, q, r, s = L3.indices('p q r s')
eps = levi_civita(L3, signature=1)
canonicalize_indices(eps(p, q, r) * eps(-p, -q, -s))
```
```text
= (2) * deltaL3(r, -s)
```

```python
M = index_space('M', dim=4)
i, j, k, l = M.indices('i j k l')
em = levi_civita(M, signature=-1)
canonicalize_indices(em(i, j, k, l) * em(-i, -j, -k, -l))
```
```text
= (-24)
```

### Options

```python
L3 = index_space('L3', dim=3)
levi_civita(L3, signature=1, name='eps')
```
```text
= TensorHead('eps', ['L3', 'L3', 'L3'])
```

### Possible issues

```python
# raises ConventionRequiredError
levi_civita(index_space('L3', dim=3))
```
```text
! ConventionRequiredError: levi_civita: signature=+1 (Euclidean) or -1 (Lorentzian) is required
```

### Scripts

```ws
L := indexSpace("L", 3)
indices(L, a, b, c, d)
eps := leviCivita(L, 1)
canonicalize(eps(a, b, c) eps(-a, -b, -d))
```
```text
(2) * deltaL(c, -d)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` | str | `'eps'` | the display name of the result |

## Related functions

[`index_space`](index_space.md) · [`tensor_reduce`](tensor_reduce.md)

## Guides

[Indexed tensors](guide-tensors.md)
