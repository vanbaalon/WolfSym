# check_certificate

> `check_certificate(expr, value, certificate)`  
> True when expr − value is the certified combination of identity instances.

*Module:* `wolfsymb.tensor`

## Details

- Each entry (c, monomial, descriptor) names an instance: ("identity", k, j) is the j-th declared identity of factor k, ("commutator", k, i) the commutator of derivative slots i and i + 1, ("dimension", slots) an antisymmetrisation over n + 1 slots. The checker confirms that the descriptor applies to the monomial, regenerates the instance term by term and verifies the sum exactly with `canonicalize_indices`.
- It does not use the elimination that produced the certificate (that runs partly in C++), only the instance generator and the canonicaliser.

## Examples

### Basic examples

```python
x = R(a, b, c, d) * R(-a, -c, -b, -d)
res = tensor_reduce(x, certify=True)
res['value']
```
```text
= (1/2) * R(d0, d1, d2, d3) * R(-d0, -d1, -d2, -d3)
```

```python
check_certificate(x, res['value'], res['certificate'])
```
```text
= True
```

```python
c0, m0, d0 = res['certificate'][0]
check_certificate(x, res['value'], [(2 * c0, m0, d0)])
```
```text
= False
```

## Related functions

[`tensor_reduce`](tensor_reduce.md)

## Guides

[Indexed tensors](guide-tensors.md)
