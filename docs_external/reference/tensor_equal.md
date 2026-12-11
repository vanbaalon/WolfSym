# tensor_equal

> `tensor_equal(a, b)`  
> a = b decided with evidence: a checked certificate (True), a numeric witness (False), or None.
>
> `tensor_equal(a)`  
> the same for a = 0.

*Module:* `wolfsymb.tensor`

## Details

- True: `tensor_reduce(a - b, certify=True)` is zero and its certificate (identity instances with coefficients) has been checked. False: `tensor_witness` found exact component arrays that satisfy every declared symmetry and identity and a nonzero component of a - b (PLAN-V4 §3.13). None: the normal form is not zero but no witness was found, or the heads carry identities the sampler cannot satisfy; the function never answers False without a witness.
- For an integer dimension n the witness lives in dimension n; for a symbolic dimension it is searched in 2 … 7, and a nonzero component in any dimension disproves the identity for symbolic D.
- Flagship F3: the Gauss–Bonnet (Lanczos) tensor is zero with a certificate in D = 2, 3, 4 (in D = 4 one antisymmetrisation over five indices) and not zero in D = 5 and symbolic D, with a witness in dimension 5 (tests/golden/test_flagship_f3.py).

## Examples

### Basic examples

```python
tensor_equal(R(a, b, c, d) + R(a, c, d, b) + R(a, d, b, c))['equal']
```
```text
= True
```

```python
tensor_equal(T(a, b), T(b, a))['equal']
```
```text
= False
```

the Riemann square is twice the mixed contraction R_abcd R^acbd:


```python
tensor_equal(R(a, b, c, d) * R(-a, -b, -c, -d), 2 * R(a, b, c, d) * R(-a, -c, -b, -d))['equal']
```
```text
= True
```

but not the Ricci square: a witness in two dimensions


```python
r = tensor_equal(R(a, b, c, d) * R(-a, -b, -c, -d), R(e, a, -e, b) * R(f, -a, -f, -b))
r['equal'], r['witness']['dimension']
```
```text
= (False, 2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `dims` |  | `None` |  |
| `seed` | int | `0` |  |

## Related functions

[`tensor_witness`](tensor_witness.md) · [`tensor_reduce`](tensor_reduce.md) · [`check_certificate`](check_certificate.md)

## Guides

[Indexed tensors](guide-tensors.md)
