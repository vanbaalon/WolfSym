# eta.zeta_reduce_check

> `eta.zeta_reduce_check(words, digits=30)`  
> the largest |ζ(w) − reduction(w)| over the words, both evaluated with Arb: an exactness check.

*Module:* `wolfsymb.eta`

## Examples

### Basic examples

```python
zeta_reduce_check([(5, 3), (3, 3, 2)])
```
```text
= 2.955955032585342e-40
```

### Options

```python
zeta_reduce_check([(7, 3)], digits=60)
```
```text
= 0.0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |

## Related functions

[`zeta_reduce`](zeta_reduce.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
