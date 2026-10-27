# whittaker_w

> `whittaker_w(k,m,z)`  
> Principal Whittaker W via exp(-z/2)*z^(m+1/2)*U(m-k+1/2,1+2*m,z).

*Module:* `wolfsymb`

## Details

- An explicit expression over the existing confluent hypergeometric U engine, not a new native head. Branches and parameter-derivative limitations are inherited from U and principal powers.

## Examples

### Basic examples

```ws
whittakerW(0,1/2,z)
```
```text
z * exp(-z / 2) * hypergeometricU(1, 2, z)
```

```python
whittaker_w(0,rational(1,2),z)
```
```text
= z * exp(-z / 2) * hypergeometricU(1, 2, z)
```

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
