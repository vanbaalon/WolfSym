# hyperelliptic.numeric_value

> `hyperelliptic.numeric_value(F, x, point, digits=20, params=None)`  
> (value, radius): F with `integral` nodes at a real point.

*Module:* `wolfsymb.hyperelliptic`

## Details

- Each node is a certified quadrature (`integration.integrate_numeric`), replaced by an exact decimal midpoint; the rest is evaluated with Arb and the quadrature radii are carried through the coefficients, so `radius` bounds the error of `value`.

## Examples

### Basic examples

```python
hyperelliptic.numeric_value(F, x, Fraction(3, 2))
```
```text
= ((0.7103656823434774+0j), 3.366739076725876e-35)
```

### Options

```python
hyperelliptic.numeric_value(F, x, Fraction(3, 2), digits=30, params={})
```
```text
= ((0.7103656823434774+0j), 2.765031290953669e-53)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `20` | correct significant digits of numerical results |
| `params` |  | `None` |  |

## Related functions

[`hyperelliptic.reduce`](hyperelliptic.reduce.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
