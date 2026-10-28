# definite.lastMethod

> `definite.lastMethod()`  
> how the last definite integral of the definite routes was obtained: method, trust, principal value, conditions.

*Module:* `wolfsymb.definite`

## Details

- A dict {"method": "residues" | "hyperlogarithms" | "creative telescoping" | ... | "identification (PSLQ)", "trust": "verified (numerical check)" | "identified (numerical)" | ..., "principal value": bool, "conditions": [...]}; empty when the result came from another route (the antiderivative, Gaussian or elliptic one).

## Examples

### Basic examples

```python
integrate(1/(x**4 + 1), x, -oo, oo)
lastMethod()
```
```text
= {'method': 'binomial (Euler)', 'trust': 'verified (numerical check)', 'principal value': False, 'conditions': []}
```

```python
integrate(cos(x)/(x - 1), x, -oo, oo)
lastMethod()['principal value']
```
```text
= True
```

## Related functions

[`integrate`](integrate.md) · [`definite.identifyIntegral`](definite.identifyIntegral.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
