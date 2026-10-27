# function_expand

> `function_expand(expr, assumptions=None, report=False)`  
> Apply bounded, branch-aware special-function identities.

*Module:* `wolfsymb`

## Details

- Expands harmonic and shifted-zeta identities, then calls the existing hypergeometric simplifier, core C3 Gamma/polygamma shift reduction and C4 special-values registry.
- report=True includes value, required_conditions, assumptions, source_domain and applied identities. Source cuts remain metadata. A default expression result carries the original domain implicitly; use the report when exporting conditions.
- Unsupported identities stay unchanged. No unrestricted Mathematica FunctionExpand equivalence or minimal-form guarantee. General parameter derivative heads are retained.

## Examples

### Basic examples

```ws
functionExpand(hurwitzZeta(2,3))
```
```text
pi^2 / 6 - 5/4
```

```python
function_expand(hurwitz_zeta(2,3))
```
```text
= pi^2 / 6 - 5/4
```

```python
function_expand(harmonic_number(z))
```
```text
= EulerGamma + polygamma(0, z + 1)
```

```python
function_expand(hurwitz_zeta(2,x),report=True)["required_conditions"]
```
```text
= [not(eq(0, fractionalPart(re(x))) && eq(0, im(x)) && re(x) <= 0)]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |

## Errors

- `E_DOMAIN`: outside the documented domain or degree/index bounds

## Algorithms and credits

Native Arb/FLINT evaluation. Operation support and benchmark evidence: [Stage 4 report](../development/physics-stage4-report.md).

## Related functions

[`evaluate`](evaluate.md) · [`series`](series.md) · [`diff`](diff.md) · [`function_expand`](function_expand.md)

## Guides

[Physics special functions](guide-physics-special-functions.md)
