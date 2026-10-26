# refine

> `refine(expr, assumptions=None, report=False)`  
> applies domain-proved identities without requiring a shorter result.

*Module:* `wolfsymb`

## Details

- sqrt(x^2) becomes -x for x<=0, x for x>=0, abs(x) for real x, and stays unchanged for an unconstrained complex x.
- Refines abs, conjugation, real/imaginary parts, log(exp(x)) for real x and positive-factor log identities. Other principal-branch identities remain guarded.
- report=True includes value, assumptions, residual_assumptions and required_conditions from the retained input. Already-cancelled exclusions cannot be recovered from a DAG; conversion retains source exclusions separately.

## Examples

### Basic examples

```python
refine(sqrt(x*x), assumptions='x<0', report=False)
```
```text
= -x
```

```ws
refine(sqrt(x^2), element(x,reals))
```
```text
abs(x)
```

### Scope

```python
refine(log(x*y), 'x>0 && y>0', report=True)['value']
```
```text
= log(x) + log(y)
```

```python
refine(log(x*y), 'x<0 && y<0')
```
```text
= log(x * y)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` | report=True retains assumptions, residual assumptions and retained input-domain restrictions. |

## Related functions

[`Assumptions`](Assumptions.md) · [`full_simplify`](full_simplify.md) · [`complex_expand`](complex_expand.md)

## Guides

[Assumptions and conditional calculation](guide-assumptions.md)
