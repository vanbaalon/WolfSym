# options

> `options(name)`  
> the options of a function: {name: {"type", "default", "doc"}}.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
options('integrate')['backend']
```
```text
= {'default': 'exact', 'doc': 'backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric: certified by Arb\'s integrator where possible, else a double-exponential estimate with certified=False).', 'type': 'str'}
```

```python
sorted(options('series'))
```
```text
= ['order', 'point', 'side', 'terms']
```

## Related functions

[`help`](help.md) · [`info`](info.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
