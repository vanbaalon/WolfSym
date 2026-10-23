# syntax

> `with syntax(name): ...`  
> switches the display and parse syntax inside the block and restores it afterwards.

*Module:* `wolfsymb`

## Details

- `name` is "facet" or "mathematica", as for `set_syntax`. The previous syntax is restored even when the block raises.

## Examples

### Basic examples

```python
with syntax('mathematica'):
    s = str((x + 1)**2 / y + gamma(x))
s
```
```text
= (x + 1)^2/y + Gamma[x]
```

```python
with syntax('mathematica'):
    e = parse('Sin[x]^2')
e
```
```text
= sin(x)^2
```

## Related functions

[`set_syntax`](set_syntax.md) · [`get_syntax`](get_syntax.md) · [`to_mathematica`](to_mathematica.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
