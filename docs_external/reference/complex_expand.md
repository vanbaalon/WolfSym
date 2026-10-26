# complex_expand

> `complex_expand(expr, complex_variables=(), report=False)`  
> expands with real defaults and explicit complex-variable exceptions.

*Module:* `wolfsymb`

## Details

- This real-variable default is independent of the native script re/im convention. The explicit list contains symbols, not Wolfram patterns.
- Complex variables are decomposed into real and imaginary components. Algebraic expressions and complex exponentials expand; unsupported heads remain symbolic. Log products are not expanded without sign evidence.
- report=True records the implicit real assumptions. No global symbol declarations change.

## Examples

### Basic examples

```python
complex_expand(re((x+I*y)**2), report=False)
```
```text
= x^2 - y^2
```

```python
complex_expand(re(z*z), complex_variables=[z], report=True)['value']
```
```text
= re(z)^2 - im(z)^2
```

```ws
complexExpand(re(z^2), {z})
```
```text
re(z)^2 - im(z)^2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `complex_variables` |  | `'()'` |  |
| `report` |  | `False` |  |

## Related functions

[`refine`](refine.md) · [`Assumptions`](Assumptions.md)

## Guides

[Assumptions and conditional calculation](guide-assumptions.md)
