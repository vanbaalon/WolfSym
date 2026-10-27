# special_value

> `special_value(expr)`  
> the value of one call (or product) by the first applicable rule, else None.

*Module:* `wolfsymb`

## Details

- Used by `special_values` and by callers that want one rewrite (the Stage 4 `FunctionExpand`).

## Examples

### Basic examples

```python
special_value(zeta(4))
```
```text
= pi^4 / 90
```

```python
special_value(zeta(3)) is None
```
```text
= True
```

## Related functions

[`special_values`](special_values.md)

## Guides

[Special values](guide-special-values.md)
