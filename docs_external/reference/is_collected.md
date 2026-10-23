# is_collected

> `is_collected(e, vars)`  
> True when `collect(e, vars)` is e.

*Module:* `wolfsymb`

## Details

- Each predicate compares the expression with the canonical result of its operation (L0 structural equality); it is as expensive as the operation.

## Examples

### Basic examples

```python
is_collected(a*x + b*x, x), is_collected(collect(a*x + b*x, x), x)
```
```text
= (False, True)
```

## Related functions

[`collect`](collect.md) · [`is_apart`](is_apart.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
