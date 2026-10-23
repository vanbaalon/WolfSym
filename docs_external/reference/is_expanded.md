# is_expanded

> `is_expanded(e)`  
> True when `expand(e)` is e.

*Module:* `wolfsymb`

## Details

- Each predicate compares the expression with the canonical result of its operation (L0 structural equality); it is as expensive as the operation.

## Examples

### Basic examples

```python
is_expanded(x**2 + 2*x + 1), is_expanded((x + 1)**2)
```
```text
= (True, False)
```

## Related functions

[`expand`](expand.md) · [`is_together`](is_together.md) · [`is_factored`](is_factored.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
