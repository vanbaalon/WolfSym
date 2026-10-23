# is_together

> `is_together(e)`  
> True when e is in canonical rational form.

*Module:* `wolfsymb`

## Details

- Each predicate compares the expression with the canonical result of its operation (L0 structural equality); it is as expensive as the operation.

## Examples

### Basic examples

```python
is_together(1/x + 1/y), is_together(together(1/x + 1/y))
```
```text
= (False, True)
```

## Related functions

[`together`](together.md) · [`is_expanded`](is_expanded.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
