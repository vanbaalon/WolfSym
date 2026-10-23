# is_apart

> `is_apart(e, v)`  
> True when `apart(e, v)` is e.

*Module:* `wolfsymb`

## Details

- Each predicate compares the expression with the canonical result of its operation (L0 structural equality); it is as expensive as the operation.

## Examples

### Basic examples

```python
e = 1/(x**2 - 1)
is_apart(e, x), is_apart(apart(e, x), x)
```
```text
= (False, True)
```

## Related functions

[`apart`](apart.md) · [`is_together`](is_together.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
