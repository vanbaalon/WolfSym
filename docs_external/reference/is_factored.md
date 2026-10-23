# is_factored

> `is_factored(e)`  
> True when `factor(e)` is e.

*Module:* `wolfsymb`

## Details

- Each predicate compares the expression with the canonical result of its operation (L0 structural equality); it is as expensive as the operation.

## Examples

### Basic examples

```python
is_factored((x + 1)**2), is_factored(x**2 - 1)
```
```text
= (True, False)
```

```python
is_factored(6*(x - 1)*(x + 1))
```
```text
= True
```

## Related functions

[`factor`](factor.md) · [`is_expanded`](is_expanded.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
