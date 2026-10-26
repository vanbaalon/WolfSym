# substitute_function

> `substitute_function(e, y(x), g)`  
> e with the function y replaced by g (an expression in x, or a Python callable), derivatives included.

*Module:* `wolfsymb`

## Details

- `replace` only replaces the subtree y(x); substitute_function also replaces `diff[x](y(x))` and higher derivatives by the derivatives of g.

## Examples

### Basic examples

```python
substitute_function(A(r)**2 * diff(A(r), r, 2), A(r), 1 - 2*M/r)
```
```text
= -4 * M * (1 - 2 * M / r)^2 / r^3
```

```python
substitute_function(diff(y(x), x) + y(x), y(x), lambda s: exp(-s))
```
```text
= 0
```

## Related functions

[`replace`](replace.md) · [`dsolve`](dsolve.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
