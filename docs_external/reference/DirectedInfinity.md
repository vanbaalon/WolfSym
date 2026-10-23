# DirectedInfinity

> `DirectedInfinity(z)`  
> an infinite limit in the complex direction z (a unit number): |f| → ∞ with arg f → arg z, like Mathematica's `DirectedInfinity[z]`.

*Module:* `wolfsymb`

## Details

- Returned by `limit`; the real directions are `oo` and `-oo` instead. `.direction` is z.
- Equality compares directions with `equivalent`; printed `DirectedInfinity[z]` in Mathematica syntax.

## Examples

### Basic examples

```python
limit(I / x**2, x, 0)
```
```text
= DirectedInfinity(I)
```

```python
limit(I * x, x, oo).direction
```
```text
= I
```

### Scope

```python
with syntax('mathematica'):
    out = repr(limit(I / x**2, x, 0))
out
```
```text
= DirectedInfinity[I]
```

## Related functions

[`limit`](limit.md) · [`oo`](oo.md) · [`zoo`](zoo.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
