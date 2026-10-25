# partial

> `partial(e, node)`  
> the partial derivative of e with respect to any subexpression node (a symbol or a derivative).

*Module:* `wolfsymb.script`

## Details

- Derivative treating the given subexpression `node` as an independent variable: this is the derivative needed for Lagrangians, where one differentiates with respect to `diff[s](t(s))`. Mathematica: `D[e, node]` after replacing node by a dummy symbol.
- A list is mapped elementwise. Compare `diff[x](e)`, which is the total derivative by x.

## Examples

### Basic examples

```ws
partial(x^2 y, x)
partial(diff[s](t(s))^2, diff[s](t(s)))
```
```text
2 * x * y
2 * diff[s](t(s))
```

### Scope

```ws
partial({x^2, x y}, x)
partial(t(s)^3 + diff[s](t(s))^2, t(s))
```
```text
{2 * x, y}
3 * t(s)^2
```

## Related functions

[`diff`](diff.md) · [`euler_lagrange`](euler_lagrange.md) · [`gradient`](gradient.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
