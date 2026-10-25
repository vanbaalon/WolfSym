# frobenius

> `frobenius(eq, y(x), n)`  
> the Frobenius series solutions of a linear ODE about x = 0, up to order n (default 6).

*Module:* `wolfsymb.script`

## Details

- Mathematica has no direct equivalent (`DSolve` returns closed forms). The equation is the left-hand side set to zero, with a regular singular point at x = 0. The result is a list of solutions (one per indicial root), each truncated; powers are exact, e.g. `sqrt(x)` for root 1/2.

## Examples

### Basic examples

```ws
frobenius(x^2 diff[x, x](y(x)) + x diff[x](y(x)) + (x^2 - 1/4) y(x), y(x), 4)
```
```text
{x^(9/2) / 120 - x^(5/2) / 6 + sqrt(x), x^(7/2) / 24 - x^(3/2) / 2 + 1 / sqrt(x)}
```

### Scope

```ws
frobenius(diff[x, x](y(x)) + y(x), y(x), 5)
```
```text
{x^5 / 120 - x^3 / 6 + x, x^4 / 24 - x^2 / 2 + 1}
```

## Related functions

[`dsolve`](dsolve.md) · [`power_recurrence`](power_recurrence.md) · [`series`](series.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
