# generating_function

> `generating_function(a, n, x)`  
> the sum of a(n) x^n over n >= 0 in closed form.

*Module:* `wolfsymb`

## Details

- Polynomial * exponential * trigonometric terms in n are summed through (x d/dx)^k 1/(1 - y); other terms (hypergeometric) go through the closed forms of `sum`. The result is the value where the series converges; a divergent series raises E_UNSUPPORTED_DOMAIN.

## Examples

### Basic examples

```python
generating_function(2**n, n, x)
```
```text
= -1 / (2 * x - 1)
```

```python
generating_function(n**2, n, x)
```
```text
= -x * (x + 1) / (x - 1)^3
```

```python
generating_function(1/gamma(n + 1), n, x)
```
```text
= exp(x)
```

```ws
generatingFunction(3^n n, n, x)
```
```text
3 * x / (3 * x - 1)^2
```

## Returns

expression in x

## Errors

- `E_UNSUPPORTED_DOMAIN`: the recurrence is outside the supported classes, or the solutions found do not span the solution space
- `E_UNDEFINED`: the initial values contradict the recurrence
- `E_USAGE`: the arguments are not a recurrence for the given function

## Related functions

[`series_coefficient`](series_coefficient.md) · [`rsolve`](rsolve.md)

## Guides

[Recurrences and generating functions](guide-recurrences.md)
