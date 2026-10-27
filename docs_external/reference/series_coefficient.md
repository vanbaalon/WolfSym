# series_coefficient

> `series_coefficient(gf, x, n)`  
> the coefficient of x^n in a rational function of x, in closed form.

*Module:* `wolfsymb`

## Details

- The denominator gives a linear recurrence, solved with `rsolve` from the first coefficients. Requires rational coefficients, a regular point at x = 0 and degree(numerator) < degree(denominator); other cases raise E_UNSUPPORTED_DOMAIN.

## Examples

### Basic examples

```python
series_coefficient(1/(1 - x - x**2), x, n)
```
```text
= -((-(sqrt(5) - 1) / 2)^n * (sqrt(5) - 5) - (1/2)^n * (sqrt(5) + 1)^n * (sqrt(5) + 5)) / 10
```

```python
series_coefficient(1/(1 - x)**3, x, n)
```
```text
= (n + 1) * (n + 2) / 2
```

```ws
seriesCoefficient(1/(1 - 3 x + 2 x^2), {x, 0, n})
```
```text
2 * 2^n - 1
```

## Returns

expression in n

## Errors

- `E_UNSUPPORTED_DOMAIN`: the recurrence is outside the supported classes, or the solutions found do not span the solution space
- `E_UNDEFINED`: the initial values contradict the recurrence
- `E_USAGE`: the arguments are not a recurrence for the given function

## Related functions

[`generating_function`](generating_function.md) · [`rsolve`](rsolve.md)

## Guides

[Recurrences and generating functions](guide-recurrences.md)
