# risch.risch_norman

> `risch.risch_norman(f, x, special=False, deadline=None, max_unknowns=360)`  
> an antiderivative from the Risch-Norman ansatz, or None (unverified).

*Module:* `wolfsymb.risch`

## Details

- An ansatz over the tower x, exp, log, tan(x/2) or tan(x) when π-periodic, atan, with scaled atan and log terms for irreducible quadratics; the coefficients come from a column-wise linear system. Fast and often compact, but heuristic: None does not mean non-elementary. The result is not verified here.

## Examples

### Basic examples

```python
risch_norman(x*atan(x), x)
```
```text
= x^2 * atan(x) / 2 - x / 2 + atan(x) / 2
```

```python
risch_norman(1/(1 + exp(x)), x)
```
```text
= x - log(exp(x) + 1)
```

### Options

```python
risch_norman(exp(x)/x, x, special=True, deadline=time.monotonic() + 10, max_unknowns=200)
```
```text
= expIntegralEi(x)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `special` | bool | `False` | True: add special-function kernels (Ei, erf, Si, Ci, li, Li₂, ...) to the ansatz; False (default): elementary kernels only |
| `deadline` | float \| None | `None` | an absolute `time.monotonic()` value (None: 30 seconds from the call) |
| `max_unknowns` | int | `360` | cap on the number of unknown coefficients of the ansatz (default 360) |

## Related functions

[`risch.decide`](risch.decide.md) · [`risch.risch_integrate`](risch.risch_integrate.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
