# risch.risch_integrate

> `risch.risch_integrate(f, x, deadline=None)`  
> ("elementary", F), ("nonelementary", proof) or ("undecided", reason).

*Module:* `wolfsymb.risch`

## Details

- Works on towers of exp and log kernels over Q(i)(x) (trigonometric functions through exp(i w)). F may be complex and is not simplified; `risch.decide` and `integrate` make it real and check it.
- "undecided" reasons include: outside the transcendental case, algebraic residues, algebraic constants, time limit.

## Examples

### Basic examples

```python
risch_integrate(1/(x*log(x)), x)
```
```text
= ('elementary', log(log(x)))
```

```python
risch_integrate(x**x, x)
```
```text
= ('nonelementary', "Risch differential equation: the coefficient of exp(x * log(x))^1 needs y in Q(i)(x, log(x)) with y' + (log(x) + 1) y = 1, and there is none")
```

```python
risch_integrate(log(x)/(x**2 + 1), x)
```
```text
= ('undecided', 'algebraic residues')
```

### Options

```python
risch_integrate(exp(x**2), x, deadline=time.monotonic() + 10)
```
```text
= ('nonelementary', "Risch differential equation: the coefficient of exp(x^2)^1 needs y in Q(i)(x) with y' + (2 * x) y = 1, and there is none")
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `deadline` | float \| None | `None` | an absolute `time.monotonic()` value after which the verdict is ("undecided", "time limit"); None: 30 seconds from the call |

## Related functions

[`risch.decide`](risch.decide.md) · [`risch.risch_norman`](risch.risch_norman.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
