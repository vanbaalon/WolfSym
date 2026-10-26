# risch.decide

> `risch.decide(f, x, special=None)`  
> an antiderivative of f, None when nothing is found and nothing decided; raises NonElementaryError with a proof.

*Module:* `wolfsymb.risch`

## Details

- Three stages: Risch-Norman's parallel ansatz over x, exp, log, tan(x/2) or tan(x) and atan; the transcendental Risch algorithm of Bronstein on towers of exp and log over Q(i)(x), trigonometric functions through exp(ix) and back to real form (Hermite reduction, residue criterion with Lazard-Rioboo-Trager logarithms and Rioboo arctangents, limited integration, the Risch differential equation); then a special-function ansatz (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel S, C, Li₂).
- When the Risch algorithm proves that no elementary antiderivative exists (and, if special-function answers are allowed, none is found), NonElementaryError (E_NOT_ELEMENTARY) is raised; `err.data["proof"]` states the proof (for generic values of parameters). A Risch-Norman cross-check runs before a proof is reported.
- Algebraic integrands outside the elementary tower are not decided here (see `algint.pseudoelliptic`). Undecided cases return None.

## Examples

### Basic examples

```python
decide(log(x)**2, x)
```
```text
= x * (log(x) * (log(x) - 2) + 2)
```

```python
decide(x*exp(x)*cos(x), x)
```
```text
= exp(x) * (x * cos(x) + sin(x) * (x - 1)) / 2
```

```python
decide(exp(x**2), x)
```
```text
= sqrt(pi) * erfi(x) / 2
```

### Options

```python
from wolfsymb.errors import NonElementaryError
try:
    decide(exp(x)/x, x, special=False)
except NonElementaryError as err:
    print(err.data['proof'])
```
```text
Risch differential equation: the coefficient of exp(x)^1 needs y in Q(i)(x) with y' + (1) y = 1 / x, and there is none
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `special` | bool \| None | `None` | None (default): follow integrate's setting (special answers allowed unless integrate(..., special=False)); True: allow special-function answers; False: elementary only |

## Errors

- `E_NOT_ELEMENTARY`: the integral is proved non-elementary (and no special answer is allowed or found)

## Algorithms and credits

- M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed., Springer (2005), ch. 5-6.
- A. C. Norman, P. M. A. Moore, "Implementing the new Risch integration algorithm" (1977); M. Bronstein, "pmint"
  (the poor man's integrator), 2005.
- R. Rioboo (LogToAtan); D. Lazard, R. Rioboo, B. M. Trager (the logarithmic part).

## Related functions

[`integrate`](integrate.md) · [`risch.risch_integrate`](risch.risch_integrate.md) · [`risch.risch_norman`](risch.risch_norman.md) · [`algint.pseudoelliptic`](algint.pseudoelliptic.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
