# E_NOT_ELEMENTARY

**Class:** `NonElementaryError` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

The antiderivative is proved not to be elementary (by the transcendental Risch algorithm), and no special-function answer was found or allowed.

## Causes

- An integrand such as `x^x` or `exp(exp(x)) * x`, whose integral is not an elementary function.
- `integrate(f, x, special=False)` for an integral that needs erf, Ei, li, Si, Ci or Li2.

## Fixes

- Integrate with limits (a definite integral), numerically with `backend="arb"`, or allow special functions (the default `special=True`).
- `err.data["proof"]` states the proof.

## Example

```python
w.integrate(w.parse("x^x"), w.symbol("x"))
```

```text
NonElementaryError (E_NOT_ELEMENTARY): integrate: the integral of x^x is not elementary (proof: Risch differential equation: the coefficient of exp(x * log(x))^1 needs y in Q(i)(x, log(x)) with y' + (log(x) + 1) y = 1, and there is none)
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
