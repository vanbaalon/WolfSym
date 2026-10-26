# options

> `options(name)`  
> the options of a function: {name: {"type", "default", "doc"}}.

*Module:* `wolfsymb`

## Details

- Options are the keyword parameters that have defaults, read from the implementation's signature and documented in the reference; positional arguments shown in the usage forms are not options.
- Each value is a dict with `type` (may be empty), `default` (JSON-compatible, or its repr) and `doc`.
- Passing an unknown option to an exported function raises `UsageError` (`E_USAGE`) whose hint lists the valid options and the nearest one.
- Accepts a name, an alias or the function object; unknown names raise `KeyError`.

## Examples

### Basic examples

```python
options('integrate')['backend']
```
```text
= {'default': 'exact', 'doc': '"exact" (default): a closed form, checked; "arb": the numerical value of a definite integral as a `Ball` (`integration.integrate_numeric`: certified by Arb\'s integrator where it applies, else a double-exponential estimate whose `.certified` is False). "arb" needs both limits; any other value raises UnsupportedDomainError.', 'type': 'str'}
```

```python
sorted(options('series'))
```
```text
= ['order', 'point', 'side', 'terms']
```

### Possible issues

```python
# raises: a misspelt option is a UsageError with the valid ones in its hint
x = symbol('x')
integrate(x, x, asume='x > 0')
```
```text
! UsageError: integrate: unknown option 'asume'; did you mean assume?
  hint: integrate accepts: f, x, a, b, backend, digits, assume, special, real, rational_forms, assumptions, report
```

### Scripts

```ws
options("integrate")
```
```text
{assume: {default: None, doc: region of the parameters, as a string of inequality chains ("a > b > u > c", "0 < k < 1 && p > 0") or comparison expressions. Sample values inside it orient the factors of elliptic integrals, decide convergence conditions and the half plane of parameter-dependent poles; the result holds on that region. None (default): the result is piecewise(value, region, integral(...)) on the region of default sample values., type: }, backend: {default: exact, doc: "exact" (default): a closed form, checked; "arb": the numerical value of a definite integral as a `Ball` (`integration.integrate_numeric`: certified by Arb's integrator where it applies, else a double-exponential estimate whose `.certified` is False). "arb" needs both limits; any other value raises UnsupportedDomainError., type: str}, digits: {default: 30, doc: correct significant digits of the Ball returned with backend="arb" (default 30); ignored by the exact backend., type: int}, special: {default: true, doc: True (default): special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li₂, hypergeometric) are allowed when no elementary antiderivative exists; False: elementary answers only, and an integral that the Risch algorithm proves non-elementary raises NonElementaryError (E_NOT_ELEMENTARY) with the proof in `err.data["proof"]`., type: bool}}
```

## Related functions

[`help`](help.md) · [`info`](info.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
