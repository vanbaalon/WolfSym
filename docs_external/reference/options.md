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
{assume: {default: None, doc: region of the parameters, as a string of inequality chains ("a > b > u > c", "0 < k < 1 && p > 0") or comparison expressions. Sample values inside it orient the factors of elliptic integrals, decide convergence conditions and the half plane of parameter-dependent poles; the result holds on that region. None (default): the result is piecewise(value, region, integral(...)) on the region of default sample values., type: }, assumptions: {default: None, doc: Stage 2 scoped predicates or Assumptions; distinct from the legacy assume region-selection option. Unsupported facts remain residual constraints. For definite integration these may constrain parameters, but assumptions on the integration variable are rejected until interval-wide validity can be proved; use the bounds for its domain., type: }, backend: {default: exact, doc: "exact" (default): a closed form, checked; "arb": the numerical value of a definite integral as a `Ball` (`integration.integrate_numeric`: certified by Arb's integrator where it applies, else a double-exponential estimate whose `.certified` is False). "arb" needs both limits; any other value raises UnsupportedDomainError., type: str}, digits: {default: 30, doc: correct significant digits of the Ball returned with backend="arb" (default 30); ignored by the exact backend., type: int}, rational_forms: {default: auto, doc: how logarithmic parts of rational integrals are written. "auto" (default): real logarithms and arctangents of polynomials (Rioboo; radicals, real radical towers Q(sqrt a, sqrt b, ...) or cos/sin of rational multiples of pi) when that form is verified and has at most max(600, 3 x the rootSum's) leaves, and forms needing a non-pure cubic (Cardano, cosine form) only when not longer than the rootSum; otherwise rootSum. "radicals": the shortest verified explicit form, up to 20000 leaves. "rootsum": rootSum for every part whose residue polynomial has degree >= 3., type: str}, real: {default: false, doc: False (default): the antiderivative keeps Mathematica's convention, integrate(1/x, x) = log(x) (complex by the constant iπ for x < 0); logarithms of transcendental or algebraic functions that change sign are always made real by `realform`. True: every log(u) of a real u that is negative somewhere on the real domain of f becomes log(u²)/2 (same derivative u'/u, real on both sides); checked numerically, and left alone when the check fails., type: bool}, report: {default: false, doc: False: the existing expression/Ball return. True: value, assumptions, residual_assumptions and required_conditions from the retained input domain., type: bool}, special: {default: true, doc: True (default): special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li₂, hypergeometric) are allowed when no elementary antiderivative exists; False: elementary answers only, and an integral that the Risch algorithm proves non-elementary raises NonElementaryError (E_NOT_ELEMENTARY) with the proof in `err.data["proof"]`., type: bool}}
```

## Related functions

[`help`](help.md) · [`info`](info.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
