# options

> `options(name)`  
> the options of a function: {name: {"type", "default", "doc"}}.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
options('integrate')['backend']
```
```text
= {'default': 'exact', 'doc': 'backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric: certified by Arb\'s integrator where possible, else a double-exponential estimate with certified=False). After the rules (plan P7, wolfsymb.risch): Risch-Norman, the transcendental Risch algorithm for exp/log towers (trigonometric functions through exp(i x)) and special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li2).', 'type': 'str'}
```

```python
sorted(options('series'))
```
```text
= ['order', 'point', 'side', 'terms']
```

### Scripts

```ws
options("integrate")
```
```text
{assume: {default: None, doc: Region of the parameters in which an elliptic or algebraic integral is evaluated, as a string of inequality chains such as 'a > b > u > c' or '0 < k < 1 && p > 0', or comparison expressions; with None (default) the result is piecewise(value, region, integral(...)) on the region of default sample values., type: }, backend: {default: exact, doc: backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric: certified by Arb's integrator where possible, else a double-exponential estimate with certified=False). After the rules (plan P7, wolfsymb.risch): Risch-Norman, the transcendental Risch algorithm for exp/log towers (trigonometric functions through exp(i x)) and special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, Li2)., type: str}, digits: {default: 30, doc: correct significant digits of numerical results, type: int}, special: {default: true, doc: An indefinite integral proved not elementary raises NonElementaryError with the proof; special=False allows elementary answers only., type: bool}}
```

## Related functions

[`help`](help.md) · [`info`](info.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
