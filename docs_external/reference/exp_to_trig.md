# exp_to_trig

> `exp_to_trig(expr)`  
> exponentials with imaginary exponents combined into cos and sin.

*Module:* `wolfsymb`

## Details

- Mathematica: `ExpToTrig` (for purely imaginary exponents).
- c₊ e^{iφ} + c₋ e^{−iφ} = (c₊ + c₋) cos φ + i (c₊ − c₋) sin φ, with φ oriented so that its first monomial has a positive coefficient.

## Examples

### Basic examples

```python
exp_to_trig(exp(I*x))
```
```text
= cos(x) + I * sin(x)
```

```python
exp_to_trig((exp(I*x) - exp(-I*x))/(2*I))
```
```text
= sin(x)
```

```python
exp_to_trig(exp(2*I*x) + exp(-2*I*x) + 3)
```
```text
= 2 * cos(2 * x) + 3
```

### Properties and relations

Round trip:


```python
exp_to_trig(trig_to_exp(sin(x)*cos(x)))
```
```text
= sin(2 * x) / 2
```

## Related functions

[`trig_to_exp`](trig_to_exp.md) · [`trig_reduce`](trig_reduce.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
