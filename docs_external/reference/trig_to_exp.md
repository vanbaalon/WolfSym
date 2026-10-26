# trig_to_exp

> `trig_to_exp(expr)`  
> sin, cos, tan, sec, csc, cot and their hyperbolic versions written through exp.

*Module:* `wolfsymb`

## Details

- Mathematica: `TrigToExp`.
- sin a = (e^{ia} − e^{−ia})/(2i), cos a = (e^{ia} + e^{−ia})/2, tan = sin/cos, sec = 1/cos, csc = 1/sin, cot = cos/sin; sinh, cosh, tanh, sech, csch and coth with real exponents.

## Examples

### Basic examples

```python
trig_to_exp(sin(x))
```
```text
= -1/2 * I * (exp(I * x) - exp(-I * x))
```

```python
trig_to_exp(cosh(x))
```
```text
= (exp(x) + exp(-x)) / 2
```

```python
trig_to_exp(tan(x))
```
```text
= -I * (exp(I * x) - exp(-I * x)) / (exp(-I * x) + exp(I * x))
```

### Scripts

```ws
trigToExp(cos(x))
```
```text
(exp(-I * x) + exp(I * x)) / 2
```

## Related functions

[`exp_to_trig`](exp_to_trig.md) · [`trig_reduce`](trig_reduce.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
