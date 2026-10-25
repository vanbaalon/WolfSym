# trig_reduce

> `trig_reduce(expr)`  
> products and powers of sin and cos written as sums of sin and cos of multiple angles.

*Module:* `wolfsymb`

## Details

- Mathematica: `TrigReduce`.
- sin and cos are written through exp(±i a), the products multiplied out (exponentials combine), and conjugate exponentials paired back into cos and sin (`exp_to_trig`).

## Examples

### Basic examples

```python
trig_reduce(sin(x)**2)
```
```text
= 1/2 - cos(2 * x) / 2
```

```python
trig_reduce(sin(x)**4)
```
```text
= cos(4 * x) / 8 - cos(2 * x) / 2 + 3/8
```

```python
trig_reduce(sin(x)*cos(y))
```
```text
= sin(x - y) / 2 + sin(x + y) / 2
```

### Scripts

```ws
trigReduce(sin(x)^2)
```
```text
1/2 - cos(2 * x) / 2
```

## Related functions

[`trig_expand`](trig_expand.md) · [`exp_to_trig`](exp_to_trig.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
