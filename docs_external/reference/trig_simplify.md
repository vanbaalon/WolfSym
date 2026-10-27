# trig_simplify

> `trig_simplify(expr)`  
> the smallest of the expression, its expansion and its reduction; 0 for an identity.

*Module:* `wolfsymb`

## Details

- Measured by leaf count. `simplify` calls it when its result contains trigonometric functions.
- A constant function is recognised: its value at π/3, π/4 or 1/3 (when exact) is tested by `trig_identity`, so sec(x)² − tan(x)² gives 1. sec, csc, cot and the hyperbolic reciprocals are understood (through exponentials).
- Constants in circular functions at rational multiples of π (no symbols) are evaluated exactly when they are a rational or a rational times the square root of one: the candidate comes from a 70-digit evaluation and is accepted only after `trig_identity` proves it by cyclotomic reduction.

## Examples

### Basic examples

```python
trig_simplify(cos(x)**4 - sin(x)**4)
```
```text
= cos(2 * x)
```

```python
trig_simplify(2*sin(x)*cos(x))
```
```text
= sin(2 * x)
```

```python
trig_simplify(sin(x)**2 + cos(x)**2 + sin(2*x) - 2*sin(x)*cos(x))
```
```text
= 1
```

### Scope

```python
trig_simplify(sec(x)**2 - tan(x)**2)
```
```text
= 1
```

```python
trig_simplify(cos(pi/9)*cos(2*pi/9)*cos(4*pi/9))
```
```text
= 1/8
```

```python
trig_simplify(sin(pi/7)*sin(2*pi/7)*sin(3*pi/7))
```
```text
= sqrt(7) / 8
```

### Scripts

```ws
trigSimplify(sin(x)^2 + cos(x)^2)
```
```text
1
```

## Algorithms and credits

- Values in the cyclotomic field Q(ζₙ); degree of cos(2π/n) is φ(n)/2: L. Watkins, Y. Zeitlin, *The minimal polynomial
  of cos(2π/n)*, Amer. Math. Monthly 100 (1993). Vanishing sums of roots of unity: J. H. Conway, A. J. Jones,
  *Trigonometric diophantine equations (On vanishing sums of roots of unity)*, Acta Arith. 30 (1976).

## Related functions

[`simplify`](simplify.md) · [`trig_expand`](trig_expand.md) · [`trig_reduce`](trig_reduce.md)

## Guides

[Trigonometric identities](guide-trigonometry.md)
