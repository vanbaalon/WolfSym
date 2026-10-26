# root_sum

> `root_sum(p, form, t)`  
> the sum of form over the roots t of the polynomial p, with multiplicity (t is bound).

*Module:* `wolfsymb`

## Details

- A form that is a rational function of t (and at most one other symbol) with rational coefficients is summed exactly at once: reduction modulo p and Newton's power sums. Forms free of t give deg(p) form; linear p substitutes its root.
- Otherwise rootSum(p, form, t) stays. Its numerical value sums form over all complex roots of p (FLINT's certified roots for rational coefficients); its derivative in x is rootSum(p, d form/dx, t) (with the motion of the roots when p depends on x), which is again summed exactly when rational, so antiderivatives containing rootSum are verified by differentiation.
- t is bound: free_symbols does not list it and substitute does not replace it.
- integrate returns rootSum for logarithmic parts whose roots have no compact radicals, over the poles as Mathematica (rootSum(t^3 + t + 1, log(x - t)/(3 t^2 + 1), t)): conjugate poles pair up, so the value is real (up to i pi from real poles) and continuous between real poles. A Lazard-Rioboo-Trager part rootSum(R, t log S(t, x), t) with deg_x S >= 2 and non-real roots of R (complex logarithms with branch jumps) is rewritten over its poles as well. root_sum_explicit writes the real form where it exists.
- limit decides rootSum terms at ±∞ (their finite parts and the log|x| parts, which cancel for convergent integrals) and at finite points where they are continuous: limit(integrate(1/(x^4 + x + 1), x), x, -oo) is rootSum(t^4 + t + 1, -I pi sign(im(t))/(4 t^3 + 1), t).

## Examples

### Basic examples

```python
root_sum(t**2 + 1, 1/(x - t), t)
```
```text
= 2 * x / (x^2 + 1)
```

```python
root_sum(t**3 - 2*t + 5, t**2, t)
```
```text
= 4
```

### Scope

```python
R = root_sum(t**3 + t + 1, log(x - t)/(3*t**2 + 1), t)
R
```
```text
= rootSum(t^3 + t + 1, log(x - t) / (3 * t^2 + 1), t)
```

```python
R = root_sum(t**3 + t + 1, log(x - t)/(3*t**2 + 1), t)
diff(R, x)
```
```text
= 1 / (x^3 + x + 1)
```

```python
R = root_sum(t**3 + t + 1, log(x - t)/(3*t**2 + 1), t)
evaluate(substitute(R, {x: 2}), backend='arb', digits=20)
```
```text
= -0.10730860538381065304
```

```python
to_mathematica(integrate(1/(x**3 + x + 1), x))
```
```text
= RootSum[Function[t, t^3 + t + 1], Function[t, Log[x - t]/(3*t^2 + 1)]]
```

```python
F = integrate(1/(x**4 + x + 1), x)
limit(F, x, oo), limit(F, x, -oo)
```
```text
= (0, rootSum(t^4 + t + 1, -I * pi * sign(im(t)) / (4 * t^3 + 1), t))
```

### Scripts

```ws
rootSum(t^2 - 3 t + 2, t^3, t)
integrate(1/(x^3 + x + 1), x)
```
```text
9
rootSum(t^3 + t + 1, log(x - t) / (3 * t^2 + 1), t)
```

## Returns

An expression: the value when it is decided exactly, else rootSum(p, form, t).

## Conventions

- Mathematica RootSum[Function[t, p], Function[t, form]] (to_mathematica and the reader use named variables)
- the roots are counted with multiplicity

## Related functions

[`root_sum_explicit`](root_sum_explicit.md) · [`integrate`](integrate.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md) · [Integration, summation and elliptic integrals](guide-integration.md)
