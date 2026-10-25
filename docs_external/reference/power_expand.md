# power_expand

> `power_expand(e)`  
> (x y)^p → x^p y^p, (x^a)^p → x^(a p), log(x y) → log x + log y: identities valid for positive quantities.

*Module:* `wolfsymb`

## Details

- Like Mathematica's PowerExpand. It is not applied automatically (the identities fail for negative or complex values); integrate and dsolve use it only as a last resort when checking their results, which then holds for positive variables.

## Examples

### Basic examples

```python
power_expand(sqrt(x**2 * k))
```
```text
= sqrt(k) * x
```

```python
power_expand(log(x * k**2))
```
```text
= 2 * log(k) + log(x)
```

### Scripts

```ws
powerExpand(sqrt(x^2))
```
```text
x
```

## Related functions

[`simplify`](simplify.md) · [`dsolve`](dsolve.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
