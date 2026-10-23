# replace

> `replace(e, old, new)`  
> replaces every occurrence of the subtree `old` in `e` by `new`.

*Module:* `wolfsymb`

## Details

- Structural replacement without patterns: a node is replaced exactly when it is L0-equal to `old`. The result is rebuilt through L0.
- Only whole nodes match: `x*y` is not found inside `x*y*z` (a single product node), and `x + y` is not found inside `x + y + z`.
- Mathematica: `e /. old -> new` without pattern variables.

## Examples

### Basic examples

```python
replace(x*y + sin(x*y), x*y, z)
```
```text
= z + sin(z)
```

```python
replace(f(x) + f(y), f(x), 0)
```
```text
= f(y)
```

### Scope

```python
replace(sin(x) + sin(x)**2, sin(x), y)
```
```text
= y^2 + y
```

```python
replace(2*x*y + 3, x*y, z)
```
```text
= 2 * z + 3
```

### Possible issues

Sub-products and sub-sums are not subtrees:


```python
replace(x*y*z, x*y, 1), replace(x + y + z, x + y, 1)
```
```text
= (x * y * z, x + y + z)
```

L0 may have merged the target first: exp(x)*exp(y) is exp(x + y)


```python
replace(exp(x)*exp(y), exp(x), 2)
```
```text
= exp(x + y)
```

## Related functions

[`substitute`](substitute.md) · [`replace_at`](replace_at.md) · [`subexpr`](subexpr.md) · [`rebuild`](rebuild.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
