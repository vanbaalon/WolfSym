# Indeterminate

> `Indeterminate`  
> the limit does not exist (one-sided limits differ, or an oscillation persists).

*Module:* `wolfsymb`

## Details

- A limit value distinct from `Unknown`: `Indeterminate` is a proved non-existence, `Unknown` means the kernel could not decide.
- Not an `Expr`; `bool(Indeterminate)` raises. Mathematica: `Indeterminate`.

## Examples

### Basic examples

```python
limit(1/x, x, 0)
```
```text
= Indeterminate
```

```python
limit(sin(1/x), x, 0)
```
```text
= Indeterminate
```

### Properties and relations

```python
limit(x*sin(x), x, oo)
```
```text
= Indeterminate
```

## Related functions

[`oo`](oo.md) · [`zoo`](zoo.md) · [`Unknown`](Unknown.md) · [`limit`](limit.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
