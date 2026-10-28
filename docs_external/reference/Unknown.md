# Unknown

> `Unknown`  
> the third truth value: the kernel could not decide.

*Module:* `wolfsymb`

## Details

- Returned by `equivalent` and `limit` (and other tri-state predicates) when neither answer is proved.
- `bool(Unknown)` raises `TypeError`, so `if equivalent(a, b):` cannot silently treat it as true or false. Test with `r is True`, `r is False`, `r is Unknown`.
- A singleton (pickling keeps identity); prints `Unknown`.

## Examples

### Basic examples

```python
equivalent(gamma(x + 1), x*gamma(x))
```
```text
= Unknown
```

```python
equivalent(gamma(x + 1), x*gamma(x)) is Unknown
```
```text
= True
```

### Scope

```python
limit(x*sin(x), x, oo)
```
```text
= Indeterminate
```

### Possible issues

```python
# raises
if Unknown:
    pass
```
```text
! TypeError: Unknown has no truth value; test with `is True` / `is Unknown`
```

## Related functions

[`equivalent`](equivalent.md) · [`limit`](limit.md) · [`Indeterminate`](Indeterminate.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
