# info

> `info(name)`  
> the help entry of a function as an object: `.usage`, `.options`, `.examples`, `.to_json()`; it renders as the full page in notebooks.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
e = info('integrate')
e.summary
```
```text
= Antiderivative or definite integral of f in x, every result checked.
```

```python
sorted(info('series').options)
```
```text
= ['order', 'point', 'side', 'terms']
```

```python
info('besselY').name  # documented with besselJ
```
```text
= besselJ
```

## Related functions

[`help`](help.md) · [`options`](options.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
