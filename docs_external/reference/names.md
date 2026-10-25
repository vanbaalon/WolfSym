# names

> `names(pattern="*")`  
> the function names matching a glob pattern (`*`, `?`), case-insensitive, aliases included.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
names('elliptic*')
```
```text
= ['elliptic.definite', 'elliptic.GR', 'elliptic.to_carlson', 'ellipticE', 'ellipticF', 'ellipticK', 'ellipticPi']
```

```python
names('*sqrt*')
```
```text
= ['sqrt', 'sqrtDet']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `pattern` | str | `'*'` |  |

## Related functions

[`help`](help.md) · [`search`](search.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
