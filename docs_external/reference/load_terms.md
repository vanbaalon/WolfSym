# load_terms

> `load_terms(path, format='text')`  
> the sum of the terms in a file written by `expand_to_file`, parsed and added in chunks.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
expand_to_file((a + b)**4, path)['terms']
```
```text
= 5
```

```python
load_terms(path)
```
```text
= a^4 + 4 * a^3 * b + 6 * a^2 * b^2 + 4 * a * b^3 + b^4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` | str | `'text'` |  |
| `chunk` | int | `100000` |  |

## Related functions

[`expand_to_file`](expand_to_file.md) · [`expand`](expand.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
