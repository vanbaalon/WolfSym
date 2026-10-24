# capabilities

> `capabilities()`  
> a dict describing what the installed version implements (feature detection).

*Module:* `wolfsymb`

## Details

- Keys: `version`, `digest_scheme` (`wolfsymb-digest-v1`), `serialization_schema` (1), `functions` (name → available), `neural_runtime` (bool) and `limits` (short notes on known limitations).
- Clients (notebooks, the Mathematica bridge, agents) should test `capabilities()['functions']` rather than the version number.

## Examples

### Basic examples

```python
c = capabilities()
c['version'], c['digest_scheme'], c['serialization_schema']
```
```text
= ('0.1.0', 'wolfsymb-digest-v1', 1)
```

```python
c['functions']['equivalent'], len(c['functions'])
```
```text
= (True, 68)
```

## Related functions

[`digest`](digest.md) · [`serialize`](serialize.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
