# capabilities

> `capabilities()`  
> a dict describing what the installed version implements (feature detection).

*Module:* `wolfsymb`

## Details

- Keys: `version`, `digest_scheme` (`wolfsymb-digest-v1`), `serialization_schema` (1), `functions` (name → available), `function_catalogue` (where the catalogue of built-in heads is: `wolfsymb.function_catalogue()`), `neural_runtime` (bool), `abort` (the properties of the abort API: request-scoped, inherited by parallel workers, context preserved, no resumption of a native stack, no hard interruption of foreign calls) and `limits` (short notes on known limitations).
- Clients (notebooks, the Mathematica bridge, agents) should test `capabilities()['functions']` rather than the version number.

## Examples

### Basic examples

```python
c = capabilities()
c['version'], c['digest_scheme'], c['serialization_schema']
```
```text
= ('0.4.0', 'wolfsymb-digest-v1', 1)
```

```python
c['functions']['equivalent'], len(c['functions'])
```
```text
= (True, 112)
```

## Related functions

[`digest`](digest.md) · [`serialize`](serialize.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
