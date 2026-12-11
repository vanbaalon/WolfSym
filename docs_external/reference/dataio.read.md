# dataio.read

> `read(path, format=None, **options)`  
> the data in a file: the format from `format`, the extension or the content; .gz/.bz2/.xz are decompressed.

*Module:* `wolfsymb.dataio`

## Examples

### Basic examples

```python
p = os.path.join(tmp, 'a.json'); open(p, 'w').write('{"x": [1, 2.5], "big": 123456789012345678901234567890}')
```
```text
= 54
```

```python
dataio.read(p)
```
```text
= {'x': [1, 2.5], 'big': 123456789012345678901234567890}
```

```python
dataio.read(p, numbers='fraction')
```
```text
= {'x': [1, Fraction(5, 2)], 'big': 123456789012345678901234567890}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` |  | `None` | Read a file: the format from `format`, the extension or the content; .gz/.bz2/.xz are decompressed. |
| `numbers` |  | `None` | "float" (default) \| "fraction" \| "decimal" \| "expr" \| "string": decimals (integers stay exact) |
| `objects` |  | `None` | "dict" (default) \| "pairs" (lists of (key, value): order, duplicates, any key) |
| `duplicates` |  | `None` | "last" (default) \| "first" \| "error" |
| `arrays` |  | `None` | "list" (default) \| "numpy": rectangular numeric arrays as numpy arrays |
| `expressions` |  | `None` | None \| "facet" (FacetIR objects become expressions) \| "text" (strings parsed as Mathematica) |
| `lenient` |  | `None` | JSON comments, trailing commas, NaN, Infinity |
| `overflow` |  | `None` | "error" (default) \| "inf": decimals beyond the double range |
| `max_depth` |  | `None` | 10000 |
| `max_elements` |  | `None` | none |
| `max_exponent` |  | `None` | 100000 (exact decimals) |
| `max_bytes` |  | `None` | none |
| `threads` |  | `None` | JSON Lines threads (default: all cores) |
| `sequence` |  | `None` | CBOR/MessagePack item sequences |

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`dataio.write`](dataio.write.md) · [`dataio.stream`](dataio.stream.md) · [`readData`](readData.md)

## Guides

[Data import and export: JSON, JSON Lines, CBOR, MessagePack](guide-data-io.md)
