# dataio.loads

> `loads(data, format='JSON', **options)`  
> decodes bytes (or str for text formats).

*Module:* `wolfsymb.dataio`

## Details

- Strict RFC 8259: no trailing commas, comments, leading zeros, NaN; text must be UTF-8 and \u escapes may not leave lone surrogates (I-JSON). `lenient=True` accepts comments, trailing commas, NaN and Infinity.

## Examples

### Basic examples

```python
dataio.loads(b'{"a": 0.1, "b": [1, null, true]}')
```
```text
= {'a': 0.1, 'b': [1, None, True]}
```

```python
dataio.loads('[0.1, 1e-3]', numbers='fraction')
```
```text
= [Fraction(1, 10), Fraction(1, 1000)]
```

```python
dataio.loads('[[1, 2], [3, 4]]', arrays='numpy')
```
```text
= [[1 2]
 [3 4]]
```

```python
dataio.loads(b'\xd8\x1e\x82\x01\x03', 'CBOR')
```
```text
= 1/3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` |  | `'JSON'` |  |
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

[`dataio.dumps`](dataio.dumps.md)

## Guides

[Data import and export: JSON, JSON Lines, CBOR, MessagePack](guide-data-io.md)
