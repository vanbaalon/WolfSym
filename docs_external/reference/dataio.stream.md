# dataio.stream

> `stream(path, format=None, block_bytes=8 MiB, **options)`  
> the records of a JSON Lines file, read block by block (parsed in parallel).

*Module:* `wolfsymb.dataio`

## Examples

### Basic examples

```python
p = os.path.join(tmp, 'r.jsonl'); open(p, 'w').write('{"i": 1}\n{"i": 2}\n')
```
```text
= 18
```

```python
[r['i'] for r in dataio.stream(p)]
```
```text
= [1, 2]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` |  | `None` |  |
| `block_bytes` | int | `8388608` |  |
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

[`dataio.read`](dataio.read.md)

## Guides

[Data import and export: JSON, JSON Lines, CBOR, MessagePack](guide-data-io.md)
