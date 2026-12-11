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

```python
dataio.loads(b'name,x,ok\nab,1.5,true\n"c,d",2d3,false\n', 'CSV')
```
```text
= [['name', 'x', 'ok'], ['ab', 1.5, True], ['c,d', 2000.0, False]]
```

```python
dataio.loads(b'name,x,ok\nab,1.5,true\n"c,d",2d3,false\n', 'CSV', output='records')
```
```text
= [{'name': 'ab', 'x': 1.5, 'ok': True}, {'name': 'c,d', 'x': 2000.0, 'ok': False}]
```

```python
dataio.loads(b'# t  y\n0 1.5\n1 2.5\n', 'Table', output='array', arrays='numpy')
```
```text
= [[0.  1.5]
 [1.  2.5]]
```

```python
dataio.loads(b'%%MatrixMarket matrix coordinate integer symmetric\n3 3 2\n1 1 5\n3 1 -7\n', 'MatrixMarket')
```
```text
= {'shape': (3, 3), 'rows': array([0, 2, 0]), 'cols': array([0, 0, 2]), 'values': array([ 5, -7, -7]), 'field': 'integer', 'symmetry': 'general', 'comments': []}
```

```python
dataio.loads(dataio.dumps({'a': [1, 2], 'r': Fraction(1, 3)}, 'WXF'), 'WXF')
```
```text
= {'a': [1, 2], 'r': Fraction(1, 3)}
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
| `threads` |  | `None` | JSON Lines and numeric tables: threads (default: all cores) |
| `sequence` |  | `None` | CBOR/MessagePack item sequences |
| `delimiter` |  | `None` | tables: one character (default , for CSV, tab for TSV, runs of blanks for Table; " " for blanks) |
| `quote` |  | `None` | tables: the quote character (default ") |
| `comment` |  | `None` | tables: characters starting a comment line |
| `header` |  | `None` | tables: "auto" (default) \| True \| False |
| `output` |  | `None` | tables: "rows" \| "records" \| "columns" \| "array" |
| `types` |  | `None` | tables: "auto" (inferred per column) \| "string" |
| `strict` |  | `None` | tables: quotes inside fields are errors |
| `skip_blank` |  | `None` | tables: skip blank lines (default True) |
| `skip_rows` |  | `None` | tables: lines skipped first |
| `missing` |  | `None` | tables: a cell text that means null ("NA") |
| `sparse` |  | `None` | Matrix Market: "coo" (default) \| "scipy" \| "wolfsymb" |
| `symmetric` |  | `None` | Matrix Market: "expand" (default: the whole matrix) \| "keep" (the stored triangle) |
| `mmap` |  | `None` | NPY: memory-map the file |
| `dtype` |  | `None` | Raw: the element type ("<f8") |
| `shape` |  | `None` | Raw: the shape |
| `offset` |  | `None` | Raw: bytes to skip |
| `order` |  | `None` | Raw: "C" \| "F" |

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`dataio.dumps`](dataio.dumps.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
