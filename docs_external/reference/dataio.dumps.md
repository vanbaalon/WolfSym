# dataio.dumps

> `dumps(value, format='JSON', **options)`  
> encodes a value as bytes.

*Module:* `wolfsymb.dataio`

## Details

- Python values map directly; Fraction and exact WolfSymb numbers are written exactly, Decimal and RawNumber as the decimal they hold, numpy arrays as nested lists, associations as objects, other expressions as Mathematica InputForm text (or FacetIR objects with expressions='facet').

## Examples

### Basic examples

```python
dataio.dumps({'a': [1, 2.5, Fraction(1, 4)], 'b': None})
```
```text
= b'{"a":[1,2.5,0.25],"b":null}'
```

```python
dataio.dumps(Fraction(1, 3), rationals='string')
```
```text
= b'"1/3"'
```

```python
dataio.dumps({'b': 1, 'a': [1]}, indent=2, sort_keys=True).decode()
```
```text
= {
  "a": [
    1
  ],
  "b": 1
}
```

```python
dataio.dumps([1, 'x', b'\x00'], 'MessagePack')
```
```text
= b'\x93\x01\xa1x\xc4\x01\x00'
```

```python
dataio.dumps([['a', 'x'], ['b,c', 2.5]], 'CSV').decode()
```
```text
= a,x
"b,c",2.5

```

```python
dataio.dumps([[1, 0], [0, 2]], 'MatrixMarket').decode()
```
```text
= %%MatrixMarket matrix array integer general
2 2
1
0
0
2

```

```python
dataio.dumps([1, 2, 3], 'NPY')[:10]
```
```text
= b'\x93NUMPY\x01\x00v\x00'
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` |  | `'JSON'` |  |
| `indent` |  | `None` | JSON indentation (None: compact) |
| `ensure_ascii` |  | `None` | \u escapes for non-ASCII |
| `sort_keys` |  | `None` | sort object keys |
| `rationals` |  | `None` | "exact" (default) \| "string" \| "real" |
| `nonfinite` |  | `None` | "error" (default) \| "null" \| "literal" |
| `bigints` |  | `None` | "native" (default) \| "string" |
| `bytes` |  | `None` | "error" \| "base64" (JSON) |
| `expressions` |  | `None` | "text" (InputForm, default) \| "facet" \| "error" |
| `compression` |  | `None` | "gzip" \| "bz2" \| "xz" (default: from the extension) |
| `delimiter` |  | `None` | tables: one character |
| `header` |  | `None` | tables: a header row (records and columns write their keys) |
| `newline` |  | `None` | tables: line end (default \n) |
| `compressed` |  | `None` | NPZ (deflate), WXF (8C:, zlib) |
| `field` |  | `None` | Matrix Market: real \| integer \| complex \| pattern (default: from the values) |
| `symmetry` |  | `None` | Matrix Market: general (default) \| symmetric \| skew-symmetric \| hermitian |
| `comment` |  | `None` | Matrix Market: comment lines |
| `pack` |  | `None` | WXF: lists of numbers as packed arrays (default True) |
| `dtype` |  | `None` | Raw: the element type |

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`dataio.loads`](dataio.loads.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
