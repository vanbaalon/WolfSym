# dataio.write

> `write(path, value, format=None, **options)`  
> writes a file (format from the extension unless given; compressed by a .gz/.bz2/.xz extension); the path.

*Module:* `wolfsymb.dataio`

## Examples

### Basic examples

```python
p = dataio.write(os.path.join(tmp, 'b.cbor.gz'), {'q': Fraction(1, 3), 'n': 10**30})
```

```python
dataio.read(p)
```
```text
= {'q': Fraction(1, 3), 'n': 1000000000000000000000000000000}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` |  | `None` | Write a file; the format from `format` or the extension, compressed by a .gz/.bz2/.xz extension (or compression="gzip"\|"bz2"\|"xz"). |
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

[`dataio.read`](dataio.read.md) · [`writeData`](writeData.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
