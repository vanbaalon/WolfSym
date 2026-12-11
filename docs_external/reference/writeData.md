# writeData

> `writeData(path, value, format, options)`  
> writes a file; the path.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Export[file, expr]` and `Export[file, expr, fmt]`. Lists of rules and associations are written as objects. Options: `"Compact"` -> False (indented JSON), `"Indent"`, `"SortKeys"`, `"EnsureASCII"`, `"Rationals"` -> `"Exact"` | `"Real"` | `"String"`, `"NonFinite"`, `"BigIntegers"`, `"Bytes"`, `"Expressions"`, `"Compression"`.

## Examples

### Basic examples

```ws
writeData("/tmp/wolfsymb_doc.cbor", {1/3, 10^30})
readData("/tmp/wolfsymb_doc.cbor")
```
```text
/tmp/wolfsymb_doc.cbor
{1/3, 1000000000000000000000000000000}
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`readData`](readData.md) · [`formatData`](formatData.md) · [`dataio.write`](dataio.write.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
