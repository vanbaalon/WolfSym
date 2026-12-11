# formatData

> `formatData(value, format, options)`  
> the data as a string (binary formats: one character per byte, as ExportString).

*Module:* `wolfsymb.script`

## Examples

### Basic examples

```ws
formatData({"a" -> 1, "b" -> {1/4, true}}, "JSON")
```
```text
{"a":1,"b":[0.25,true]}
```

```ws
formatData(1/3, "JSON", "Rationals" -> "String")
```
```text
"1/3"
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`parseData`](parseData.md) · [`writeData`](writeData.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
