# parseData

> `parseData(text, format, options)`  
> the data in a string.

*Module:* `wolfsymb.script`

## Examples

### Basic examples

```ws
parseData("{\"a\": 0.1, \"b\": [1, null]}", "RawJSON")
```
```text
<|a -> 1/10, b -> {1, None}|>
```

```ws
parseData("[0.1]", "JSON", "Numbers" -> "Machine")
```
```text
{0.1}
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`formatData`](formatData.md) · [`readData`](readData.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
