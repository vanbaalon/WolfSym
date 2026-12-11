# dataInfo

> `dataInfo(path, format)`  
> an association of what a file holds.

*Module:* `wolfsymb.script`

## Examples

### Basic examples

```ws
writeData("/tmp/wolfsymb_doc2.json", {1, 2, 3})
dataInfo("/tmp/wolfsymb_doc2.json")
```
```text
/tmp/wolfsymb_doc2.json
<|format -> JSON, bytes -> 7, compression -> None, kind -> list, length -> 3|>
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`readData`](readData.md) · [`dataio.info`](dataio.info.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
