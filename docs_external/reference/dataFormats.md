# dataFormats

> `dataFormats()`  
> the registered formats, each an association.

*Module:* `wolfsymb.script`

## Examples

### Basic examples

```ws
map(f |-> f("name"), dataFormats())
```
```text
{JSON, JSONLines, CBOR, MessagePack}
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`readData`](readData.md) · [`dataio.formats`](dataio.formats.md)

## Guides

[Data import and export: JSON, JSON Lines, CBOR, MessagePack](guide-data-io.md)
