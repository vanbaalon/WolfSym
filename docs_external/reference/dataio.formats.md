# dataio.formats

> `formats()`  
> the registered formats with their names, extensions, specifications and capabilities.

*Module:* `wolfsymb.dataio`

## Examples

### Basic examples

```python
[f['name'] for f in dataio.formats()]
```
```text
= ['JSON', 'JSONLines', 'CBOR', 'MessagePack']
```

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`dataFormats`](dataFormats.md)

## Guides

[Data import and export: JSON, JSON Lines, CBOR, MessagePack](guide-data-io.md)
