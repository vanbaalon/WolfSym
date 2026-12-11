# dataio.info

> `info(path, format=None)`  
> what a file holds: format, bytes, compression, kind, length or records, keys.

*Module:* `wolfsymb.dataio`

## Examples

### Basic examples

```python
p = os.path.join(tmp, 'c.json'); open(p, 'w').write('{"a": 1, "b": [1, 2]}')
```
```text
= 21
```

```python
dataio.info(p)
```
```text
= {'format': 'JSON', 'bytes': 21, 'compression': None, 'kind': 'object', 'length': 2, 'keys': ['a', 'b']}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `format` |  | `None` |  |

## Errors

- `E_IO_FORMAT`: unknown or undetectable format
- `E_IO_PARSE`: malformed input (line, column, offset)
- `E_IO_LIMIT`: a reading limit is exceeded
- `E_IO_TYPE`: a value the format cannot hold as asked

## Related functions

[`dataio.read`](dataio.read.md) · [`dataInfo`](dataInfo.md)

## Guides

[Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF](guide-data-io.md)
