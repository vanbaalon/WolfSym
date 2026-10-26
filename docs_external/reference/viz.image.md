# viz.image

> `viz.image(source, lower, upper, **options)`  
> An embedded local raster (PNG, JPEG or WebP bytes or path) stretched to an extent; at most 250 KB.

*Module:* `wolfsymb.viz`

## Details

- Embed local raster bytes/file. Extents are in the node's coordinate frame.

## Examples

### Basic examples

```python
import struct, zlib
def chunk(tag, data):
    return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data))
png = (b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', 2, 2, 8, 2, 0, 0, 0))
       + chunk(b'IDAT', zlib.compress((b'\x00' + b'\xff\x00\x00' * 2) * 2)) + chunk(b'IEND', b''))  # a 2 x 2 red PNG
im = viz.image(png, (0, 0), (1, 1))
[s['kind'] for s in viz.graphics([im], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']], im.to_dict()['data'][:22]
```
```text
= (['image'], 'data:image/png;base64,')
```

## Related functions

[`viz.annotation`](viz.annotation.md) · [`viz.group`](viz.group.md) · [`viz.text`](viz.text.md) · [`viz.bezier`](viz.bezier.md) · [`viz.path`](viz.path.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
