# viz.verify_publication

> `viz.verify_publication(directory)`  
> Check a published bundle directory offline, without executing its HTML or loading a kernel.

*Module:* `wolfsymb.viz`

## Details

- Check a local export bundle, without executing its HTML or loading a kernel.

## Examples

### Basic examples

```python
import tempfile
d = tempfile.mkdtemp()
viz.plot(sin(x), x=(0, 1)).publish(d)
r = viz.verify_publication(d)
r['format'], sorted(r['files']), r['trust']
```
```text
= ('wolfviz.publication/1', ['figure.html', 'figure.json', 'figure.svg'], 'Hashes detect changes; they do not authenticate the author or prove mathematical claims.')
```

## Related functions

[`viz.unpack_data`](viz.unpack_data.md) · [`viz.with_numeric_backend`](viz.with_numeric_backend.md) · [`viz.large_heatmap`](viz.large_heatmap.md) · [`viz.wolfbook_adapter`](viz.wolfbook_adapter.md) · [`viz.large_list_plot`](viz.large_list_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
