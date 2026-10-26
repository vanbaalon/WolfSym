# viz.choropleth

> `viz.choropleth(geojson, values=None, *, value_key=None, **options)`  
> Spatial polygons colored by values keyed by feature id or by a property name.

*Module:* `wolfsymb.viz`

## Details

- `viz.spatial` with a color scale: give `values` (feature id -> number) or `value_key` (a feature property); the options of `viz.spatial` apply.

## Examples

### Options

```python
gj = {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'id': 'A', 'properties': {'v': 3}, 'geometry': {'type': 'Polygon', 'coordinates': [[[0, 0], [1, 0], [1, 1], [0, 0]]]}}]}
fig = viz.choropleth(gj, values={'A': 1})
fig.spec.to_dict()['data_context']['values']
```
```text
= [1.0]
```

```python
gj = {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'id': 'A', 'properties': {'v': 3}, 'geometry': {'type': 'Polygon', 'coordinates': [[[0, 0], [1, 0], [1, 1], [0, 0]]]}}]}
fig = viz.choropleth(gj, value_key='v')
fig.spec.to_dict()['data_context']['values']
```
```text
= [3.0]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `values` |  | `None` | mapping feature id -> number for the color scale (give this or value_key) |
| `value_key` |  | `None` | property of each feature read as its value when `values` is not given |

## Related functions

[`viz.spatial`](viz.spatial.md) · [`viz.project`](viz.project.md) · [`viz.chord`](viz.chord.md) · [`viz.sankey`](viz.sankey.md) · [`viz.dendrogram`](viz.dendrogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
