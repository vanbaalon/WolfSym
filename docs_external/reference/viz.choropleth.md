# viz.choropleth

> `viz.choropleth(geojson, values=None, *, value_key=None, **options)`  
> Spatial polygons colored by values keyed by feature id or by a property name.

*Module:* `wolfsymb.viz`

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
| `values` |  | `None` |  |
| `value_key` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
