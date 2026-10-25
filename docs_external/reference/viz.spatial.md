# viz.spatial

> `viz.spatial(geojson, *, projection='identity', values=None, value_key=None, colors='viridis', **options)`  
> Supplied GeoJSON (points, lines, polygons with holes) as a plane drawing; no tiles or geocoding.

*Module:* `wolfsymb.viz`

## Examples

### Options

```python
gj = {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'id': 'A', 'properties': {'v': 3}, 'geometry': {'type': 'Polygon', 'coordinates': [[[0, 0], [1, 0], [1, 1], [0, 0]]]}}]}
fig = viz.spatial(gj, projection='mercator', values={'A': 3}, colors='heat')
d = fig.spec.to_dict()['data_context']
(d['projection'], d['values'], d['color_scale']['colors'][0])
```
```text
= ('mercator', [3.0], '#180b30')
```

```python
gj = {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'id': 'A', 'properties': {'v': 3}, 'geometry': {'type': 'Polygon', 'coordinates': [[[0, 0], [1, 0], [1, 1], [0, 0]]]}}]}
fig = viz.spatial(gj, value_key='v')
fig.spec.to_dict()['data_context']['values']
```
```text
= [3.0]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `projection` |  | `'identity'` |  |
| `values` |  | `None` |  |
| `value_key` |  | `None` |  |
| `colors` |  | `'viridis'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
