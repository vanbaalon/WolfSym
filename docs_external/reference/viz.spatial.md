# viz.spatial

> `viz.spatial(geojson, *, projection='identity', values=None, value_key=None, colors='viridis', **options)`  
> Supplied GeoJSON (points, lines, polygons with holes) as a plane drawing; no tiles or geocoding.

*Module:* `wolfsymb.viz`

## Details

- Supplied GeoJSON only; retains polygon holes using even-odd compound paths.
- Antimeridian-crossing lines are split; polygon rings must be pre-split at that seam to avoid implying a global polygon topology repair.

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
| `projection` |  | `'identity'` | "identity", "equirectangular" or "mercator" (Web Mercator) |
| `values` |  | `None` | mapping feature id -> number for the color scale |
| `value_key` |  | `None` | property of each feature read as its value when `values` is not given |
| `colors` |  | `'viridis'` | a palette name ("viridis", "diverging", "gray", "heat", "phase") or a list of colors |

## Related functions

[`viz.project`](viz.project.md) · [`viz.choropleth`](viz.choropleth.md) · [`viz.chord`](viz.chord.md) · [`viz.sankey`](viz.sankey.md) · [`viz.dendrogram`](viz.dendrogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
