# viz.VisualSpec

> `viz.VisualSpec(_json: 'str')`  
> The immutable canonical JSON value of a figure; `to_dict()` returns a copy, `to_json()` the text.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.plot(sin(x), x=(0, 1)).spec.to_json()[:40]
```
```text
= {"domain":[0.0,1.0],"height":500,"inputs
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
