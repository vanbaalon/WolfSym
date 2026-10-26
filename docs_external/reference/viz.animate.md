# viz.animate

> `viz.animate(parameter, seconds=4, loop=True)`  
> a parameter sweep, started by the viewer's Play button.

*Module:* `wolfsymb.viz`

## Details

- Numeric ranges are swept linearly; discrete selectors step through their choices. Playback starts only on the user's request and waits for the previous frame to render, skipping frames when it is heavy. Pass it to `fig.interact(animation=...)`.

## Examples

### Basic examples

```python
viz.animate(a, seconds=2)
```
```text
= Animation(parameter=a, seconds=2.0, loop=True)
```

### Options

```python
viz.animate(a, seconds=2, loop=False)
```
```text
= Animation(parameter=a, seconds=2.0, loop=False)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `seconds` |  | `4` | duration of one sweep of the parameter range, in seconds |
| `loop` |  | `True` | restart the sweep at the end (False: stop) |

## Related functions

[`slider`](slider.md) · [`viz.selector`](viz.selector.md) · [`explore`](explore.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
