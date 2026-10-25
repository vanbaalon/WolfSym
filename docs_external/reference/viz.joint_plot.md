# viz.joint_plot

> `viz.joint_plot(points, **options)`  
> A scatter plot with the two marginal histograms, as a grid document.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.joint_plot([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)])
len(fig.spec.to_dict()['panels'])
```
```text
= 3
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
