# viz.ohlc

> `viz.ohlc(rows, *, timezone='UTC', candlestick=True, **options)`  
> Open-high-low-close bars or candlesticks (1 to 128 rows (time, open, high, low, close)).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.ohlc([(0, 1, 2, 0.5, 1.5), (1, 1.5, 2.5, 1, 2)])
len(fig.spec.to_dict()['scene'])
```
```text
= 4
```

### Options

```python
fig = viz.ohlc([('2024-01-01', 1, 2, 0, 1.5)], timezone='Europe/Paris', candlestick=False)
d = fig.spec.to_dict()['data_context']
(d['kind'], d['timezone'])
```
```text
= ('OHLC', 'Europe/Paris')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `timezone` |  | `'UTC'` |  |
| `candlestick` |  | `True` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
