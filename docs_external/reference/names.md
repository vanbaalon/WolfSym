# names

> `names(pattern="*")`  
> the function names matching a glob pattern (`*`, `?`), case-insensitive, aliases included.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
names('elliptic*')
```
```text
= ['elliptic.definite', 'elliptic.GR', 'elliptic.to_carlson', 'ellipticE', 'ellipticF', 'ellipticK', 'ellipticPi']
```

```python
names('*sqrt*')
```
```text
= ['sqrt', 'sqrtDet']
```

### Options

```python
names(pattern='*Series*')
```
```text
= ['GradedSeries', 'hypergeom.horn_series', 'hypergeom.HornSeries', 'inverse_series', 'QuotientRing.series', 'Series', 'series', 'Series.coefficient', 'Series.diff', 'Series.inverse', 'Series.map_coefficients', 'Series.terms', 'Series.to_text', 'Series.truncate', 'series_weighted', 'seriesCoefficient', 'SeriesSum', 'viz.time_series']
```

### Scripts

```ws
names("series")
```
```text
{series, Series}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `pattern` | str | `'*'` |  |

## Related functions

[`help`](help.md) · [`search`](search.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
