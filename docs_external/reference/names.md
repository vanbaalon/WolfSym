# names

> `names(pattern="*")`  
> the function names matching a glob pattern (`*`, `?`), case-insensitive, aliases included.

*Module:* `wolfsymb`

## Details

- Matches the names of the reference records and their WolfSymb-style aliases (script names and siblings such as `besselY`), case-insensitively; `*` matches any run of characters and `?` one character. The result is sorted.
- Mathematica names (`Integrate`) resolve in `help` and `info` but are not listed by `names`, so the list contains each WolfSymb spelling once.
- Module functions are listed with their module (`hypergeom.hyper_plan`, `polylog.hpl`).
- REPL: `?*pattern*`; CLI: `wolfsymb help '*pattern*'`.

## Examples

### Basic examples

```python
names('elliptic*')
```
```text
= ['elliptic.definite', 'elliptic.GR', 'elliptic.to_carlson', 'elliptic_theta', 'ellipticE', 'ellipticF', 'ellipticK', 'ellipticPi', 'ellipticTheta']
```

```python
names('*sqrt*')
```
```text
= ['sqrt', 'sqrtDet']
```

### Scope

```python
names('hypergeom.hyper_s*')
```
```text
= ['hypergeom.hyper_shift_evaluate', 'hypergeom.hyper_shift_recurrence', 'hypergeom.hyper_shift_reduce']
```

```python
names('carlsonR?')
```
```text
= ['carlsonRC', 'carlsonRD', 'carlsonRF', 'carlsonRG', 'carlsonRJ']
```

### Options

```python
names(pattern='*Series*')
```
```text
= ['appell_series', 'canvasSeries', 'eta.EtaSeries', 'GradedSeries', 'harmonic_sums.ssum_series', 'hpl_algebra.series', 'hpl_algebra.sv_series', 'hyper_parameter_series', 'hypergeom.horn_series', 'hypergeom.HornSeries', 'hypergeom.hyper_formal_series', 'inverse_series', 'linearSystemSeries', 'pfq_directional_series', 'QuotientRing.series', 'Series', 'series', 'Series.coefficient', 'Series.diff', 'Series.inverse', 'Series.map_coefficients', 'Series.terms', 'Series.to_text', 'Series.truncate', 'series_coefficient', 'series_weighted', 'seriesCoefficient', 'seriesCoefficientAt', 'SeriesSum', 'ssum_series', 'viz.time_series']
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
| `pattern` | str | `'*'` | Glob pattern matched case-insensitively against function names and their WolfSymb aliases: '*' matches any run of characters, '?' one character; the default '*' lists every name. |

## Related functions

[`help`](help.md) · [`search`](search.md) · [`info`](info.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
