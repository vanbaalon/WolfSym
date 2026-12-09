# eta.zeta_stats

> `eta.zeta_stats()`  
> the counters of the MZV/η layer: words reduced, table loads (lazy), builds and their seconds, refusals by code, η requests, self-checks, the weight cap and the build policy.
>
> `eta.zeta_stats_reset()`  
> clears the counters.

*Module:* `wolfsymb.eta`

## Details

- Nothing falls back silently to another backend: a refusal is an error with a code (E_ETA_WEIGHT, E_ETA_TABLES, E_ETA_DIVERGENT, E_ETA_POLE, E_ETA_DEPTH) and is counted here.

## Examples

### Basic examples

```python
sorted(zeta_stats())[:4]
```
```text
= ['build_in_progress_weight', 'eta_laurent_requests', 'eta_series_requests', 'euler_weight_loaded']
```

## Related functions

[`eta.zeta_max_weight`](eta.zeta_max_weight.md) · [`eta.set_zeta_table_builds`](eta.set_zeta_table_builds.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
