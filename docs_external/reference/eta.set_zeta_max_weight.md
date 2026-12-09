# eta.set_zeta_max_weight

> `eta.set_zeta_max_weight(w)`  
> raises or lowers the weight cap (2 ≤ w ≤ 30). Weights above the cached tables need a build: `wolfsymb zeta-tables build w`.

*Module:* `wolfsymb.eta`

## Details

- Table sizes grow about 2.8× per weight: weight 18 is 100 MB of text, 19 about 280 MB and 20 about 780 MB (about 5× smaller with zstd). Tables are loaded lazily and memory-mapped.

## Examples

### Basic examples

```python
set_zeta_max_weight(20)
zeta_max_weight()
```
```text
= 20
```

## Related functions

[`eta.zeta_max_weight`](eta.zeta_max_weight.md) · [`eta.zeta_tables_cached`](eta.zeta_tables_cached.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
