# timed

> `timed(e)`  
> {seconds, value of e} (wall-clock).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `AbsoluteTiming[expr]` and `Timing[expr]` (both measure wall-clock time here). The seconds are an exact rational to the microsecond.

## Examples

### Basic examples

```ws
last(timed(1 + 1))
length(timed(x))
```
```text
2
2
```

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
