# gammaTrace

> `gammaTrace(slots, "Momenta" -> list(...), "Dimension" -> D, "Gamma5Scheme" -> "NDR")`  
> the trace of Dirac matrices in a script.

*Module:* `wolfsymb.script`

## Details

- The options are those of `dirac.gamma_trace`; also "TraceNormalization".

## Examples

### Basic examples

```ws
gammaTrace(list("mu", "p", "mu", "q"), "Momenta" -> list("p", "q"))
```
```text
8 * Pair(p, q) - 4 * D * Pair(p, q)
```

## Related functions

[`dirac.gamma_trace`](dirac.gamma_trace.md)

## Guides

[Dirac traces in D dimensions](guide-dirac.md)
