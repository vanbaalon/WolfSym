# delta

> `delta(i, j)`  
> the Kronecker delta of two integers: 1 if equal, else 0.
>
> `delta(L)`  
> for an index space L, its Kronecker delta tensor head.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `KroneckerDelta[i, j]`. With integer arguments the value is immediate; with an `indexSpace`, the head to use in abstract-index expressions.

## Examples

### Basic examples

```ws
delta(1, 1)
delta(1, 2)
```
```text
1
0
```

### Scope

```ws
L := indexSpace("L", 4)
delta(L)
```
```text
TensorHead('deltaL', ['L', 'L'])
```

## Related functions

[`epsilon`](epsilon.md) · [`index_space`](index_space.md) · [`metricTensor`](metricTensor.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
