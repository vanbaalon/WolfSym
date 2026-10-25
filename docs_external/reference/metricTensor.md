# metricTensor

> `metricTensor(L)`  
> the metric tensor head g of an index space L (for abstract-index computations).

*Module:* `wolfsymb.script`

## Details

- The metric head attached to `indexSpace(name, dim)`, with two lower slots, for use in abstract-index expressions (`tensorReduce`). It does not take the component metric made by `metric(...)`; for the component matrix use `components(g)`.

## Examples

### Basic examples

```ws
L := indexSpace("L", 4)
metricTensor(L)
```
```text
TensorHead('g', ['L', 'L'])
```

### Scope

```ws
S := indexSpace("S", 2)
metricTensor(S)
delta(S)
```
```text
TensorHead('g', ['S', 'S'])
TensorHead('deltaS', ['S', 'S'])
```

## Related functions

[`delta`](delta.md) · [`components`](components.md) · [`index_space`](index_space.md) · [`tensor_head`](tensor_head.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
