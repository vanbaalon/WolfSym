# metricTensor

> `metricTensor(L)`  
> the metric tensor head g of an index space L (for abstract-index computations).
>
> `metricTensor(g)`  
> the component matrix of a metric object g made by `metric(...)`.

*Module:* `wolfsymb.script`

## Details

- The metric head attached to `indexSpace(name, dim)`, with two lower slots, for use in abstract-index expressions (`tensorReduce`). Given a component metric made by `metric(...)` it returns the component matrix, the same as `components(g)`.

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

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
metricTensor(g)
```
```text
{{r^2, 0}, {0, r^2 * sin(th)^2}}
```

## Related functions

[`delta`](delta.md) · [`components`](components.md) · [`index_space`](index_space.md) · [`tensor_head`](tensor_head.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
