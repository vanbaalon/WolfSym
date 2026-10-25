# indices

> `indices(L, a, b, c)`  
> binds the names to index labels of the index space L.

*Module:* `wolfsymb.script`

## Details

- `L := indexSpace("L", 4)` makes the space; the labels are used in tensor expressions such as `g(a, -a)` (a minus sign lowers the index). See `tensorReduce` for contraction.

## Examples

### Basic examples

```ws
L := indexSpace("L", 4)
indices(L, a, b, c)
g := metricTensor(L)
tensorReduce(g(a, -a))
tensorReduce(g(a, b) g(-b, c))
```
```text
(4)
g(a, c)
```

### Symmetric tensor

```ws
L := indexSpace("L", 3)
indices(L, a, b)
h := tensorHead("h", {L, L}, symmetric(2))
tensorReduce(h(a, b) - h(b, a))
```
```text
0
```

## Related functions

[`index_space`](index_space.md) · [`indexRange`](indexRange.md)

## Guides

[Scripts: the language](guide-script-language.md)
