# lieAlgebra

> `lieAlgebra({g1, g2, ...}, (i, j) |-> bracket)`  
> the universal enveloping algebra (PBW order) of the Lie algebra with [g_i, g_j] = bracket(i, j).

*Module:* `wolfsymb.script`

## Details

- Indices start at 0; only the pairs i < j are asked and the rest follows by antisymmetry. While the bracket function runs, the generator names are plain symbols. Afterwards the names are bound to the generators, as with `algebra`, and `comm` computes in the algebra.

## Examples

### so(3)

```ws
so3 := lieAlgebra({Lx, Ly, Lz}, (i, j) |-> I sum[k : 0 .. 2](epsilon(i, j, k) part({Lx, Ly, Lz}, k + 1)))
comm(Lx, Ly)
comm(Ly, Lz)
```
```text
(I)*Lz
(I)*Lx
```

### sl(2)

```ws
sl2 := lieAlgebra({e, f, h}, (i, j) |-> part({{0, h, -2 e}, {0, 0, 2 f}, {0, 0, 0}}, i + 1, j + 1))
comm(e, f)
comm(h, e)
```
```text
h
2*e
```

## Related functions

[`lie_algebra`](lie_algebra.md) · [`algebra`](algebra.md)

## Guides

[Scripts: the language](guide-script-language.md)
