# epsilon

> `epsilon(i, j, k, ...)`  
> the Levi-Civita symbol: +1, -1 or 0 for integer indices (counted from 0 or from 1, any distinct integers).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Signature[{i, j, k}]`. The sign of the permutation sorting the arguments, 0 if two are equal; the number of arguments is the rank. In scripts it also drives Einstein summation: `S[i] := epsilon(i, j, k) u[j] v[k]` sums over j and k, and the index range is taken from the arity of epsilon.

## Examples

### Basic examples

```ws
epsilon(0, 1, 2)
epsilon(1, 0, 2)
epsilon(0, 0, 1)
```
```text
1
-1
0
```

### Scope

```ws
epsilon(1, 2, 0, 3)
u := {1, 2, 3}
v := {4, 5, 6}
S[i] := epsilon(i, j, k) u[j] v[k]
S
```
```text
1
{-3, 6, -3}
```

## Related functions

[`signature`](signature.md) · [`delta`](delta.md) · [`levi_civita`](levi_civita.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
