# indexRange

> `indexRange(n, i, j, ...)`  
> the named indices run over 0 .. n-1 in Einstein sums.
>
> `indexRange(n)`  
> the default range for indices not otherwise determined.

*Module:* `wolfsymb.script`

## Details

- In `v[i] v[i]` a repeated index that does not appear on the left of `:=` is summed over its range, which is the length of the list it addresses unless declared. `n` may be written `0 .. n-1`; `E[i : 3] := ...` declares a range locally.

## Examples

### Basic examples

```ws
indexRange(3, i, j)
v := {1, 2, 3}
M := {{1, 0, 0}, {0, 2, 0}, {0, 0, 3}}
v[i] v[i]
M[i, i]
```
```text
14
6
```

### Defining components

```ws
v := {1, 2, 3}
w[i : 3] := v[i] v[i]
w
```
```text
{1, 4, 9}
```

## Related functions

[`at`](at.md) · [`indices`](indices.md) · [`sum`](sum.md)

## Guides

[Scripts: the language](guide-script-language.md)
