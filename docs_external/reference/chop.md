# chop

> `chop(x)`  
> x, unchanged (exact arithmetic has no round-off to remove).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Chop[x]` replaces numbers of tiny magnitude by 0. Scripts compute exactly, so `chop` is the identity function, accepted (with any further arguments) so that Mathematica code ports unchanged. It does not drop small numerical coefficients of a result of `N`.

## Examples

### Basic examples

```ws
chop(x + 1/3)
chop(0)
```
```text
x + 1/3
0
```

### Scope

```ws
chop(N(pi, 5))
```
```text
3.1416
```

## Related functions

[`N`](N.md) · [`rationalize`](rationalize.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
