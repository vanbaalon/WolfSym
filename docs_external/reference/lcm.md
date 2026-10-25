# lcm

> `lcm(a, b, ...)`  
> the least common multiple of integers.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `LCM[a, b, ...]`. Arguments must be explicit integers; the result is non-negative and 0 if any argument is 0.

## Examples

### Basic examples

```ws
lcm(4, 6)
lcm(4, 6, 10)
```
```text
12
60
```

### Scope

```ws
lcm(3, 0)
gcd(12, 18) lcm(12, 18) = 12 18
```
```text
0
216 = 216
```

## Related functions

[`gcd`](gcd.md) · [`mod`](mod.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
