# bernoulliB

> `bernoulliB(n)`  
> the Bernoulli number B_n (B_1 = -1/2).
>
> `bernoulliB(n, x)`  
> the Bernoulli polynomial B_n(x), expanded.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `BernoulliB[n]` and `BernoulliB[n, x]` for integers n >= 0 (FLINT, in C++); a symbolic n stays `BernoulliB[n]`.

## Examples

### Basic examples

```ws
bernoulliB(4)
bernoulliB(1)
bernoulliB(3, t)
```
```text
-1/30
-1/2
t^3 - 3 * t^2 / 2 + t / 2
```

## Related functions

[`zeta`](zeta.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
