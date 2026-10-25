# chop

> `chop(x)`  
> x with numerically tiny real and imaginary parts replaced by 0.
>
> `chop(x, tol)`  
> the same with tolerance tol (default 10^-10).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Chop[x]` and `Chop[x, tol]`. The real and the imaginary part of an approximate number (a numerical ball from `N`) whose magnitude is below tol become 0. Exact values are never changed, including exact tiny numbers such as 10^-20; lists are threaded.
- Arithmetic of a ball with an exact number may give back an exact rational, which `chop` then leaves alone: apply `chop` to the direct result of `N`.

## Examples

### Basic examples

```ws
chop(N(exp(-40) + I))
chop(N(exp(-40)))
```
```text
0 + 1.0000000000000000000*I
0
```

### Scope

```ws
chop({N(exp(-40)), 1, N(exp(-5))})
chop(N(exp(-40) + I), 10^-20)
chop(x + 1/3)
```
```text
{0, 1, 0.0067379469990854670966}
4.2483542552915889953e-18 + 1.0000000000000000000*I
x + 1/3
```

## Related functions

[`N`](N.md) · [`rationalize`](rationalize.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
