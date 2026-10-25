# N

> `N(e)`  
> e as a certified numerical enclosure with 20 digits (symbolic parts stay exact).
>
> `N(e, digits)`  
> the same with the given number of digits.
>
> `N({e1, e2, ...}, digits)`  
> N applied to each element of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `N[e, digits]`. A number or constant expression without free symbols is evaluated by interval arithmetic (a ball), and the result prints with the requested digits.
- An expression that still contains symbols is returned unchanged (`N(x + pi)` is `pi + x`); there is no partial numerical evaluation of the constant parts, unlike Mathematica.
- Lists are mapped. The default precision is 20 digits, not machine precision.

## Examples

### Basic examples

```ws
N(pi)
N(sqrt(2), 40)
```
```text
3.1415926535897932385
1.414213562373095048801688724209698078570
```

### Scope

```ws
N(1/3, 10)
N({pi, 1/3}, 8)
N(x + pi)
```
```text
0.3333333333
{3.1415927, 0.33333333}
pi + x
```

## Related functions

[`rational`](rational.md) · [`evaluate`](evaluate.md) · [`pi`](pi.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
