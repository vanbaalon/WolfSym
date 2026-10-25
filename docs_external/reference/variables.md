# variables

> `variables(e)`  
> the list of free symbols of e, sorted by name.
>
> `variables({e1, e2, ...})`  
> the symbols of all the expressions of a list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Variables[e]`. Function applications such as sin(z) contribute their argument symbols; constants like `pi` are not variables. The order is alphabetical, as in Mathematica.

## Examples

### Basic examples

```ws
variables(x^2 y + sin(z))
```
```text
{x, y, z}
```

### Scope

```ws
variables({x + y, z})
variables(pi + 2)
```
```text
{x, y, z}
{}
```

## Related functions

[`free_symbols`](free_symbols.md) · [`coefficientList`](coefficientList.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
