# table

> `table[k : a .. b](e)`  
> the list of e for k = a, a+1, ..., b.
>
> `table[k : list](e)`  
> the list of e for each element of a list.
>
> `table[i : ...](table[j : ...](e))`  
> nested tables give lists of lists.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Table[e, {k, a, b}]`; the iterator is written as a binder `[k : a .. b]` before the body. The step is 1 (use `table[k : 0 .. 4](k/4)` for other spacings); an empty range gives `{}`.
- The variable is local and is the symbol even when the name has a value. The bounds must be numbers.
- A table with a rule or equation as its body is how relations are generated for `algebra`.

## Examples

### Basic examples

```ws
table[k : 1 .. 4](k^2)
table[k : 0 .. 4](k/4)
table[k : 1 .. 0](k)
```
```text
{1, 4, 9, 16}
{0, 1/4, 1/2, 3/4, 1}
{}
```

### Scope

```ws
x := 7
table[x : 1 .. 3](x)
x
```
```text
{1, 2, 3}
7
```

### Nested and lists

```ws
table[i : 1 .. 2](table[j : 1 .. 3](i j))
table[x : {a, b, c}](f(x))
```
```text
{{1, 2, 3}, {2, 4, 6}}
{f(a), f(b), f(c)}
```

## Related functions

[`sum`](sum.md) · [`product`](product.md) · [`do`](do.md)

## Guides

[Scripts: the language](guide-script-language.md)
