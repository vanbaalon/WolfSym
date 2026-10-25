# do

> `do[k : a .. b](body)`  
> evaluates body for k = a, ..., b.
>
> `do[k : list](body)`  
> evaluates body for each element of a list.

*Module:* `wolfsymb.script`

## Details

- Returns nothing. Assignments inside the body update the nearest scope that already binds the name, so a loop accumulates into a variable defined before it (or into a `local` of an enclosing `block`). The bounds must be numbers; the step is always 1.

## Examples

### Basic examples

```ws
s := 0
do[i : 1 .. 4](s := s + i)
s
```
```text
10
```

### In a function

```ws
fact(n) := block(local(r := 1), do[k : 1 .. n](r := r k), r)
fact(5)
```
```text
120
```

```ws
acc := 0
do[x : {2, 3, 5}](acc := acc + x^2)
acc
```
```text
38
```

## Related functions

[`while`](while.md) · [`block`](block.md) · [`table`](table.md)

## Guides

[Scripts: the language](guide-script-language.md)
