# block

> `block(s1, s2, ..., result)`  
> evaluates the statements in a new local scope; the value of the last.

*Module:* `wolfsymb.script`

## Details

- Lexical scoping, as Mathematica's `Module` (not `Block`; for that see `dynamicBlock`). Names declared with `local(...)` live in the block. An assignment to another name updates the nearest scope that binds it, else the global if it is bound there, else creates a name local to the block.
- Functions defined inside a block are local to it.

## Examples

### Basic examples

```ws
g := 1
block(g := g + 1, tmp := 5, g + tmp)
g
tmp
```
```text
7
2
tmp
```

### Local names

```ws
x := 10
block(local(x := 1, y), x + 1)
x
block(local(g := 100), g := g + 1, g)
```
```text
2
10
101
```

### In a function

```ws
fact(n) := block(local(r := 1), do[k : 1 .. n](r := r k), r)
fact(5)
```
```text
120
```

## Related functions

[`local`](local.md) · [`dynamicBlock`](dynamicBlock.md) · [`do`](do.md)

## Guides

[Scripts: the language](guide-script-language.md)
