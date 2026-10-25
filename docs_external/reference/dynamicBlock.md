# dynamicBlock

> `dynamicBlock(local(x := v, y), body...)`  
> evaluates the body with the globals x, y temporarily given the values, restoring them afterwards.

*Module:* `wolfsymb.script`

## Details

- Mathematica's `Block`: dynamic scope. While the body runs, functions defined elsewhere that read the global x see v, unlike `block(local(...))`. The old bindings come back afterwards, also after an error. A name without a value becomes a symbol again for the duration. The values are evaluated first.
- The converter maps `Block` to this form.

## Examples

### Basic examples

```ws
g := 2
dynamicBlock(local(g := 7), g)
g
```
```text
7
2
```

### Dynamic versus lexical

```ws
a := 1
k(y) := y + a
dynamicBlock(local(a := 10), k(0))
block(local(a := 10), k(0))
k(0)
```
```text
10
1
1
```

## Related functions

[`block`](block.md) · [`local`](local.md)

## Guides

[Scripts: the language](guide-script-language.md)
