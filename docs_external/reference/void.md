# void

> `void(e1, e2, ...)`  
> evaluates the arguments in order and returns nothing.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `e;` (the trailing semicolon). Use it to run a loop or an assignment inside an expression without printing a result.

## Examples

### Basic examples

```ws
v := void(1 + 1)
void(q := 3, q + 1)
q
```
```text
3
```

### With a loop

```ws
cnt := 0
void(do[k : 1 .. 3](cnt := cnt + k))
cnt
```
```text
6
```

## Related functions

[`do`](do.md) · [`block`](block.md)

## Guides

[Scripts: the language](guide-script-language.md)
