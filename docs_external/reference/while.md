# while

> `while(c, body)`  
> evaluates body repeatedly while c is true.

*Module:* `wolfsymb.script`

## Details

- Returns nothing. The condition must be decided; after 10,000,000 iterations the loop stops with an error. The body may be omitted.

## Examples

### Basic examples

```ws
n := 10
while(n > 1, n := n/2)
n
```
```text
5/8
```

### Counting

```ws
c := 0
while(c < 3, c := c + 1)
c
```
```text
3
```

## Related functions

[`do`](do.md) · [`if`](if.md)

## Guides

[Scripts: the language](guide-script-language.md)
