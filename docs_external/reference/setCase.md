# setCase

> `setCase(f(a, b), value)`  
> defines f at the evaluated arguments (a, b) to be value.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `f[a] = value` with non-pattern arguments. The arguments are evaluated, unlike `f(0) := v` where they are literal. The value is evaluated once; it returns the value.
- The new clause takes precedence and the function's memo is cleared.

## Examples

### Basic examples

```ws
fib(0) := 0
fib(1) := 1
fib(n) := fib(n - 1) + fib(n - 2)
fib(10)
setCase(fib(10), 0)
fib(10)
fib(11)
```
```text
55
0
34
```

### Computed arguments

```ws
k := 3
f(n) := n^2
setCase(f(k + 1), 99)
f(4)
f(5)
```
```text
99
25
```

## Related functions

[`operators`](operators.md) · [`setPart`](setPart.md)

## Guides

[Scripts: the language](guide-script-language.md)
