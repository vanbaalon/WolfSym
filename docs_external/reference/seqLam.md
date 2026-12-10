# seqLam

> `seqLam(body)`  
> a pure function of any number of arguments: slotSeq is their list, s1, s2, ... the single arguments.

*Module:* `wolfsymb.script`

## Details

- The converter writes Mathematica's `f[{##}] &` as `seqLam(f(slotSeq))`; `{a, ##}` becomes a join and `f[##]` an application to the list.

## Examples

### Basic examples

```ws
g := seqLam(total(slotSeq))
g(1, 2, 3)
array(seqLam(slotSeq), {2, 2})
```
```text
6
{{{1, 1}, {1, 2}}, {{2, 1}, {2, 2}}}
```

## Related functions

[`array`](array.md) · [`apply`](apply.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
