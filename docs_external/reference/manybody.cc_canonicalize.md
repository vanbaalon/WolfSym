# manybody.cc_canonicalize

> `cc_canonicalize(terms, occupied='ijklmn', virtual='abcdeg', external=())`  
> the canonical form of terms in f, v, t1, t2: summed indices renamed, tensor symmetries applied, equal terms merged.

*Module:* `wolfsymb.manybody`

## Details

- Use it to compare another program's equations with `cc_equations` term by term.

## Examples

### Basic examples

```python
cc_canonicalize([(1, (('v', ('k', 'l', 'c', 'd')), ('t2', ('d', 'c', 'k', 'l'))))])
```
```text
= [(Fraction(-1, 1), (('v', ('i', 'j', 'a', 'b')), ('t2', ('a', 'b', 'i', 'j'))))]
```

```python
cc_canonicalize([(1, (('v', ('i', 'j', 'a', 'b')), ('t2', ('a', 'b', 'i', 'j')))), (1, (('v', ('j', 'i', 'a', 'b')), ('t2', ('a', 'b', 'i', 'j'))))])
```
```text
= []
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `occupied` |  | `'ijklmn'` |  |
| `virtual` |  | `'abcdeg'` |  |
| `external` |  | `'()'` |  |

## Related functions

[`manybody.cc_equations`](manybody.cc_equations.md)

## Guides

[Coupled-cluster equations (Wick's theorem)](guide-manybody.md)
