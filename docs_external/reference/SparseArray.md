# SparseArray

> `SparseArray(entries, shape)`  
> an immutable zero-default exact sparse array.
>
> `SparseArray(entries, shape, max_entries=n)`  
> allows at most n input entries (default MAX_SPARSE_ENTRIES = 50000000).
>
> `s.normal(max_elements=100000)`  
> bounded conversion to nested lists.
>
> `s.to_json(); SparseArray.from_json(data)`  
> versioned lossless exact sparse serialization.

*Module:* `wolfsymb`

## Details

- entries is a mapping or ordered pairs of (index tuple, value). The first duplicate wins, even when its value is zero. Explicit zeros are omitted from storage.
- Python uses zero-based tuples. Script sparseArray({{1,2}->3}, {2,3}) and converted SparseArray use one-based explicit index rules. Explicit dimensions and a zero default are required; patterns, delayed rules and implicit dimensions are unsupported.
- At most 32 axes, 100000 positions per axis and 200000 distinct explicit positions. normal bounds total allocated list slots, including empty sublists, not only scalar entries.
- to_json uses wolfsymb-sparse/1 with shape and zero-based entries; values are hex-encoded existing expression serialization. It preserves symbol contexts and assumptions. Bridge output is public SparseArray[explicitRules,shape,0].

## Examples

### Basic examples

```python
s = SparseArray({(0,1):3}, (2,3))
s.normal(max_elements=100)
```
```text
= [[0, 3, 0], [0, 0, 0]]
```

```python
SparseArray.from_json(s.to_json()).normal()
```
```text
= [[0, 3, 0], [0, 0, 0]]
```

```python
SparseArray({(0,1):3}, (2,3), max_entries=10).normal()
```
```text
= [[0, 3, 0], [0, 0, 0]]
```

```ws
s := sparseArray({{1,2}->3, {1,2}->9}, {2,3})
normal(s)
dimensions(s)
part(s,1,2)
```
```text
{{0, 3, 0}, {0, 0, 0}}
{2, 3}
3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_entries` |  | `None` | ``max_entries`` (default MAX_SPARSE_ENTRIES) bounds the number of input entries. |

## Errors

- `E_UNSUPPORTED_DOMAIN`: invalid shape, entry type, index or allocation budget

## Related functions

[`matrix_dot`](matrix_dot.md) · [`coefficient_arrays`](coefficient_arrays.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
