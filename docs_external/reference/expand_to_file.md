# expand_to_file

> `expand_to_file(e, path, memory='1GB', format='text')`  
> expands e into a file, one term per line, holding at most about `memory` of terms in memory; returns the counts (terms, runs, spilled_terms, peak_bytes, atoms).

*Module:* `wolfsymb`

## Details

- For expansions larger than memory (FORM's sort files). Terms are collected in a hash table; past the limit they are sorted and written to a run file next to `path` (or in `spill_dir`), and the runs are merged, equal monomials added, into the output. The run files are removed afterwards.
- `format`: `"text"` (FacetIR surface) or `"mathematica"` (InputForm). The lines are in the stream's monomial order, not canonical order; `load_terms(path)` reads them back as one expression.
- The last multiplication of `e` (or each term of a top-level sum) is the streamed one; its factors are expanded in memory first. The limit counts term storage; the process uses somewhat more (10⁷ terms with a 256 MB limit: 25 s, 574 MB peak, a 330 MB file).

## Examples

### Basic examples

```python
r = expand_to_file((x + y + 1)**12 * (x - y), path, memory='1KB')
r['terms'], r['runs']
```
```text
= (98, 3)
```

```python
load_terms(path) == expand((x + y + 1)**12 * (x - y))
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `memory` |  | `'1GB'` | Expand ``expr`` into a file, one term per line, holding at most about ``memory`` of result terms in memory (term streams with spilling to disk; open-items plan A4). |
| `format` | str | `'text'` | ``format``: "text" (FacetIR surface) or "mathematica" (InputForm). |
| `spill_dir` |  | `None` |  |

## Related functions

[`expand`](expand.md) · [`load_terms`](load_terms.md) · [`terms`](terms.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
