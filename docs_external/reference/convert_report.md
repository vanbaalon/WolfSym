# convert_report

> `convert_report(text, source='', isolate=False, mode='strict')`  
> converts without evaluation and returns a structured compatibility report.

*Module:* `wolfsymb.convert`

## Details

- Retains original source, input trees, cell ranges, statement ordinals and diagnostics.
- Supported means a conversion contract exists, not that the result was computed or validated.
- Strict conversion rejects unsupported recognized System heads and mathematical options. Inert conversion always refuses execution.
- The System inventory covers the downloaded corpus plus explicitly identified heads; it is not an exhaustive Wolfram symbol database.
- CLI: wolfsymb convert --report [--inert] file.m; unsupported input exits 1.

## Examples

### Basic examples

```python
from wolfsymb.convert import convert_report
r = convert_report("x //. {x->y,y->z}", source="example.m", isolate=False, mode="strict")
(r["status"], r["executed"], r["validated"])
```
```text
= ('supported', False, False)
```

### Possible issues

```python
r = convert_report("Integrate[1/x,{x,-1,1},PrincipalValue->True]", mode="inert")
(r["status"], r["executable"])
```
```text
= ('unsupported', False)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `source` | str | `''` |  |
| `isolate` | bool | `False` |  |
| `mode` | str | `'strict'` |  |

## Related functions

[`replaceRepeated`](replaceRepeated.md) · [`mathematicaCompatibility`](mathematicaCompatibility.md)

## Guides

[Mathematica compatibility](guide-mathematica-compatibility.md)
