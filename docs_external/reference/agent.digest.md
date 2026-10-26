# agent.digest

> `digest()`  
> the compact agent digest (`llms.txt`): one line per function, grouped by guide, under 40 KB; CLI: `wolfsymb digest [-o FILE]`.

*Module:* `wolfsymb.agent`

## Details

- Each line is `signature — summary`, grouped by the reference guides, with a short header on how to get full cards (`wolfsymb help NAME --json`, the MCP `spec` tool) and on the error payload.
- Not to be confused with `wolfsymb.digest(e)`, the stable hash of an expression.
- `tools/build_reference.py` writes it to docs_external/llms.txt.

## Examples

### Basic examples

```python
from wolfsymb.agent import digest as api_digest
text = api_digest()
len(text.encode()) < 40_000, text.splitlines()[0]
```
```text
= (True, '# WolfSymb')
```

### Options

```python
len(api_digest(limit=20_000).encode()) < 20_000
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `limit` | int | `40000` | Always shorter than ``limit`` bytes. |

## Related functions

[`agent.describe_api`](agent.describe_api.md) · [`digest`](digest.md) · [`help`](help.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
