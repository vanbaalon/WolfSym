# agent.describe_api

> `describe_api()`  
> the machine-readable API index (schema `wolfsymb-api/1`) as a dict; CLI: `wolfsymb describe-api [-o api.json]`.

*Module:* `wolfsymb.agent`

## Details

- Keys: `schema` ("wolfsymb-api/1"), `version`, `functions` (every reference record with `parameters`, a JSON Schema of its arguments and options, its `surfaces` `python`/`script`, usage, examples, error codes, aliases, status and trust), `guides`, `script` (the builtin table), `errors` (the error registry with classes), `messages` (the warning codes), `error_payload` (the fields of an error payload) and `introspection` (`describe`, `stats`, `poly_info`, `domain_info`: how to inspect values without printing them).
- Generated from the same records as `help` and the reference pages (`_help.json`), so it never disagrees with them.
- See [WolfSymb for AI agents](../agents.md) for the digest, the MCP server and the recovery pattern.

## Examples

### Basic examples

```python
from wolfsymb.agent import describe_api
api = describe_api()
api['schema'], len(api['functions']) > 400
```
```text
= ('wolfsymb-api/1', True)
```

```python
sorted(api['functions']['integrate'])[:8]
```
```text
= ['aliases', 'category', 'conventions', 'details', 'errors', 'examples', 'numerics', 'parameters']
```

## Related functions

[`agent.digest`](agent.digest.md) · [`help`](help.md) · [`info`](info.md) · [`capabilities`](capabilities.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
