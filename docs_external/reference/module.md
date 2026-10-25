# module

> `module("file.ws")`  
> runs another script and returns its exports as a namespace.

*Module:* `wolfsymb.script`

## Details

- `mech := module("mech.ws")`, then `mech::T(v)`, `mech::m`. The file runs once per importing run, in its own interpreter: its top-level names never leak into the importer, and its checks must pass. Exported functions bring the values they depend on out of sight (as isolated definitions). Paths are relative to the importing file (else the working directory); circular imports are errors. Symbols are shared: `x` in the module is the importer's `x`.
- By default every top-level name is exported; `export(...)` in the module restricts them. `members(mech)` lists the exports. Not Mathematica's `Module` (for that see `block`).

## Examples

### Basic examples

```ws
mech := module("mech.ws")
mech::T(3)
mech::m
members(mech)
```
```text
9
2
{T, helper, m}
```

### Not leaking

```ws
mech := module("mech.ws")
m
helper
```
```text
m
helper
```

## Related functions

[`import`](import.md) · [`export`](export.md) · [`block`](block.md)

## Guides

[Scripts: the language](guide-script-language.md)
