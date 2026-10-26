# messages

> `messages.off(code, ...)`  
> suppresses these messages from now on (codes `W_*` or Mathematica tags).
>
> `messages.on(code, ...)`  
> shows them again.
>
> `with messages.quiet(code, ...): ...`  
> suppresses them inside the block (all messages without arguments).
>
> `with messages.collect() as seen: ...`  
> collects the messages raised inside the block as `WolfSymbWarning` objects instead of warning.

*Module:* `wolfsymb.messages`

## Details

- A message is a `WolfSymbWarning` (a `UserWarning`) with `.code`, `.text`, `.where`, `.data` and `.to_dict()` (the payload `{code, message, where, data}`). It reports something the result depends on without being an error: a principal value, a numerically identified closed form, a heuristic value, a likely typo.
- Without a collector a message goes to Python's `warnings` module, so `warnings.filterwarnings` and pytest's `-W` apply. Scripts collect the messages per statement and print each once with its code (`warning: file:line: W_SPELL: ...`); `wolfsymb run --json` puts them in the statement records.
- Codes are plain (`W_SPELL`); Mathematica tags are accepted as aliases (`General::spell1`, `Integrate::idiv`, `N::meprec`). `explain(code)` gives the meaning. The table of codes is in [the error and message codes](../errors/index.md).
- `messages.MESSAGES` maps each code to (meaning, Mathematica tags); `messages.resolve(tag)` gives the plain code and raises `KeyError` for unknown codes.
- `off` is global to the process; `quiet` is scoped and nests.

## Examples

### Basic examples

```python
sorted(messages.MESSAGES)[:6]
```
```text
= ['W_CLASS_CHANGED', 'W_DEPRECATED', 'W_FAILED_DEPENDENCY', 'W_HEURISTIC', 'W_IDENTIFIED', 'W_LATE_BINDING']
```

```python
with messages.collect() as seen:
    integrate(cos(symbol('t'))/(symbol('t') - 1), symbol('t'), -oo, oo)
[m.code for m in seen]
```
```text
= ['W_PRINCIPAL']
```

### Scope

```python
messages.resolve('General::spell1'), messages.resolve('Integrate::idiv')
```
```text
= ('W_SPELL', 'W_PRINCIPAL')
```

```python
import warnings
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter('always')
    with messages.quiet('W_PRINCIPAL'):
        integrate(cos(symbol('t'))/(symbol('t') - 1), symbol('t'), -oo, oo)
[str(w.message) for w in caught]
```
```text
= []
```

```python
messages.off('W_SPELL'); messages.is_on('W_SPELL')
```
```text
= False
```

```python
messages.on('W_SPELL'); messages.is_on('W_SPELL')
```
```text
= True
```

### Properties and relations

```python
print(explain('W_IDENTIFIED'))
```
```text
W_IDENTIFIED: message
A closed form was identified numerically (integer relation found at 50 digits, re-checked to 80); it is a candidate, not a proof.
Suppress: messages.off("W_IDENTIFIED") or quiet("W_IDENTIFIED").
```

## Related functions

[`explain`](explain.md) · [`errors`](errors.md) · [`help`](help.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
