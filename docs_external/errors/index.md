# Error and message codes

Every WolfSymb error has a stable `.code` and a payload (`err.to_dict()`; `wolfsymb run --json` for scripts); `explain(code)` prints the page's summary.

## Errors

| Code | Meaning |
|---|---|
| [E_MMA_COMPAT](E_MMA_COMPAT.md) | A Mathematica calculation requests unsupported semantics; it was not silently approximated. |
| [E_REPLACE_LIMIT](E_REPLACE_LIMIT.md) | ReplaceRepeated reached a cycle or exhausted its iteration budget. |
| [E_IO_FORMAT](E_IO_FORMAT.md) | The data format is unknown, cannot be told from the file, or has no reader or writer yet. |
| [E_IO_PARSE](E_IO_PARSE.md) | The input is not valid in its data format; the error gives the line, column and byte offset. |
| [E_IO_LIMIT](E_IO_LIMIT.md) | The input exceeds a reading limit: MaxBytes, MaxDepth, MaxElements or MaxExponent. |
| [E_IO_TYPE](E_IO_TYPE.md) | A value the data format cannot hold under the chosen options; nothing is rounded or dropped silently. |
| [E_UNKNOWN](E_UNKNOWN.md) | The base code of WolfSymbError; not raised directly. |
| [E_PARSE](E_PARSE.md) | The text is not a valid expression in the requested dialect. |
| [E_DESERIALIZATION](E_DESERIALIZATION.md) | The bytes are not WolfSymb CBOR data, or exceed the size bound. |
| [E_ARITY](E_ARITY.md) | A function was called with a number of arguments it does not accept. |
| [E_USAGE](E_USAGE.md) | A Python call does not match the function's signature (unknown option, missing or extra argument). |
| [E_SCRIPT](E_SCRIPT.md) | An error found by the script interpreter (a statement it cannot evaluate). |
| [E_UNKNOWN_FUNCTION](E_UNKNOWN_FUNCTION.md) | A script calls a name that is neither a built-in nor defined, with arguments that cannot make a symbolic function (strings, lists, objects). |
| [E_DECLARATION_CONFLICT](E_DECLARATION_CONFLICT.md) | A declaration conflicts with an existing one or with the naming rules. |
| [E_ASSUMPTION](E_ASSUMPTION.md) | An invalid symbol declaration or inconsistent scoped assumption set. |
| [E_CONTEXT_MISMATCH](E_CONTEXT_MISMATCH.md) | Expressions from different contexts (characteristic, conventions) were combined. |
| [E_EXACTNESS](E_EXACTNESS.md) | A Python float or complex was given where an exact number is needed. |
| [E_DIVISION_BY_ZERO](E_DIVISION_BY_ZERO.md) | An exact division by zero. |
| [E_UNSUPPORTED_DOMAIN](E_UNSUPPORTED_DOMAIN.md) | The operation is not supported for this input or option value. |
| [E_NOT_ELEMENTARY](E_NOT_ELEMENTARY.md) | The antiderivative is proved not to be elementary (by the transcendental Risch algorithm), and no special-function answer was found or allowed. |
| [E_UNSUPPORTED_INTERCHANGE](E_UNSUPPORTED_INTERCHANGE.md) | A format or projection cannot represent the value, or is unknown. |
| [E_CONVENTION_REQUIRED](E_CONVENTION_REQUIRED.md) | A result depends on a convention that must be stated (no silent defaults, PLAN-V4 §3.6). |
| [E_NUMERICAL_PRECISION](E_NUMERICAL_PRECISION.md) | A numerical evaluation could not reach the requested accuracy, or is ill-posed. |
| [E_UNDEFINED](E_UNDEFINED.md) | The value is undefined at that point (never silently 0). |
| [E_BUDGET](E_BUDGET.md) | The base code of the budget errors; not raised directly. |
| [E_BUDGET_EXPANSION](E_BUDGET_EXPANSION.md) | An expansion would exceed its term budget; it stops before allocating. |
| [E_BUDGET_TIME](E_BUDGET_TIME.md) | A computation ran out of its time budget (cooperative checkpoints). |
| [E_BUDGET_MEMORY](E_BUDGET_MEMORY.md) | A computation would need, or already uses, more memory than its budget. |
| [E_BUDGET_NODES](E_BUDGET_NODES.md) | A result has more distinct DAG nodes than `Budget.nodes` (checked on the result). |
| [E_BRANCH_REQUIRED](E_BRANCH_REQUIRED.md) | A value off the principal sheet was asked for without a continuation path. |
| [E_PARAMETER_POLE](E_PARAMETER_POLE.md) | The function has a pole at these parameter values (e.g. 2F1 with c = 0, -1, -2, ...). |
| [E_RESONANCE](E_RESONANCE.md) | Parameters on a resonant locus: separate connection terms diverge, only their combined limit exists. |
| [E_SINGULAR_SHIFT](E_SINGULAR_SHIFT.md) | A parameter-shift step crosses a singular divisor of the contiguity operators. |
| [E_NO_STABLE_RECURRENCE](E_NO_STABLE_RECURRENCE.md) | No numerically stable direction for the parameter recurrence was found. |
| [E_NO_CERTIFIED_METHOD](E_NO_CERTIFIED_METHOD.md) | No method certifies an enclosure here. |
| [E_BOUNDARY_DATA](E_BOUNDARY_DATA.md) | Too few anchor values for the order of the recurrence or ODE. |
| [E_INTERNAL](E_INTERNAL.md) | An internal invariant failed: a bug in WolfSymb. |
| [E_ABORTED](E_ABORTED.md) | The calculation was aborted on purpose (an AbortController, `abort()` in a script, a host's stop button). A KeyboardInterrupt, not an Exception. |
| [E_CONFIRMATION_REQUIRED](E_CONFIRMATION_REQUIRED.md) | A job's budget is above the policy limit (`confirm_over_seconds`, 4 hours by default), so it was not started; `data` holds the estimate and the budget. |
| [E_PYTHON](E_PYTHON.md) | A Python exception that is not a WolfSymb error (reported with its class). |

## Messages (warnings)

Suppress with `messages.off(code)` or `with messages.quiet(code):`; Mathematica tags are accepted as aliases.

| Code | Meaning | Mathematica |
|---|---|---|
| W_SPELL | A name close to a built-in is used undefined (a symbolic function or symbol); probably a typo. | General::spell, General::spell1 |
| W_SHADOW | A definition hides a built-in function, a constant or an algebra generator. | General::shdw |
| W_SYMBOL_CAPTURE | A name used earlier as a symbol now has a value; what held the symbol keeps it. |  |
| W_LATE_BINDING | A function reads a global when called and now sees its new value. |  |
| W_RULE_SYMBOL | A rule or binder names a variable that has a value; the rule uses the symbol. |  |
| W_FAILED_DEPENDENCY | A definition uses a name whose statement failed (with --keep-going). |  |
| W_NOT_IMPORTED | An isolated definition uses a global it does not import: inside, it is a symbol. |  |
| W_DEPRECATED | A deprecated name or member; the message names the replacement. |  |
| W_CLASS_CHANGED | A loaded object's class changed since it was saved; cached members are recomputed. |  |
| W_UNVERIFIED | A result could not be checked numerically (verification skipped or inconclusive). |  |
| W_REGION | A result holds on a region only (branch choices, assumptions taken from samples). |  |
| W_IDENTIFIED | A closed form was identified numerically (integer relation found at 50 digits, re-checked to 80); it is a candidate, not a proof. |  |
| W_PRINCIPAL | An integral diverges at simple poles on the path; the result is its Cauchy principal value. | Integrate::idiv |
| W_PRECISION | A numerical value lost precision; fewer correct digits than requested. | N::meprec |
| W_HEURISTIC | A numerical value without a certified enclosure (estimate only). |  |
| W_NEAR_SINGULAR | A path or parameter lies close to a singular locus; precision was raised. |  |
| W_SCRIPT | Another interpreter diagnostic. |  |
