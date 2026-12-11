# errors

> `wolfsymb.errors.WolfSymbError`  
> the base class of every WolfSymb error; `.code` is a stable machine code.
>
> `wolfsymb.errors.<Name>`  
> the specific error classes listed below.

*Module:* `wolfsymb.errors`

## Details

- Every error carries a stable code in `.code`, part of the versioned API: match on the class or the code, not on the message.
- Each class also derives from the closest built-in exception, so `except ZeroDivisionError`, `except ValueError` or `except TypeError` keep working.
- Budget errors carry `.partial`: a valid, possibly incompletely reduced result (for `ExpansionBudgetExceeded`, the unexpanded input; for `NodeBudgetExceeded`, the oversized result), or `None`.
- The classes:

| Class | Code | Also a | Raised when |
|---|---|---|---|
| `WolfSymbError` | `E_UNKNOWN` | `Exception` | base class of all of them |
| `ParseError` | `E_PARSE` | `ValueError` | text cannot be read (`parse`, `from_mathematica`) |
| `DeserializationError` | `E_DESERIALIZATION` | `ValueError` | malformed or oversized CBOR data |
| `ArityError` | `E_ARITY` | `TypeError` | wrong number of arguments to a head |
| `DeclarationConflictError` | `E_DECLARATION_CONFLICT` | `ValueError` | a head re-declared with another arity, an invalid or protected name |
| `AssumptionError` | `E_ASSUMPTION` | `ValueError` | unknown or contradictory symbol assumptions |
| `ContextMismatchError` | `E_CONTEXT_MISMATCH` | `ValueError` | expressions from different contexts combined |
| `ExactnessError` | `E_EXACTNESS` | `TypeError` | a float or complex (Python, FacetIR or Mathematica literal) |
| `DivisionByZeroError` | `E_DIVISION_BY_ZERO` | `ZeroDivisionError` | division by zero, `0^(-n)`, a zero divisor |
| `UnsupportedDomainError` | `E_UNSUPPORTED_DOMAIN` | `ValueError` | an operation outside the implemented domain |
| `UnsupportedInterchangeError` | `E_UNSUPPORTED_INTERCHANGE` | `ValueError` | FacetIR/Mathematica heads outside the vocabulary, unknown projections |
| `ConventionRequiredError` | `E_CONVENTION_REQUIRED` | `ValueError` | an operation needs a context convention |
| `NumericalPrecisionError` | `E_NUMERICAL_PRECISION` | `ArithmeticError` | ball arithmetic cannot reach the requested accuracy |
| `BudgetExceeded` | `E_BUDGET` | — | base of the budget errors; `.partial` holds a valid partial result or `None` |
| `ExpansionBudgetExceeded` | `E_BUDGET_EXPANSION` | `BudgetExceeded` | `expand` would exceed its term budget |
| `NodeBudgetExceeded` | `E_BUDGET_NODES` | `BudgetExceeded` | a result has more distinct DAG nodes than `Budget.nodes`; `.partial` is that result |
| `TimeBudgetExceeded` | `E_BUDGET_TIME` | `BudgetExceeded` | a `time_limit` ran out, or `interrupt_all` was called |
| `InternalError` | `E_INTERNAL` | — | a kernel invariant failed (a bug: please report it) |
- `OperationAborted` (`E_ABORTED`) is an intentional cancellation signal and derives from `KeyboardInterrupt`, not `WolfSymbError`/`Exception`. Catch it at an evaluation boundary. See [abort](abort.md).

## Examples

### Basic examples

```python
try:
    x / 0
except ws.errors.WolfSymbError as err:
    out = (type(err).__name__, err.code)
out
```
```text
= ('DivisionByZeroError', 'E_DIVISION_BY_ZERO')
```

```python
try:
    x / 0
except ZeroDivisionError:
    out = 'caught as ZeroDivisionError'
out
```
```text
= caught as ZeroDivisionError
```

### Scope

```python
{n: getattr(ws.errors, n).code for n in ws.errors.__all__ if n.endswith('Error')}
```
```text
= {'ArityError': 'E_ARITY', 'AssumptionError': 'E_ASSUMPTION', 'CompatibilityError': 'E_MMA_COMPAT', 'ConfirmationRequiredError': 'E_CONFIRMATION_REQUIRED', 'ContextMismatchError': 'E_CONTEXT_MISMATCH', 'ConventionRequiredError': 'E_CONVENTION_REQUIRED', 'DataFormatError': 'E_IO_FORMAT', 'DataLimitError': 'E_IO_LIMIT', 'DataParseError': 'E_IO_PARSE', 'DataTypeError': 'E_IO_TYPE', 'DeclarationConflictError': 'E_DECLARATION_CONFLICT', 'DeserializationError': 'E_DESERIALIZATION', 'DivisionByZeroError': 'E_DIVISION_BY_ZERO', 'ExactnessError': 'E_EXACTNESS', 'InternalError': 'E_INTERNAL', 'NonElementaryError': 'E_NOT_ELEMENTARY', 'NumericalPrecisionError': 'E_NUMERICAL_PRECISION', 'ParseError': 'E_PARSE', 'ReplacementLimitError': 'E_REPLACE_LIMIT', 'ScriptError': 'E_SCRIPT', 'UndefinedValueError': 'E_UNDEFINED', 'UnknownFunctionError': 'E_UNKNOWN_FUNCTION', 'UnsupportedDomainError': 'E_UNSUPPORTED_DOMAIN', 'UnsupportedInterchangeError': 'E_UNSUPPORTED_INTERCHANGE', 'UsageError': 'E_USAGE', 'WolfSymbError': 'E_UNKNOWN'}
```

### Applications

Dispatch on the code:


```python
def safe(fn, *args):
    try:
        return fn(*args)
    except ws.errors.WolfSymbError as err:
        return err.code
safe(parse, 'x +'), safe(number, 0.5), safe(function, 'sin', 2)
```
```text
= ('E_PARSE', 'E_EXACTNESS', 'E_DECLARATION_CONFLICT')
```

## Related functions

[`Budget`](Budget-class.md) · [`time_limit`](time_limit.md) · [`parse`](parse.md) · [`deserialize`](deserialize.md) · [`Context`](Context-class.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
