"""WolfSymb error taxonomy (PLAN-V4 §3.9).

Ordinary errors derive from WolfSymbError and carry a stable machine code in
``.code`` (part of the versioned API). OperationAborted is a KeyboardInterrupt
signal, intentionally outside Exception. Ordinary classes also derive from the closest
built-in exception, so ``except ZeroDivisionError`` keeps working.
"""


class WolfSymbError(Exception):
    """Base class of all WolfSymb errors.

    Besides the message and ``.code``, an error may carry a structured payload (plan-help §4):
    ``where`` (function, argument, file, line, column, statement), ``hint`` (what to do, generated from
    the function's spec), ``did_you_mean`` (nearest names) and ``data``. ``to_dict()`` is the payload
    the CLI (``--json``), scripts and agents report; ``doc`` names the error's page.
    """

    code = "E_UNKNOWN"
    where, hint, did_you_mean, data = {}, None, (), {}     # until __init__ sets them

    def __init__(self, message="", code=None, *, where=None, hint=None, did_you_mean=None, data=None):
        super().__init__(message)
        if code is not None:
            self.code = code
        self.where = dict(where or {})
        self.hint = hint
        self.did_you_mean = list(did_you_mean or [])
        self.data = dict(data or {})

    @property
    def message(self) -> str:
        return str(self.args[0]) if self.args else ""

    def __str__(self):
        text = self.message
        if self.did_you_mean and "did you mean" not in text:
            text += f"\n  did you mean {' or '.join(self.did_you_mean)}?"
        if self.hint and "hint:" not in text:
            text += f"\n  hint: {self.hint}"
        return text

    @property
    def doc(self) -> str:
        return f"docs_external/errors/{self.code}.md"

    def to_dict(self) -> dict:
        return error_payload(self)


class ParseError(WolfSymbError, ValueError):
    code = "E_PARSE"


class DeserializationError(WolfSymbError, ValueError):
    code = "E_DESERIALIZATION"


class ArityError(WolfSymbError, TypeError):
    code = "E_ARITY"


class UsageError(WolfSymbError, TypeError):
    """A call that does not match the function's signature: unknown option, missing or extra argument."""

    code = "E_USAGE"


class ScriptError(WolfSymbError):
    """An error in a .ws script. ``where`` holds file, line, column and the statement; ``.code`` is the
    code of the underlying error (E_ARITY, E_PARSE, ...) or E_SCRIPT for the interpreter's own checks."""

    code = "E_SCRIPT"
    display = None          # the located text: file:line: message, the statement, a caret, hints

    def __str__(self):
        return self.display if self.display is not None else super().__str__()


class UnknownFunctionError(ScriptError):
    """A script calls a name that is neither a built-in nor defined; ``did_you_mean`` has the nearest names."""

    code = "E_UNKNOWN_FUNCTION"


class CompatibilityError(WolfSymbError):
    """A recognized Mathematica request has unsupported calculation semantics."""

    code = "E_MMA_COMPAT"


class ReplacementLimitError(WolfSymbError):
    """Repeated replacement did not reach a structural fixed point within its budget."""

    code = "E_REPLACE_LIMIT"


class DeclarationConflictError(WolfSymbError, ValueError):
    code = "E_DECLARATION_CONFLICT"


class AssumptionError(WolfSymbError, ValueError):
    code = "E_ASSUMPTION"


class ContextMismatchError(WolfSymbError, ValueError):
    code = "E_CONTEXT_MISMATCH"


class ExactnessError(WolfSymbError, TypeError):
    code = "E_EXACTNESS"


class DivisionByZeroError(WolfSymbError, ZeroDivisionError):
    code = "E_DIVISION_BY_ZERO"


class UnsupportedDomainError(WolfSymbError, ValueError):
    code = "E_UNSUPPORTED_DOMAIN"


class NonElementaryError(UnsupportedDomainError):
    """A proof that an antiderivative is not elementary (the transcendental Risch algorithm, integration plan
    P7). The message states the proof; ``data["proof"]`` holds it alone. Not raised for definite integrals."""

    code = "E_NOT_ELEMENTARY"


class UnsupportedInterchangeError(WolfSymbError, ValueError):
    code = "E_UNSUPPORTED_INTERCHANGE"


class ConventionRequiredError(WolfSymbError, ValueError):
    code = "E_CONVENTION_REQUIRED"


class NumericalPrecisionError(WolfSymbError, ArithmeticError):
    code = "E_NUMERICAL_PRECISION"


class UndefinedValueError(WolfSymbError, ArithmeticError):
    """The value is undefined at that point (arg(0), atan2(0, 0)); never silently 0."""

    code = "E_UNDEFINED"


class BudgetExceeded(WolfSymbError):
    """A budget ran out. ``.partial`` holds a valid, incompletely reduced result."""

    code = "E_BUDGET"
    partial = None


class ExpansionBudgetExceeded(BudgetExceeded):
    code = "E_BUDGET_EXPANSION"


class TimeBudgetExceeded(BudgetExceeded):
    code = "E_BUDGET_TIME"


class MemoryBudgetExceeded(BudgetExceeded):
    """A memory budget ran out: a predicted size over ``max_bytes``, or resident memory over ``memory_limit``."""

    code = "E_BUDGET_MEMORY"


class NodeBudgetExceeded(BudgetExceeded):
    """The result has more distinct DAG nodes than ``Budget.nodes``; ``.partial`` is that result."""

    code = "E_BUDGET_NODES"


# ---- hypergeometric engine (docs/hypergeom-contract.md §4)

class BranchRequired(UnsupportedDomainError):
    """A value off the principal sheet needs a continuation path (or germ); none was given."""

    code = "E_BRANCH_REQUIRED"


class ParameterPole(WolfSymbError, ArithmeticError):
    """The function has a pole at these parameter values; the regularized form or a Laurent jet is finite."""

    code = "E_PARAMETER_POLE"


class ResonanceNeedsLimit(UnsupportedDomainError):
    """Parameters on a resonant locus (an integer difference): the value is a combined limit, not a formula."""

    code = "E_RESONANCE"


class SingularShiftOperator(UnsupportedDomainError):
    """A parameter-shift step crosses a singular divisor of the contiguity operators."""

    code = "E_SINGULAR_SHIFT"


class NoStableRecurrence(UnsupportedDomainError):
    """No numerically stable direction was found for the requested parameter recurrence."""

    code = "E_NO_STABLE_RECURRENCE"


class NoCertifiedMethod(UnsupportedDomainError):
    """No method can certify an enclosure here; a heuristic value is available only on request."""

    code = "E_NO_CERTIFIED_METHOD"


class InsufficientBoundaryData(UnsupportedDomainError):
    """A recurrence or ODE of order r needs r independent anchor values; fewer were given."""

    code = "E_BOUNDARY_DATA"


class DataFormatError(WolfSymbError, ValueError):
    """The data format is unknown, cannot be detected, or has no reader or writer here (wolfsymb.dataio)."""

    code = "E_IO_FORMAT"


class DataParseError(WolfSymbError, ValueError):
    """Malformed input for the data format: where has the line and column (text formats), data the byte offset."""

    code = "E_IO_PARSE"


class DataLimitError(WolfSymbError, ValueError):
    """The input exceeds a reading limit: MaxBytes, MaxDepth, MaxElements or MaxExponent."""

    code = "E_IO_LIMIT"


class DataTypeError(WolfSymbError, TypeError):
    """A value the data format cannot hold under the chosen options (a NaN in JSON, a 1/3 in a JSON number, a
    128-bit integer in MessagePack); the message names the option that writes it another way."""

    code = "E_IO_TYPE"


class ConfirmationRequiredError(WolfSymbError):
    """A job above the policy limit: resubmit with confirm=True once the user agrees (data holds the estimate)."""
    code = "E_CONFIRMATION_REQUIRED"


class InternalError(WolfSymbError):
    code = "E_INTERNAL"


class OperationAborted(KeyboardInterrupt):
    """An intentional stop, not an ordinary algorithm failure to catch and retry.

    Like KeyboardInterrupt, this bypasses broad ``except Exception`` fallback
    handlers. Existing expressions and session bindings remain usable.
    """

    code = "E_ABORTED"

    def __init__(self, message="calculation aborted", code=None):
        super().__init__(message)
        if code is not None:
            self.code = code


_BY_NAME = {
    cls.__name__: cls
    for cls in list(globals().values())
    if isinstance(cls, type) and issubclass(cls, WolfSymbError)
}
_BY_NAME["OperationAborted"] = OperationAborted


def error_payload(ex: BaseException) -> dict:
    """The structured payload of any exception: WolfSymb errors with their fields, others as
    E_PYTHON with the exception class (for --json output and agents)."""
    code = getattr(ex, "code", None) or "E_PYTHON"
    where = getattr(ex, "where", None) or {}
    return {
        "code": code,
        "class": type(ex).__name__,
        "message": str(ex.args[0]) if ex.args else str(ex),
        "where": {k: v for k, v in where.items() if v is not None},
        "hint": getattr(ex, "hint", None),
        "did_you_mean": list(getattr(ex, "did_you_mean", None) or []),
        "doc": f"docs_external/errors/{code}.md",
        "data": dict(getattr(ex, "data", None) or {}),
    }


def lookup(name):
    """Exception class for a kernel error class name (used by the C++ bindings)."""
    return _BY_NAME.get(name, WolfSymbError)


__all__ = sorted(_BY_NAME) + ["error_payload"]
