"""WolfSymb error taxonomy (PLAN-V4 §3.9).

Ordinary errors derive from WolfSymbError and carry a stable machine code in
``.code`` (part of the versioned API). OperationAborted is a KeyboardInterrupt
signal, intentionally outside Exception. Ordinary classes also derive from the closest
built-in exception, so ``except ZeroDivisionError`` keeps working.
"""


class WolfSymbError(Exception):
    """Base class of all WolfSymb errors."""

    code = "E_UNKNOWN"

    def __init__(self, message="", code=None):
        super().__init__(message)
        if code is not None:
            self.code = code


class ParseError(WolfSymbError, ValueError):
    code = "E_PARSE"


class DeserializationError(WolfSymbError, ValueError):
    code = "E_DESERIALIZATION"


class ArityError(WolfSymbError, TypeError):
    code = "E_ARITY"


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


class NodeBudgetExceeded(BudgetExceeded):
    """The result has more distinct DAG nodes than ``Budget.nodes``; ``.partial`` is that result."""

    code = "E_BUDGET_NODES"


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


def lookup(name):
    """Exception class for a kernel error class name (used by the C++ bindings)."""
    return _BY_NAME.get(name, WolfSymbError)


__all__ = sorted(_BY_NAME)
