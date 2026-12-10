// Structured errors (PLAN-V4 §3.9). Every error carries a stable machine code
// and the name of the Python exception class it maps to.
#pragma once

#include <stdexcept>
#include <string>

namespace wolfsymb {

class Error : public std::runtime_error {
public:
    Error(std::string cls, std::string code, const std::string& msg)
        : std::runtime_error(msg), cls_(std::move(cls)), code_(std::move(code)) {}
    const std::string& cls() const noexcept { return cls_; }
    const std::string& code() const noexcept { return code_; }

private:
    std::string cls_;
    std::string code_;
};

#define WOLFSYMB_ERROR(Name, Code)                                            \
    struct Name : Error {                                                      \
        explicit Name(const std::string& msg) : Error(#Name, Code, msg) {}     \
    };

WOLFSYMB_ERROR(ParseError, "E_PARSE")
WOLFSYMB_ERROR(DeserializationError, "E_DESERIALIZATION")
WOLFSYMB_ERROR(ArityError, "E_ARITY")
WOLFSYMB_ERROR(DeclarationConflictError, "E_DECLARATION_CONFLICT")
WOLFSYMB_ERROR(AssumptionError, "E_ASSUMPTION")
WOLFSYMB_ERROR(ContextMismatchError, "E_CONTEXT_MISMATCH")
WOLFSYMB_ERROR(ExactnessError, "E_EXACTNESS")
WOLFSYMB_ERROR(DivisionByZeroError, "E_DIVISION_BY_ZERO")
WOLFSYMB_ERROR(UnsupportedDomainError, "E_UNSUPPORTED_DOMAIN")
WOLFSYMB_ERROR(UnsupportedInterchangeError, "E_UNSUPPORTED_INTERCHANGE")
WOLFSYMB_ERROR(ConventionRequiredError, "E_CONVENTION_REQUIRED")
WOLFSYMB_ERROR(NumericalPrecisionError, "E_NUMERICAL_PRECISION")
WOLFSYMB_ERROR(ParameterPole, "E_PARAMETER_POLE")              // hypergeometric engine (docs/hypergeom-contract.md §4)
WOLFSYMB_ERROR(NoCertifiedMethod, "E_NO_CERTIFIED_METHOD")
WOLFSYMB_ERROR(UndefinedValueError, "E_UNDEFINED")  // a value with no definition there (arg(0), atan2(0, 0))
WOLFSYMB_ERROR(ExpansionBudgetExceeded, "E_BUDGET_EXPANSION")
WOLFSYMB_ERROR(TimeBudgetExceeded, "E_BUDGET_TIME")
WOLFSYMB_ERROR(MemoryBudgetExceeded, "E_BUDGET_MEMORY")
WOLFSYMB_ERROR(OperationAborted, "E_ABORTED")

#undef WOLFSYMB_ERROR

}  // namespace wolfsymb
