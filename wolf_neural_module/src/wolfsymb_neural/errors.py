class NeuralModuleError(Exception):
    """Base for module-side errors, separate from kernel errors."""


class UnsupportedFragment(NeuralModuleError, ValueError):
    pass


class ResourceLimit(NeuralModuleError):
    pass


class InvalidTrace(NeuralModuleError, ValueError):
    pass


class VerificationError(NeuralModuleError):
    pass
