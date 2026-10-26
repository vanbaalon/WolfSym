"""The hypergeometric engine (docs/plan-hypergeometric.md, contract docs/hypergeom-contract.md).

A hypergeometric function is a branch-aware, parameter-dependent solution of a holonomic system with a
portfolio of representations; a planner picks a justified representation, continuation path, recurrence
direction and precision, and every result says how it was obtained (HyperResult.plan.explain()).
"""

__all__: list = []

# ---- HG-01..HG-03: the heads, certified values, special cases
from .. import api as _api
from .numeric import EvalPlan, HyperResult, hyper_eval
from . import special as _special


def hyper(a_list, b_list, z, regularized: bool = False):
    """The generalized hypergeometric function pFq(a; b; z) as a head: hypergeometric0F1/1F1/2F1 for
    (p, q) = (0, 1), (1, 1), (2, 1), else hypergeometricPFQ; ``regularized=True`` gives the regularized form
    pFq / prod Gamma(b_j). Nothing is expanded (hyper_simplify does that)."""
    fn = _api.hypergeometricPFQRegularized if regularized else _api.hypergeometricPFQ
    return fn(list(a_list), list(b_list), z)


def hyper_simplify(expr, max_degree: int = 200, explain: bool = False):
    """Rewrite hypergeometric heads by special cases with checked preconditions: terminating series as
    polynomials (degree <= max_degree), elementary, Bessel, error-function, incomplete-gamma and elliptic closed
    forms, Gauss's sum at z = 1 (Re(c - a - b) > 0), Kummer's theorem at z = -1, the z = 1/2 theorems.
    ``explain=True`` returns (expr, [(head, rules), ...]); the rules are listed in hypergeom.special.RULES."""
    return _special.simplify(expr, max_degree=max_degree, explain=explain)


__all__ += ["hyper", "hyper_eval", "hyper_simplify", "HyperResult", "EvalPlan"]

# ---- HG-04..HG-06 (HG2 symbolic core): declarations and θ-annihilators, contiguity operators and the
# reduction of integer parameter shifts to the jet basis with divisors and certificates, stable parameter
# recurrences, poles / parameter Laurent jets / resonant limits.  (declare.py, system.py, shifts.py, poles.py)
from .declare import Family, hyper_family, annihilator
from .system import ThetaOperator, HolonomicSystem, Divisor
from .shifts import (contiguous_relation, hyper_shift_reduce, hyper_shift_recurrence, analyse_recurrence,
                     propagate_recurrence, hyper_shift_evaluate)
from .poles import hyper_poles, hyper_laurent, hyper_parameter_limit, ParameterJet, ResonantLimit

__all__ += ["Family", "hyper_family", "annihilator", "ThetaOperator", "HolonomicSystem", "Divisor",
            "contiguous_relation", "hyper_shift_reduce", "hyper_shift_recurrence", "analyse_recurrence",
            "propagate_recurrence", "hyper_shift_evaluate", "hyper_poles", "hyper_laurent",
            "hyper_parameter_limit", "ParameterJet", "ResonantLimit"]

# ---- HG3 (HG-08..HG-10): the 2F1 transformation graph, certified holonomic continuation (Taylor / Frobenius
# transport, cpp/holonomic), germs with path classes, connection and monodromy matrices, asymptotics with sectors.
# (transform.py, continuation.py, germ.py, asymptotics.py)
from .continuation import (ContinuationPath, LinearODE, LocalBasis, transition_matrix, connection_matrix,
                           monodromy_matrix, hyper_connection_matrix, hyper_monodromy)
from .germ import Germ, hyper_germ, hyper_continue
from .transform import hyper_transform, hyper_transformations
from .asymptotics import hyper_asymptotic

__all__ += ["ContinuationPath", "LinearODE", "LocalBasis", "transition_matrix", "connection_matrix",
            "monodromy_matrix", "hyper_connection_matrix", "hyper_monodromy", "Germ", "hyper_germ", "hyper_continue",
            "hyper_transform", "hyper_transformations", "hyper_asymptotic"]
