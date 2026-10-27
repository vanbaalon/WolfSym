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
    Appell heads first reduce to 2F1 where an exact identity holds on the principal sheet (F(x, 0), F1 on the
    diagonal x = y, F1 with a = c, F2 with b_i = c_i, Bailey's F4 product; hypergeom.appell.RULES).
    ``explain=True`` returns (expr, [(head, rules), ...]); the rules are listed in hypergeom.special.RULES and
    hypergeom.appell.RULES."""
    from .appell import simplify_appell
    e, log1 = simplify_appell(expr, explain=True)
    if not explain:
        return _special.simplify(e, max_degree=max_degree)
    out, log2 = _special.simplify(e, max_degree=max_degree, explain=True)
    return out, log1 + log2


from .special import legendre_to_hyper

__all__ += ["hyper", "hyper_eval", "hyper_simplify", "HyperResult", "EvalPlan", "legendre_to_hyper"]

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

# ---- HG-07: the representation planner behind hyper_eval (planner.py): explicit graph of legal representations,
# cost + trust model, goals, explain(), replayable plans, plan cache for batches.
from .planner import Plan, hyper_plan, recurrent_hypergeom_case, RecurrenceCase
from .numeric import hyper_eval_batch

__all__ += ["Plan", "hyper_plan", "recurrent_hypergeom_case", "RecurrenceCase", "hyper_eval_batch"]

# ---- HG5 (research release): multivariate Horn series (Appell F1-F4, Lauricella F_D): annihilators, Groebner
# bases in the theta-algebra, Pfaffian systems with the integrability check, singular loci, convergence regions,
# resonance diagnostics (horn.py); certified series data, Pfaffian path transport (cpp/holonomic/pfaffian),
# germs with winding classes, monodromy (multi.py).
from .horn import (HornSeries, PfaffianSystem, horn_series, horn_pfaffian_system, appell_f1, appell_f2, appell_f3,
                   appell_f4, lauricella_fd)
from .multi import (MultiGerm, multi_eval, multi_germ, multi_continue, multi_monodromy, multi_transport, multi_loop,
                    multi_path)

__all__ += ["HornSeries", "PfaffianSystem", "horn_series", "horn_pfaffian_system", "appell_f1", "appell_f2",
            "appell_f3", "appell_f4", "lauricella_fd", "MultiGerm", "multi_eval", "multi_germ", "multi_continue",
            "multi_monodromy", "multi_transport", "multi_loop", "multi_path"]

# ---- HG4: q+1Fq at and near z = 1 (Buhring/Norlund, asymptotics.py), Mellin-Barnes representations with pole families
# and residue bookkeeping, divergent p > q + 1 only under a stated summation (mb.py), parameter derivatives and
# eps-expansions into HPLs/MZVs (epsilon.py; C++ head hypergeometricPFQDerivative, cpp/hypergeom/derivative.cpp).
from .asymptotics import (UnitArgument, hyper_unit_argument, pfq_near_one, buhring_coefficients,
                          buhring_value_at_one)
from .mb import (MBRepresentation, MBDeformation, hyper_mb_representation, hyper_mb_residues, hyper_mb_deform,
                 hyper_mb_value, hyper_divergent, hyper_formal_series, FormalSeries, DivergentValue)
from .epsilon import (EpsilonExpansion, hyper_epsilon_expand, hyper_parameter_derivative, pfq_parameter_derivative,
                      hyper_parameter_series)

__all__ += ["UnitArgument", "hyper_unit_argument", "pfq_near_one", "buhring_coefficients", "buhring_value_at_one",
            "MBRepresentation", "MBDeformation", "hyper_mb_representation", "hyper_mb_residues", "hyper_mb_deform",
            "hyper_mb_value", "hyper_divergent", "hyper_formal_series", "FormalSeries", "DivergentValue",
            "EpsilonExpansion", "hyper_epsilon_expand", "hyper_parameter_derivative", "pfq_parameter_derivative",
            "hyper_parameter_series"]
# mixed and directional parameter derivatives beyond the unit disk (pderiv.py: the block system of the derivative
# family, certified Pfaffian transport)
from .pderiv import pfq_mixed_derivative, pfq_directional_series

__all__ += ["pfq_mixed_derivative", "pfq_directional_series"]

# ---- integration: Appell heads appellF1..appellF4 in the core (C++ heads; values: double series or the HG5 Pfaffian
# continuation through the evaluator's numeric hook), their reductions in hyper_simplify and their planner graph
# (appell.py); parameter-derivative nodes and divergent summations in the planner (planner.py).
from .appell import APPELL_HEADS, describe_appell, appell_series, plan_appell
from .planner import derivative_target


def pfq_derivative_node(mu, nu, a_list, b_list, z):
    """d^mu1/da1^mu1 ... d^nuq/dbq^nuq pFq(a; b; z) as the derivative node (hypergeometricPFQDerivative; the fixed
    heads' derivative heads for (p, q) in {(0, 1), (1, 1), (2, 1)}); Mathematica
    Derivative[{mu..}, {nu..}, 0][HypergeometricPFQ][{a..}, {b..}, z]."""
    from .epsilon import _derivative_node
    from .continuation import hyper_spec
    a_list, b_list = list(a_list), list(b_list)
    if len(mu) != len(a_list) or len(nu) != len(b_list):
        from ..errors import UnsupportedDomainError
        raise UnsupportedDomainError("pfq_derivative_node: one order per parameter")
    return _derivative_node(hyper_spec((a_list, b_list)), [int(m) for m in mu], [int(n) for n in nu], z)


__all__ += ["APPELL_HEADS", "describe_appell", "appell_series", "plan_appell", "derivative_target",
            "pfq_derivative_node"]

# ---- HG6: the fast FP64 path (fast.py, cpp/hypergeom/fast.cpp): conformal/transformation polyalgorithm with error
# estimates and Arb fallback, vectorised over arrays, batch evaluation with cached plans; plots in viz.hypergeometric.
from .fast import (hyper_fast, hyp2f1_fast, hyp1f1_fast, hypu_fast, hyp0f1_fast, hyppfq_fast, fast_reference, fast_head,
                   hyper_fast_eval, hyper_fast_function, fast_evaluate_batch, FastResult, FastPlanCache, FAST_STATUS,
                   FAST_METHODS)

__all__ += ["hyper_fast", "hyp2f1_fast", "hyp1f1_fast", "hypu_fast", "hyp0f1_fast", "hyppfq_fast", "fast_reference",
            "fast_head", "hyper_fast_eval", "hyper_fast_function", "fast_evaluate_batch", "FastResult", "FastPlanCache",
            "FAST_STATUS", "FAST_METHODS"]

# Physics stage 10: rational matrix systems reuse the scalar certified engine.
from .rational_system import RationalLinearSystem, SystemLocalBasis, SystemTransport, LinearSystemSolution
from .system_equations import dsolve_linear
__all__ += ['RationalLinearSystem','SystemLocalBasis','SystemTransport','LinearSystemSolution','dsolve_linear']
