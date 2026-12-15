"""WolfSymb: an exact, deterministic symbolic kernel for theoretical physics.

>>> from wolfsymb import symbols, expand
>>> x, y = symbols("x y")
>>> expand((x + y)**2)
x^2 + 2 * x * y + y^2
"""

from . import errors
from .codegen import CompiledFunction, generate_code
from .interop import from_form, from_sympy, to_form, to_sympy
from .codegen import compile as compile_expressions
from .algebra import (
    Algebra,
    GradedSeries,
    NCElement,
    QuotientRing,
    algebra,
    anticommutator,
    clifford_algebra,
    commutator,
    differential_algebra,
    grassmann_algebra,
    groebner_basis,
    ideal_dimension,
    lie_algebra,
    q_commuting_algebra,
    q_oscillator,
    quotient_ring,
    series_weighted,
    shift_algebra,
    solve_linear,
    virasoro_algebra,
    weyl_algebra,
)
from ._core import Context, Expr, FunctionHead
from .solve import AlgebraicFunction, AlgebraicNumber, ParametricSolutions, Solutions, AssumedSolutions, solve
from .trig import exp_to_trig, trig_expand, trig_factor, trig_identity, trig_reduce, trig_simplify, trig_to_exp
from .specialvalues import special_value, special_values
from .calculus import dsolve, euler_lagrange, integrate, power_expand, power_recurrence, substitute_function
from .rootsum import root_sum, root_sum_explicit   # integration plan P4
from .algebraic import root, roots, minimal_polynomial, root_reduce   # C1a algebraic numbers
from .transsolve import (solve_transcendental, TranscendentalSolutions, product_log, product_log_numeric,   # C5a
                         product_log_derivative)
from .polytools import (RootInterval, decompose, factor_square_free, interpolating_polynomial, polynomial_gcd,
                        polynomial_lcm, polynomial_quotient, polynomial_quotient_remainder, polynomial_reduce,
                        polynomial_remainder, root_intervals, subresultants)   # core plan C2
from .geometry import Metric
from .constraints import reduce_real, find_instance, RealSet, RealInterval, WitnessResult
from .numerics.fitting import find_fit, least_squares, FitResult, LeastSquaresResult
from .numerics.bvp import BVPSolution, solve_bvp
from .numerics.continuation import BVPBranch, BVPBranchPoint, BVPContinuationAttempt, continue_bvp
from .numerics.optimize import (find_maximum, MaximumResult, find_minimum, multistart_minimum, classify_extremum,
                                MinimumResult, MultistartResult, StabilityResult)
from .numerics import (NumericValue, NumericArray, approx, numeric_array, NumericOptions,
                       NumericFunction, JacobianEstimate, numeric_function, RootResult, find_root,
                       InterpolatingFunction, InterpolationIntegral, interpolation, eigensystem, eigenvalues, eigenvectors,
                       numerical_matrix_exp, numerical_rank, SpectrumResult, HomogeneousEigenvalue, NumericalRankResult,
                       ODESystem, ODESolution, ODEEvent, solve_ivp, ndsolve, ShootingResult, shooting_solve,
                       nintegrate, QuadratureResult, Contour, solve_sensitivities, SensitivitySolution, inverse_branch, InverseBranch)
from .physics_special import (harmonic_number, hurwitz_zeta, barnes_g, elliptic_theta, stieltjes_gamma,
                              whittaker_w, chebyshev_t, chebyshev_u, gegenbauer_c, function_expand)
from .assumptions import Assumptions, assuming, refine, complex_expand
from .simpsearch import full_simplify  # larger budget, rule moves and equivalence cancellation (plan C3 part 4)
from .matrices import (PackedMatrix, packed_matrix, normal, SparseArray, linear_solve, LinearSolveFunction, row_reduce, matrix_rank,
                       null_space, coefficient_arrays, matrix_power, matrix_dot, matrix_transpose,
                       matrix_det, matrix_inverse, lattice_reduce, independent_rows, CooMatrix,
                       hermite_decomposition, hermite_normal_form, howell_form, congruence_kernel, saturate,
                       integer_kernel, short_vectors, closest_vector, affine_integer_points)
from .numbertheory import (factor_integer, prime_q, next_prime, prime, prime_pi, divisors, divisor_sigma, euler_phi,
                           moebius_mu, jacobi_symbol, kronecker_symbol, power_mod, chinese_remainder, extended_gcd,
                           integer_digits, continued_fraction, from_continued_fraction, convergents)   # C8
from .rsolve import rsolve, generating_function, series_coefficient   # C7 recurrences
from .linsys import jordan_form, matrix_exp   # C7b linear ODE systems
from .transforms import (laplace_transform, inverse_laplace_transform, fourier_transform, inverse_fourier_transform,   # C7 transforms
                         mellin_transform, inverse_mellin_transform, dirac_delta, heaviside_theta)
from .denest import rationalize_denominator, denest as denest_radicals   # C1b-lite: denesting, rationalising
from .gammasimp import gamma_simplify   # C3.5
from .powsimp import power_simplify   # C3 power and log merging
from .script import run_script
from .api import (
    add,
    mul,
    apart,
    apply_action,
    apply_op,
    capabilities,
    collect,
    default_actions,
    denominator,
    digest,
    evaluate_mod,
    factor_terms,
    interrupt_all,
    AbortController,
    abort_scope,
    abort,
    check_abort,
    is_apart,
    is_collected,
    is_expanded,
    is_factored,
    is_together,
    leaf_count,
    measure,
    merge_terms,
    numerator,
    poly_info,
    rebuild,
    replace_at,
    simplify,
    stats,
    subexpr,
    time_limit,
    memory_limit,
    resident_memory,
    Ball,
    DirectedInfinity,
    Indeterminate,
    Series,
    SeriesSum,
    inverse_series,
    asymptotic,
    derivatives_at,
    gradient,
    hessian,
    jacobian,
    limit,
    oo,
    run,
    series,
    zoo,
    Budget,
    E,
    EulerGamma,
    Catalan,
    I,
    PolyElement,
    PolynomialRing,
    Unknown,
    acos,
    acosh,
    asin,
    asinh,
    atan,
    atan2,
    lt,
    le,
    gt,
    ge,
    eq,
    ne,
    not_,
    and_,
    or_,
    piecewise,
    true,
    false,
    truth,
    re,
    im,
    conjugate,
    modulus,
    arg,
    erf,
    erfc,
    besselJ,
    besselY,
    besselI,
    besselK,
    airyAi,
    airyBi,
    airyAiPrime,
    airyBiPrime,
    ellipticK,
    ellipticE,
    ellipticF,
    ellipticPi,
    carlsonRF,
    carlsonRD,
    carlsonRJ,
    carlsonRC,
    carlsonRG,
    jacobiSN,
    jacobiCN,
    jacobiDN,
    jacobiAmplitude,
    weierstrassP,
    weierstrassPPrime,
    weierstrassZeta,
    weierstrassSigma,
    expIntegralEi,
    expIntegralE,
    parabolicCylinderD,
    sinIntegral,
    cosIntegral,
    sinhIntegral,
    coshIntegral,
    logIntegral,
    erfi,
    fresnelS,
    fresnelC,
    polyLog,
    hypergeometric0F1,
    hypergeometric0F1Regularized,
    hypergeometric1F1,
    hypergeometric1F1Regularized,
    hypergeometricU,
    hypergeometric2F1,
    hypergeometric2F1Regularized,
    hypergeometricPFQ,
    hypergeometricPFQRegularized,
    appellF1,
    appellF2,
    appellF3,
    appellF4,
    floor,
    ceil,
    truncate,
    fractionalPart,
    sign,
    unitStep,
    minimum,
    maximum,
    clamp,
    discontinuities,
    atanh,
    budget,
    cancel,
    canonical,
    coeff,
    coefficients,
    context,
    cos,
    cosh,
    default_context,
    degree,
    describe,
    deserialize,
    diff,
    equivalent,
    evaluate,
    evaluate_batch,
    evaluate_box,
    BoxResult,
    BOX_STATUS,
    BatchResult,
    BATCH_STATUS,
    exp,
    expand,
    expand_to_file,
    load_terms,
    factor,
    fraction,
    free_symbols,
    from_mathematica,
    function,
    gamma,
    gammaRegularized,
    gcd_poly,
    resultant,
    discriminant,
    latex,
    log,
    number,
    parse,
    pi,
    polygamma,
    polynomial_ring,
    rational,
    replace,
    serialize,
    set_syntax,
    set_threads,
    get_threads,
    term_count,
    get_syntax,
    sin,
    sinh,
    sqrt,
    substitute,
    symbol,
    symbols,
    syntax,
    tan,
    tanh,
    sec,
    csc,
    cot,
    sech,
    csch,
    coth,
    terms,
    to_mathematica,
    to_text,
    together,
    zeta,
    mzv,
    eta,
    zeta_reduce,
    import_,
    zeta_basis,
    hpl,
    mpl,
)
from .eta import EtaAlgebra
from .limits_c6 import max_limit, min_limit, directional_limit  # C6: limsup/liminf, Mathematica Direction
from .multilimit import limit_multivariate  # C6b: limits of several variables
from .asymptotic import asymptotic, asymptotic_solve  # C6b: exp-log asymptotics (extends api.asymptotic)
from .api import eta  # the function, not the submodule wolfsymb.eta
from . import viz  # portable browser graphics; no renderer process at import time
from . import polylog  # numerics: wolfsymb.polylog.mzv, hpl, G, ...
from . import citations  # the papers a computation used: with citations.track() as c: ...; c.bibtex()
# the hypergeometric engine: the user-facing surface (the rest stays under wolfsymb.hypergeom)
from .hypergeom import (hyper, hyper_eval, hyper_simplify, hyper_plan, hyper_germ, hyper_continue, hyper_monodromy,
                        hyper_asymptotic, hyper_epsilon_expand, hyper_parameter_limit, hyper_poles, hyper_laurent,
                        contiguous_relation, hyper_shift_reduce, annihilator, ContinuationPath)

try:  # single source: the version in pyproject.toml, through the installed metadata
    from importlib.metadata import version as _version

    __version__ = _version("wolfsymb")
except Exception:  # running from a source tree without installed metadata
    __version__ = "0+unknown"

from .catalogue import function_catalogue
from .domain import DomainInfo, domain_info
from .objects import script_class
import builtins as _builtins
import fractions as _fractions


def abs(z):
    """|z|: the modulus of an expression (wolfsymb.modulus); Python numbers get Python's abs, so
    `from wolfsymb import *` does not change abs on ints and floats."""
    if isinstance(z, (int, float, complex, _fractions.Fraction)) and not isinstance(z, bool):
        return _builtins.abs(z)
    return modulus(z)


def round(x, ndigits=None):
    """The nearest integer to an expression, ties to even (as Mathematica's Round); Python numbers and
    round(x, ndigits) get Python's round."""
    from .api import roundEven
    if isinstance(x, Expr) and ndigits is None:
        return roundEven(x)
    return _builtins.round(x) if ndigits is None else _builtins.round(x, ndigits)


def min(*args, **kwargs):
    """min of real expressions (wolfsymb.minimum); without an expression argument, Python's min
    (iterables, key=, default=)."""
    if not kwargs and args and any(isinstance(a, Expr) for a in args):
        return minimum(*args)
    return _builtins.min(*args, **kwargs)


def max(*args, **kwargs):
    """max of real expressions (wolfsymb.maximum); otherwise Python's max."""
    if not kwargs and args and any(isinstance(a, Expr) for a in args):
        return maximum(*args)
    return _builtins.max(*args, **kwargs)


from .api import legendreP, legendreQ   # Legendre heads (Mathematica LegendreP/LegendreQ conventions)
import inspect as _inspect
from . import messages   # coded warnings: messages.off("W_SPELL"), messages.quiet(...) (plan H3)
from .reference import show_help as help, info, names, search, options, guide, explain   # plan H2

from .hypergeom import RationalLinearSystem, SystemLocalBasis, SystemTransport, LinearSystemSolution, dsolve_linear

__all__ = [name for name in dir() if not name.startswith("_") and name not in ("api", "reference")]

# Core scripts and Python share exactly the same portable graphics constructors.
from .viz import plot, explore, sample_plot, enclosure_plot
__all__ += ["plot", "explore", "sample_plot", "enclosure_plot"]

# Exported functions report errors with a payload (plan H3): the function's name, a hint from its spec,
# and a UsageError (E_USAGE, with the valid options) for calls that do not match the signature.
from .diagnostics import guard as _guard
for _name in __all__:
    _obj = globals()[_name]
    if _name not in ("help", "info", "names", "search", "options", "guide", "explain", "min", "max") \
            and (_inspect.isfunction(_obj) or _inspect.isbuiltin(_obj)):
        globals()[_name] = _guard(_obj, _name)
del _name, _obj

# Exports without a docstring get their usage card from the reference index (plan H0).
from .reference import fill_docstrings as _fill_docstrings
_fill_docstrings(globals(), __all__)

# Presentation-only BTL port; independent of the symbolic evaluation extension.
from .math_layout import layout_latex, line_break_latex
__all__ += ["layout_latex", "line_break_latex"]

# The first simplify of a process would otherwise pay for loading these modules (about 0.35 ms); they are small.
from . import simplifyext as _simplifyext, simprules_index as _simprules_index
del _simplifyext, _simprules_index
