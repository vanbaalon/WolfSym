"""Explicit numerical workflows; optional backends are loaded only on use."""
from .values import NumericValue, NumericArray, approx, numeric_array
from .options import NumericOptions
from .functions import NumericFunction, JacobianEstimate, numeric_function
from .roots import RootResult, find_root
from .interpolation import InterpolatingFunction, InterpolationIntegral, interpolation

__all__=['NumericValue','NumericArray','approx','numeric_array','NumericOptions','NumericFunction',
         'JacobianEstimate','numeric_function','RootResult','find_root','InterpolatingFunction','InterpolationIntegral','interpolation']

from .spectra import (eigensystem, eigenvalues, eigenvectors, numerical_matrix_exp, numerical_rank,
                      SpectrumResult, HomogeneousEigenvalue, NumericalRankResult)
__all__ += ["eigensystem", "eigenvalues", "eigenvectors", "numerical_matrix_exp", "numerical_rank",
            "SpectrumResult", "HomogeneousEigenvalue", "NumericalRankResult"]

from .ode import ODESystem, ODESolution, ODEEvent, solve_ivp
from .ode_equations import ndsolve
__all__ += ['ODESystem','ODESolution','ODEEvent','solve_ivp','ndsolve']

from .shooting import ShootingResult, shooting_solve
__all__ += ['ShootingResult','shooting_solve']

from .quadrature import nintegrate, QuadratureResult, Contour
__all__ += ['nintegrate','QuadratureResult','Contour']

from .fitting import find_fit, least_squares, FitResult, LeastSquaresResult
__all__ += ['find_fit','least_squares','FitResult','LeastSquaresResult']

from .sensitivity import solve_sensitivities, SensitivitySolution
__all__ += ['solve_sensitivities','SensitivitySolution']

from .inverse import inverse_branch, InverseBranch
__all__ += ['inverse_branch','InverseBranch']

from .bvp import BVPSolution, solve_bvp
__all__ += ['BVPSolution', 'solve_bvp']

from .continuation import BVPBranch, BVPBranchPoint, BVPContinuationAttempt, continue_bvp
__all__ += ["BVPBranch", "BVPBranchPoint", "BVPContinuationAttempt", "continue_bvp"]
