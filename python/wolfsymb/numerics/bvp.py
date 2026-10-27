"""Real machine two-point collocation with bounded work and sampled residual checks.

SciPy supplies the fourth-order collocation algorithm. This adapter does not
implement MP, singular terms, continuation, or adaptive-iteration callbacks.
"""
from dataclasses import dataclass, field
import math

from .. import api
from ..errors import NumericalPrecisionError, UnsupportedDomainError
from .values import NumericArray, context, from_point


class _WorkLimit(Exception):
    pass


def _array(value, name, shape=None):
    import numpy as np
    a = np.asarray(value)
    if a.dtype.kind not in 'fiu' or (a.dtype.kind == 'f' and a.dtype.itemsize < 8):
        raise ValueError(name+' must contain real float64 or integer data')
    if a.dtype.kind in 'iu' and np.any(np.abs(a.astype(float)) > 2**53-1):
        raise ValueError(name+' integer data exceed the exact machine range')
    if shape is not None and a.shape != shape:
        raise ValueError(f'{name} shape must be {shape}, got {a.shape}')
    a = np.array(a, dtype=float, copy=True)
    if not np.isfinite(a).all():
        raise ValueError(name+' must contain finite data')
    return a


@dataclass
class BVPSolution:
    converged: bool
    reason: str
    backend_status: int | None
    iterations: int
    parameters: NumericArray | None
    boundary_residual: float | None
    max_rms_residual: float | None
    max_scaled_defect: float | None
    defect_samples: int
    callback_counts: dict
    requested_tolerance: float
    boundary_tolerance: float
    branch_label: str | None = None
    working_digits: int = 15
    certified: bool = False
    method: str = 'scipy fourth-order collocation'
    _mesh: object = field(default=None, repr=False)
    _values: object = field(default=None, repr=False)
    _spline: object = field(default=None, repr=False)

    @property
    def has_candidate(self):
        return self._spline is not None

    @property
    def mesh(self):
        return None if self._mesh is None else self._mesh.copy()

    @property
    def values(self):
        return None if self._values is None else self._values.copy()

    def sample(self, points, *, derivative=0, allow_unconverged=False):
        """Return a machine array, state-by-point. Never extrapolate implicitly.

        A failed candidate requires allow_unconverged=True for diagnostic use.
        Neither a sampled residual nor convergence certifies the solution error.
        """
        import numpy as np
        if not self.has_candidate:
            raise NumericalPrecisionError('BVP has no returned collocation candidate')
        if not self.converged and not allow_unconverged:
            raise NumericalPrecisionError('BVP did not converge: '+self.reason)
        if type(derivative) is not int or derivative not in (0, 1):
            raise ValueError('derivative must be 0 or 1')
        x = _array(points, 'sample points')
        if x.ndim > 1 or x.size*self._values.shape[0] > 2000000:
            raise ValueError('sample needs a scalar/vector within the output budget')
        if np.any(x < self._mesh[0]) or np.any(x > self._mesh[-1]):
            raise UnsupportedDomainError('point outside BVP domain')
        value = np.asarray(self._spline(x, nu=derivative))
        if not np.isfinite(value).all():
            raise NumericalPrecisionError('nonfinite BVP interpolation')
        return value.copy()

    def __call__(self, point, *, digits=15):
        """Evaluate one point as a NumericArray, with no precision promotion."""
        import numpy as np
        if type(digits) is not int or not 2 <= digits <= 15:
            raise UnsupportedDomainError('BVP dense output supports 2..15 digits only')
        if np.ndim(point) != 0:
            raise ValueError('use sample(points) for vectorized machine evaluation')
        values = self.sample(point)
        c = context(15)
        return NumericArray(values.shape, tuple(from_point(float(v), digits, c,
                            source='BVP collocation estimate; accuracy unproved') for v in values))


def solve_bvp(rhs, boundary, mesh, guess, *, parameters=None, rhs_jacobian=None,
              boundary_jacobian=None, tolerance=1e-6, boundary_tolerance=None,
              max_nodes=1000, max_calls=10000, digits=15, branch_label=None):
    """Solve a real machine BVP with n states and k unknown constant parameters.

    Batched callbacks follow SciPy: rhs(x, y[, p]) -> (n,m) and
    boundary(ya,yb[,p]) -> (n+k,). The optional Jacobians return df/dy (n,n,m),
    and, with parameters, df/dp (n,k,m); boundary Jacobians return dB/dya,
    dB/dyb (n+k,n) and, with parameters, dB/dp (n+k,k).
    Finite differences are used only for missing Jacobians. All callbacks receive
    owned copies. max_calls counts all RHS/boundary/Jacobian batches, including
    independent final checks. A work-limit interruption may have no candidate.
    """
    import numpy as np
    from scipy.integrate import solve_bvp as scipy_bvp
    from copy import deepcopy
    if type(digits) is not int or digits != 15:
        raise UnsupportedDomainError('collocation currently supports real machine digits=15 only')
    for callback in (rhs, boundary):
        if not callable(callback):raise TypeError('RHS and boundary must be callable')
    for callback in (rhs_jacobian, boundary_jacobian):
        if callback is not None and not callable(callback):raise TypeError('Jacobians must be callable or None')
    for value, name, limit in ((max_nodes,'max_nodes',100000),(max_calls,'max_calls',1000000)):
        if type(value) is not int or not 1 <= value <= limit:
            raise ValueError(f'{name} must be an integer in [1,{limit}]')
    bc_tol = tolerance if boundary_tolerance is None else boundary_tolerance
    if any(type(v) not in (int,float) or not math.isfinite(v) or v < 1e-12 for v in (tolerance,bc_tol)):
        raise ValueError('tolerances must be finite machine numbers >= 1e-12')
    if branch_label is not None and (not isinstance(branch_label,str) or not 1 <= len(branch_label) <= 128):
        raise ValueError('branch_label must be nonempty text of at most 128 characters')
    x, y = _array(mesh,'mesh'), _array(guess,'guess')
    if x.ndim != 1 or not 2 <= x.size <= max_nodes or np.any(np.diff(x) <= 0):
        raise ValueError('mesh needs 2..max_nodes strictly increasing finite nodes')
    if not math.isfinite(float(x[-1]-x[0])):
        raise ValueError('mesh span must be finite')
    if y.ndim != 2 or not 1 <= y.shape[0] <= 128 or y.shape[1] != x.size:
        raise ValueError('guess must have shape (1..128 states, mesh nodes)')
    p = _array([] if parameters is None else parameters,'parameters')
    if p.ndim != 1 or p.size > 64:
        raise ValueError('parameter guess must be a vector with at most 64 entries')
    n, k = y.shape[0], p.size
    # Bound dense local Jacobian slabs before entering SciPy's sparse factorization.
    # This is a conservative array-size gate, not an operating-system RSS limit.
    if n*max_nodes > 2000000 or n*(n+k)*max_nodes > 2000000:
        raise ValueError('collocation array budget exceeded; reduce max_nodes or dimension')
    counts = dict(rhs=0,boundary=0,rhs_jacobian=0,boundary_jacobian=0,rhs_points=0)
    def charge(kind, points=0):
        api.check_abort()
        if sum(counts[v] for v in ('rhs','boundary','rhs_jacobian','boundary_jacobian')) >= max_calls:
            raise _WorkLimit()
        counts[kind] += 1
        counts['rhs_points'] += points
    def call(fn, args, pp):
        args = [a.copy() for a in args]
        if k:args.append(pp.copy())
        return fn(*args)
    def fun(xx, yy, pp=None):
        charge('rhs',xx.size)
        return _array(call(rhs,(xx,yy),pp),'RHS',(n,xx.size))
    def bc(ya, yb, pp=None):
        charge('boundary')
        return _array(call(boundary,(ya,yb),pp),'boundary',(n+k,))
    def fj(xx, yy, pp=None):
        charge('rhs_jacobian')
        value = call(rhs_jacobian,(xx,yy),pp)
        if not k:return _array(value,'RHS Jacobian',(n,n,xx.size))
        if not isinstance(value,(tuple,list)) or len(value) != 2:
            raise ValueError('parameterized RHS Jacobian must return (df_dy,df_dp)')
        return (_array(value[0],'df_dy',(n,n,xx.size)),_array(value[1],'df_dp',(n,k,xx.size)))
    def bj(ya, yb, pp=None):
        charge('boundary_jacobian')
        value = call(boundary_jacobian,(ya,yb),pp)
        if not isinstance(value,(tuple,list)) or len(value) != 2+bool(k):
            raise ValueError('boundary Jacobian must return two endpoint blocks and an optional parameter block')
        blocks = [_array(value[i],'boundary Jacobian',(n+k,n)) for i in range(2)]
        if k:blocks.append(_array(value[2],'boundary parameter Jacobian',(n+k,k)))
        return tuple(blocks)
    result = BVPSolution(False,'not_started',None,0,None,None,None,None,0,counts,
                         float(tolerance),float(bc_tol),branch_label)
    try:
        out = scipy_bvp(fun,bc,x,y,p=p if k else None,tol=tolerance,bc_tol=bc_tol,
                        max_nodes=max_nodes,fun_jac=fj if rhs_jacobian else None,
                        bc_jac=bj if boundary_jacobian else None)
        result.backend_status=int(out.status);result.iterations=int(out.niter)
        result.reason={0:'converged',1:'node_limit',2:'singular_jacobian',3:'boundary_nonconvergence'}.get(out.status,'backend_failure')
        if not np.isfinite(out.y).all() or not np.isfinite(out.sol.c).all():
            result.reason='nonfinite_candidate'
            return result
        result._mesh=out.x.copy();result._values=out.y.copy()
        result._spline=deepcopy(out.sol)
        result._spline.extrapolate=False
        pp=np.asarray(out.p if k else [],dtype=float)
        if not np.isfinite(pp).all():
            result.reason='nonfinite_parameters'
            return result
        c=context(15)
        result.parameters=NumericArray((k,),tuple(from_point(float(v),15,c,source='BVP parameter estimate; accuracy unproved') for v in pp))
        result.max_rms_residual=float(np.max(out.rms_residuals))
        ends=result._spline(out.x[[0,-1]])
        result.boundary_residual=float(np.max(np.abs(bc(ends[:,0],ends[:,1],pp))))
        # Three independent interior sample positions per final interval. This
        # samples a pointwise defect, not SciPy's quadrature RMS residual estimator.
        fractions=np.array([.21132486540518713,.5,.7886751345948129])
        check=(out.x[:-1,None]+np.diff(out.x)[:,None]*fractions).ravel()
        # Chunk to bound independent-check temporaries even for large final meshes.
        defect=0.
        for start in range(0,check.size,1024):
            xx=check[start:start+1024];yy=result._spline(xx)
            f=fun(xx,yy,pp)
            with np.errstate(over='ignore',invalid='ignore'):
                r=np.abs(result._spline(xx,1)-f)/(1+np.abs(f))
            defect=max(defect,float(np.max(r))) if np.isfinite(r).all() else math.inf
        result.max_scaled_defect=defect;result.defect_samples=int(check.size)
        checks=(math.isfinite(result.max_rms_residual) and result.max_rms_residual <= tolerance
                and result.boundary_residual <= bc_tol and defect <= 5*tolerance)
        result.converged=bool(out.success and checks)
        if out.success and not checks:result.reason='independent_residual_check_failed'
    except _WorkLimit:
        result.reason='callback_limit';result.converged=False
    return result
