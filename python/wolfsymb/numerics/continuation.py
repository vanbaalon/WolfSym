"""Bounded real one-parameter BVP continuation using a secant PALC constraint.

Original integration of the established Keller pseudo-arclength construction;
BifurcationKit's normalized norm and failed-step control informed the design.
SciPy supplies collocation through our residual-checked solve_bvp adapter.
"""
from copy import deepcopy
from dataclasses import dataclass
import math
import uuid

from .. import api
from ..errors import NumericalPrecisionError
from .bvp import BVPSolution, _array, solve_bvp


@dataclass(frozen=True)
class BVPBranchPoint:
    index: int
    parameter: float
    solution: BVPSolution
    arclength: float
    step_size: float
    correction_norm: float
    arc_residual: float
    tangent_parameter: float | None


@dataclass(frozen=True)
class BVPContinuationAttempt:
    index: int
    step_size: float
    accepted: bool
    reason: str
    iterations: int
    nodes: int
    correction_norm: float | None
    arc_residual: float | None


@dataclass(frozen=True)
class BVPBranch:
    branch_id: str
    points: tuple[BVPBranchPoint, ...]
    attempts: tuple[BVPContinuationAttempt, ...]
    completed: bool
    reason: str
    requested_steps: int
    callback_calls: int
    stored_array_bytes: int
    turning_intervals: tuple[tuple[int, int], ...]
    certified: bool = False


class _CallbackLimit(Exception):
    pass


def _storage(s):
    return sum(a.nbytes for a in (s._mesh, s._values, s._spline.x, s._spline.c))


def _reference_cache(function):
    """Two mesh batches per corrector; no state crosses a continuation step."""
    cache = {}
    def evaluate(x):
        key = x.tobytes()
        if key not in cache:
            if len(cache) == 2:cache.pop(next(iter(cache)))
            cache[key] = function(x)
        return cache[key]
    return evaluate


def continue_bvp(rhs, boundary, first, second, *, steps=40, step_size=.1,
                 min_step=1e-4, max_step=.25, max_retries=8,
                 tolerance=1e-6, max_nodes=1000, max_calls=100000,
                 max_storage_bytes=16*1024*1024, state_scale=None,
                 parameter_scale=1., state_weight=.5, correction_limit=.5,
                 rhs_jacobian=None, boundary_jacobian=None, branch_id=None):
    """Continue two seeds (parameter, BVPSolution) with one real free parameter.

    rhs(x,y,p) -> (n,m), boundary(ya,yb,p) -> (n,), with scalar p.
    Optional rhs_jacobian returns (df_dy[n,n,m], df_dp[n,m]); boundary_jacobian
    returns (dB_dya[n,n], dB_dyb[n,n], dB_dp[n]). Missing derivatives use SciPy
    differences. Reversing the seed order reverses continuation direction.

    The weighted metric is theta/(n*(b-a))*integral(sum((dy/scale)**2))
    + (1-theta)*(dp/parameter_scale)**2. An auxiliary integral state enforces
    the secant hyperplane. Each corrector is checked by solve_bvp and a separate
    Gauss integral. Rejected corrections halve ds; only accepted points persist.
    Turning intervals are sampled parameter-direction changes, not certified
    folds. branch_id identifies this ordered trace, not a unique global branch.
    """
    import numpy as np
    from scipy.integrate import cumulative_trapezoid
    for fn in (rhs, boundary):
        if not callable(fn):raise TypeError('rhs and boundary must be callable')
    for fn in (rhs_jacobian, boundary_jacobian):
        if fn is not None and not callable(fn):raise TypeError('Jacobians must be callable or None')
    for value, name, lo, hi in ((steps,'steps',0,256),(max_retries,'max_retries',0,16),
        (max_nodes,'max_nodes',2,10000),(max_calls,'max_calls',1,1000000),
        (max_storage_bytes,'max_storage_bytes',1,64*1024*1024)):
        if type(value) is not int or not lo <= value <= hi:raise ValueError(f'{name} must be an integer in [{lo},{hi}]')
    for value in (step_size,min_step,max_step,tolerance,parameter_scale,state_weight,correction_limit):
        if type(value) not in (float,int) or not math.isfinite(value) or value <= 0:
            raise ValueError('steps, tolerances, scales and weights must be finite positive machine numbers')
    if not min_step <= step_size <= max_step or tolerance < 1e-12 or not 0 < state_weight < 1 or correction_limit > 1:
        raise ValueError('need min_step <= step_size <= max_step, tolerance >= 1e-12, 0 < state_weight < 1, correction_limit <= 1')
    if branch_id is not None and (not isinstance(branch_id,str) or not 1 <= len(branch_id) <= 128):
        raise ValueError('branch_id must be text of 1..128 characters')
    branch_id = branch_id if branch_id is not None else uuid.uuid4().hex
    seeds=[]
    for seed in (first,second):
        if not isinstance(seed,(tuple,list)) or len(seed)!=2 or not isinstance(seed[1],BVPSolution):
            raise TypeError('each seed must be (scalar parameter, BVPSolution)')
        p=_array(seed[0],'seed parameter')
        if p.ndim:raise ValueError('seed parameter must be scalar')
        s=seed[1]
        if not s.converged or not s.has_candidate or s.working_digits != 15:
            raise NumericalPrecisionError('seeds must be converged real machine BVP solutions')
        if s.parameters is not None and s.parameters.shape not in ((0,),(1,)):
            raise ValueError('additional unknown parameters are unsupported')
        if s.parameters is not None and s.parameters.shape == (1,) and float(s.parameters.values[0]) != float(p):
            raise ValueError('seed parameter disagrees with stored parameter')
        seeds.append((float(p),s))
    p0,s0=seeds[0];p1,s1=seeds[1]
    n=s0._values.shape[0];a,b=s0._mesh[[0,-1]];length=b-a
    if n>=128 or s1._values.shape[0]!=n or not np.array_equal(s1._mesh[[0,-1]],[a,b]):
        raise ValueError('seeds need the same domain and 1..127 physical states')
    if max(s0._mesh.size,s1._mesh.size)>max_nodes or (n+1)*(n+2)*max_nodes>2000000:
        raise ValueError('seed mesh or augmented collocation exceeds the array budget')
    scales=np.ones(n) if state_scale is None else _array(state_scale,'state_scale',(n,))
    if np.any(scales<=0):raise ValueError('state_scale entries must be positive')
    with np.errstate(over='ignore',divide='ignore',invalid='ignore'):
        weights=state_weight/(n*length)/scales**2
        wp=(1-state_weight)/np.float64(parameter_scale)**2
    if not np.isfinite(weights).all() or not np.all(weights>0) or not math.isfinite(wp) or wp<=0:
        raise ValueError('metric scales exceed the machine range')
    stored=_storage(s0)+_storage(s1)
    if stored>max_storage_bytes:raise ValueError('seed arrays exceed max_storage_bytes')
    p0,s0=p0,deepcopy(s0);p1,s1=p1,deepcopy(s1)
    s0.branch_label=branch_id;s1.branch_label=branch_id
    points=[];attempts=[];turns=[];calls=0
    def result(reason):
        api.check_abort()
        return BVPBranch(branch_id,tuple(points),tuple(attempts),reason=='completed',reason,
                         steps,calls,sum(_storage(p.solution) for p in points),tuple(turns))
    def invoke(fn,*args):
        nonlocal calls
        api.check_abort()
        if calls>=max_calls:raise _CallbackLimit()
        calls+=1
        return fn(*(v.copy() if isinstance(v,np.ndarray) else v for v in args))
    def f(x,y,p):return _array(invoke(rhs,x,y,p),'RHS',(n,x.size))
    def bc(ya,yb,p):return _array(invoke(boundary,ya,yb,p),'boundary',(n,))
    # Four Gauss points integrate products of two cubic splines exactly (degree 6)
    # on the union of their interval partitions, up to floating-point roundoff.
    gx,gw=np.polynomial.legendre.leggauss(4)
    def integral(function,meshes):
        knots=np.unique(np.concatenate(meshes));total=0.
        for start in range(0,knots.size-1,256):
            left=knots[start:min(start+256,knots.size-1)];right=knots[start+1:start+1+left.size]
            xx=((left+right)[:,None]/2+(right-left)[:,None]*gx/2).ravel()
            vals=np.asarray(function(xx)).reshape(-1,4)
            total+=float(np.sum(vals*gw*(right-left)[:,None]/2))
        if not math.isfinite(total):raise NumericalPrecisionError('nonfinite continuation metric')
        return total
    def norm(dy,dp,meshes):
        v=integral(lambda xx:np.sum(weights[:,None]*dy(xx)**2,axis=0),meshes)+wp*dp**2
        if not math.isfinite(v) or v<0:raise NumericalPrecisionError('invalid continuation norm')
        return math.sqrt(v)
    pending=None
    try:
        for p,s in ((p0,s0),(p1,s1)):
            ends=s._spline(np.array([a,b]))
            br=float(np.max(np.abs(bc(ends[:,0],ends[:,1],p))))
            defect=0.
            for start in range(0,s._mesh.size-1,256):
                left=s._mesh[start:min(start+256,s._mesh.size-1)]
                right=s._mesh[start+1:start+1+left.size]
                xx=(left[:,None]+(right-left)[:,None]*np.array([.2113248654,.5,.7886751346])).ravel()
                ff=f(xx,s._spline(xx),p)
                rr=np.abs(s._spline(xx,1)-ff)/(1+np.abs(ff))
                defect=max(defect,float(np.max(rr))) if np.isfinite(rr).all() else math.inf
            if br>tolerance or defect>5*tolerance:
                raise NumericalPrecisionError('seed fails supplied problem residual checks')
        distance=norm(lambda x:s1._spline(x)-s0._spline(x),p1-p0,[s0._mesh,s1._mesh])
        if distance<=1e-12:raise ValueError('seeds are indistinguishable in the supplied metric')
        points=[BVPBranchPoint(0,p0,s0,0.,0.,0.,0.,None),
                BVPBranchPoint(1,p1,s1,distance,0.,0.,0.,(p1-p0)/distance)]
        ds=float(step_size)
        last_sign=int(np.sign(p1-p0));last_change_index=1
        for _ in range(steps):
            api.check_abort()
            p0,s0=points[-2].parameter,points[-2].solution
            p1,s1=points[-1].parameter,points[-1].solution
            distance=norm(lambda x:s1._spline(x)-s0._spline(x),p1-p0,[s0._mesh,s1._mesh])
            if distance<=1e-12:return result('degenerate_secant')
            tp=(p1-p0)/distance
            @_reference_cache
            def reference(x):
                current=s1._spline(x)
                return current,(current-s0._spline(x))/distance
            def tangent(x):return reference(x)[1]
            def aug_rhs(x,y,p):
                current,ty=reference(x)
                return np.vstack((f(x,y[:n],float(p[0])),np.sum(weights[:,None]*(y[:n]-current)*ty,axis=0)))
            def aug_bc(ya,yb,p):
                return np.r_[bc(ya[:n],yb[:n],float(p[0])),ya[n],yb[n]+wp*(p[0]-p1)*tp-ds]
            def aug_jac(x,y,p):
                raw=invoke(rhs_jacobian,x,y[:n],float(p[0]))
                if not isinstance(raw,(tuple,list)) or len(raw)!=2:raise ValueError('RHS Jacobian needs (df_dy,df_dp)')
                jy=_array(raw[0],'df_dy',(n,n,x.size));jp=_array(raw[1],'df_dp',(n,x.size))
                j=np.zeros((n+1,n+1,x.size));q=np.zeros((n+1,1,x.size))
                j[:n,:n]=jy;j[n,:n]=weights[:,None]*tangent(x);q[:n,0]=jp
                return j,q
            def aug_bcjac(ya,yb,p):
                raw=invoke(boundary_jacobian,ya[:n],yb[:n],float(p[0]))
                if not isinstance(raw,(tuple,list)) or len(raw)!=3:raise ValueError('boundary Jacobian needs three blocks')
                ja=np.zeros((n+2,n+1));jb=ja.copy();jp=np.zeros((n+2,1))
                ja[:n,:n]=_array(raw[0],'dB_dya',(n,n));jb[:n,:n]=_array(raw[1],'dB_dyb',(n,n))
                jp[:n,0]=_array(raw[2],'dB_dp',(n,));ja[n,n]=1;jb[n+1,n]=1;jp[n+1,0]=wp*tp
                return ja,jb,jp
            for retry in range(max_retries+1):
                mesh=s1._mesh
                current,ty=reference(mesh);pred=current+ds*ty;predp=p1+ds*tp
                z=cumulative_trapezoid(ds*np.sum(weights[:,None]*ty**2,axis=0),mesh,initial=0.)
                pending=(len(points),ds)
                out=solve_bvp(aug_rhs,aug_bc,mesh,np.vstack((pred,z)),parameters=[predp],
                    rhs_jacobian=aug_jac if rhs_jacobian is not None else None,
                    boundary_jacobian=aug_bcjac if boundary_jacobian is not None else None,
                    tolerance=tolerance,max_nodes=max_nodes,max_calls=max(1,max_calls-calls),branch_label=branch_id)
                pending=None
                reason=out.reason;error=None;arc=None
                if out.converged:
                    cp=float(out.parameters.values[0]);meshes=[s0._mesh,s1._mesh,out._mesh]
                    arc=abs(integral(lambda x:np.sum(weights[:,None]*(out._spline(x)[:n]-s1._spline(x))*tangent(x),axis=0),meshes)+wp*(cp-p1)*tp-ds)
                    error=norm(lambda x:out._spline(x)[:n]-s1._spline(x)-ds*tangent(x),cp-predp,meshes)
                    if arc>tolerance:reason='arc_residual'
                    elif error>correction_limit*ds:reason='correction_too_large'
                    else:reason='accepted'
                accepted=reason=='accepted'
                attempts.append(BVPContinuationAttempt(len(points),ds,accepted,reason,out.iterations,
                    0 if not out.has_candidate else out._mesh.size,error,arc))
                if accepted:
                    # Drop the auxiliary integral from retained dense output; the
                    # physical solution keeps scalar p and augmented audit bounds.
                    out._values=out._values[:n].copy();out._spline.c=out._spline.c[:,:,:n].copy()
                    extra=_storage(out)
                    if stored+extra>max_storage_bytes:
                        attempts[-1]=BVPContinuationAttempt(len(points),ds,False,'storage_limit',out.iterations,out._mesh.size,error,arc)
                        return result('storage_limit')
                    chord=norm(lambda x:out._spline(x)-s1._spline(x),cp-p1,meshes)
                    index=len(points)
                    points.append(BVPBranchPoint(index,cp,out,points[-1].arclength+chord,ds,error,arc,(cp-p1)/chord))
                    stored+=extra
                    sign=int(np.sign(cp-p1)) if abs(cp-p1)>1e-12*parameter_scale else 0
                    if sign:
                        if last_sign and sign!=last_sign:turns.append((last_change_index-1,index))
                        last_sign=sign;last_change_index=index
                    ds=min(max_step,ds*1.25) if error<.1*ds else max(min_step,ds*.8) if error>.25*ds else ds
                    break
                if reason=='callback_limit':return result('callback_limit')
                if retry==max_retries:return result('retry_limit')
                if ds/2<min_step:return result('minimum_step')
                ds/=2
        return result('completed')
    except _CallbackLimit:
        if pending is not None:
            attempts.append(BVPContinuationAttempt(*pending,False,"callback_limit",0,0,None,None))
        return result('callback_limit')
