"""Bounded sequential BVP accuracy/refinement and complete-work timings."""
import hashlib
import json
import math
from pathlib import Path
import platform
import resource
import statistics
import time

import numpy as np
import scipy
from scipy.integrate import solve_bvp as scipy_bvp
import wolfsymb as w
from tests.benchmarks.physics_n4a_cases import normalized_mode,layer,unstable,parameters,bratu


def timed(fn,repeats=5):
    fn();samples=[]
    for _ in range(repeats):
        start=time.perf_counter();value=fn();samples.append(time.perf_counter()-start)
    return value,dict(seconds=samples,median_seconds=statistics.median(samples))


def measure(name,kw,truth,expected_parameter=None):
    sample=np.linspace(0,1,501)
    def solve():
        result=w.solve_bvp(**kw,tolerance=1e-7,max_nodes=2000)
        assert result.converged,(name,result.reason,result.max_scaled_defect)
        values=result.sample(sample)
        return result,values
    (result,values),times=timed(solve)
    # Raw SciPy baseline requests the same 501-point full-state output but lacks
    # our boundary/independent defect audit and callback/ownership validation.
    def raw():
        r=scipy_bvp(kw['rhs'],kw['boundary'],kw['mesh'],kw['guess'],p=kw.get('parameters'),
                    fun_jac=kw.get('rhs_jacobian'),bc_jac=kw.get('boundary_jacobian'),tol=1e-7,bc_tol=1e-7,max_nodes=2000)
        assert r.success
        return r.sol(sample)
    raw_values,raw_times=timed(raw)
    assert np.max(np.abs(raw_values-values))<1e-10
    error=float(np.max(np.abs(values[0]-truth(sample))))
    assert error<1e-6,(name,error)
    record=dict(case=name,initial_nodes=len(kw['mesh']),final_nodes=result.mesh.size,
                iterations=result.iterations,callback_counts=result.callback_counts,
                boundary_residual=result.boundary_residual,max_scaled_defect=result.max_scaled_defect,
                max_rms_residual=result.max_rms_residual,max_value_error=error,
                parameters=result.parameters.to_numpy().tolist(),full_output_points=501,
                wolfsymb=times,raw_scipy=raw_times)
    if expected_parameter is not None:
        record['max_parameter_error']=float(np.max(np.abs(result.parameters.to_numpy()-expected_parameter)))
        assert record['max_parameter_error']<1e-7
    return record


def shooting():
    def factory(p,ctx):
        return w.ODESystem(lambda t,y:[y[1],400*(y[0]-math.sin(t))-math.sin(t)],dimension=2)
    def run():
        result=w.shooting_solve(factory,lambda p,ctx:[0,p[0]],
            lambda a,b,p,ctx:[b[0]-ctx.sin(1)],(0,1),[1],digits=15,
            max_iterations=20,ode_options=dict(method='DOP853',rtol=1e-10,atol=1e-10))
        samples=[result(float(x)).to_numpy().tolist() for x in np.linspace(0,1,501)]
        return result,samples
    (result,samples),times=timed(run,3)
    return dict(case='unstable_shooting',times=times,converged=result.converged,
                reason=result.reason,flow_integrations=result.flow_integrations,
                boundary_residual=result.boundary_residual,flow_amplification=result.flow_amplification,
                max_value_error=max(abs(row[0]-math.sin(x)) for row,x in zip(samples,np.linspace(0,1,501))))


def main():
    cases=[]
    for nodes in (20,100,500):
        cases.append(measure('normalized_mode',normalized_mode(nodes),lambda x:np.sqrt(2)*np.sin(np.pi*x),np.array([np.pi**2])))
        cases.append(measure('boundary_layer',layer(nodes),lambda x:(np.exp((x-1)/.01)-np.exp(-100))/(1-np.exp(-100))))
        cases.append(measure('unstable',unstable(nodes),np.sin))
        for count in (1,4,20):
            cases.append(measure('parameters_'+str(count),parameters(count,nodes),lambda x:x,np.arange(1,count+1)))
    refinement=[]
    for tolerance in (1e-4,1e-6,1e-8):
        s=w.solve_bvp(**normalized_mode(20),tolerance=tolerance,max_nodes=4000)
        sample=np.linspace(0,1,501)
        assert s.converged
        refinement.append(dict(tolerance=tolerance,nodes=s.mesh.size,
            parameter_error=abs(float(s.parameters.values[0])-np.pi**2),
            max_value_error=float(np.max(np.abs(s.sample(sample)[0]-np.sqrt(2)*np.sin(np.pi*sample)))),
            max_scaled_defect=s.max_scaled_defect))
    assert refinement[-1]['max_value_error'] < refinement[0]['max_value_error']/100
    result=dict(refinement=refinement,python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,platform=platform.platform(),
                scope='warm whole solve and 501-point full-state interpolation; 5 repetitions; sequential cases; defaults analytic Jacobians where supplied',
                cases=cases,shooting=shooting(),peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    root=Path(__file__).resolve().parents[2]
    files=['python/wolfsymb/numerics/bvp.py','tests/benchmarks/physics_n4a_cases.py','tests/benchmarks/physics_n4a_collocation.py']
    result['sha256']={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files}
    return result


if __name__=='__main__':
    import sys
    result=main()
    Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
