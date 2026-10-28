"""Bounded sequential branch workloads, including all retained profile output."""
import hashlib,json,platform,resource,statistics,time
from pathlib import Path
import numpy as np
import scipy
import wolfsymb as w
from examples.bratu_continuation import seeds,rhs,boundary,rhs_jacobian,boundary_jacobian


def workload(nodes=40,step=.2,steps=24,analytic=True):
    # Include both seed solves, the entire path and 501-point physical-state output
    # for every accepted point. Oracle checks are outside the timed region.
    initial=seeds(nodes)
    kwargs=dict(rhs_jacobian=rhs_jacobian,boundary_jacobian=boundary_jacobian) if analytic else {}
    branch=w.continue_bvp(rhs,boundary,*initial,steps=steps,step_size=step,min_step=step,max_step=step,
                         tolerance=1e-7,branch_id='bratu-benchmark',**kwargs)
    profiles=[p.solution.sample(np.linspace(0,1,501)) for p in branch.points]
    return branch,profiles


def audit(branch,profiles):
    assert branch.completed and branch.turning_intervals
    p_error=0.;state_error=0.;x=np.linspace(0,1,501)
    for point,profile in zip(branch.points,profiles):
        mid=point.solution.sample(.5)[0];t=2*np.arccosh(np.exp(max(0.,mid)/2))
        exact=np.vstack((2*np.log(np.cosh(t/2)/np.cosh(t*(x-.5))),-2*t*np.tanh(t*(x-.5))))
        state_error=max(state_error,float(np.max(np.abs(profile-exact))))
        p_error=max(p_error,abs(point.parameter-2*t*t/np.cosh(t/2)**2))
    assert p_error<1e-6 and state_error<1e-6,(p_error,state_error)
    return dict(max_parameter_error=p_error,max_state_error=state_error)


def run():
    rows=[]
    for nodes,analytic in ((20,True),(100,True),(500,True),(40,True),(40,False)):
        workload(nodes,analytic=analytic);times=[];cpu=[]
        for _ in range(5):
            start=time.perf_counter();started_cpu=time.process_time();branch,profiles=workload(nodes,analytic=analytic);cpu.append(time.process_time()-started_cpu);times.append(time.perf_counter()-start)
        row=dict(initial_nodes=nodes,analytic_jacobians=analytic,seconds=times,median_seconds=statistics.median(times),cpu_seconds=cpu,median_cpu_seconds=statistics.median(cpu),
            points=len(branch.points),attempts=len(branch.attempts),callback_calls=branch.callback_calls,
            final_nodes=branch.points[-1].solution.mesh.size,stored_array_bytes=branch.stored_array_bytes,
            turning_intervals=branch.turning_intervals,**audit(branch,profiles))
        rows.append(row)
    refinement=[]
    for step,steps in ((.2,24),(.1,48),(.05,96)):
        branch,profiles=workload(step=step,steps=steps);audit(branch,profiles)
        lo,hi=branch.turning_intervals[0]
        refinement.append(dict(step=step,points=len(branch.points),lower_amplitude=float(branch.points[lo].solution.sample(.5)[0]),
            upper_amplitude=float(branch.points[hi].solution.sample(.5)[0])))
    branch,profiles=workload()
    path=[dict(index=p.index,parameter=p.parameter,amplitude=float(p.solution.sample(.5)[0]),
               arclength=p.arclength,step=p.step_size,arc_residual=p.arc_residual,
               correction_norm=p.correction_norm,boundary_residual=p.solution.boundary_residual,
               defect=p.solution.max_scaled_defect) for p in branch.points]
    files=['python/wolfsymb/numerics/continuation.py','examples/bratu_continuation.py',
           'tests/benchmarks/physics_n4b_continuation.py']
    return dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),
        scope='two seed solves, 24 continuation steps, 501-point full-state output at every accepted point; 5 warm repetitions',
        cases=rows,refinement=refinement,path=path,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        sha256={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in files})


if __name__=='__main__':
    result=run();Path('tests/benchmarks/physics_n4b_results.json').write_text(json.dumps(result,indent=2)+'\n')
    for row in result['cases']:print(row['initial_nodes'],row['analytic_jacobians'],row['median_seconds'],row['max_state_error'])
    print('Peak MiB',result['peak_rss_bytes']/1024**2)
