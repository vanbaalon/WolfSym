"""R3a event correctness and full-solve timings; use a sequential process."""
from fractions import Fraction as F
from pathlib import Path
import argparse,hashlib,json,platform,resource,statistics,time
import wolfsymb as w


def run(repeats):
    rows=[];t=w.symbol('r3Time')
    for digits in [30,50,80]:
        for n in [2,20,100]:
            states=[w.symbol(f'r3State{i}') for i in range(n)]
            system=w.ODESystem([1]*n,states,t);g=(states[0]-F(1,4))*(states[0]-F(3,4))
            for mode in ['sign','polynomial']:
                times=[]
                for _ in range(repeats):
                    begin=time.perf_counter();s=w.solve_ivp(system,(0,1),[0]*n,digits=digits,method='Taylor',events=[w.ODEEvent(g,detection=mode)]);times.append(time.perf_counter()-begin)
                assert s.complete and s.steps==1
                assert [float(e.time) for e in s.events]==([.25,.75] if mode=='polynomial' else [])
                rows.append(dict(case='two_crossings',digits=digits,n=n,detection=mode,seconds=times,median_seconds=statistics.median(times),events=[str(e.time) for e in s.events],steps=s.steps,diagnostics=s.event_detection))
    u=w.symbol('r3Nonlinear');system=w.ODESystem([-u*u],[u],t)
    for digits in [30,50]:
        for mode in ['sign','polynomial']:
            times=[]
            for _ in range(repeats):
                begin=time.perf_counter();s=w.solve_ivp(system,(0,1),[1],digits=digits,method='Taylor',events=[w.ODEEvent((u-F(3,4))**2,detection=mode)]);times.append(time.perf_counter()-begin)
            assert s.complete and len(s.events)==(1 if mode=='polynomial' else 0)
            error=abs(s.events[0].time.to_mpmath(s._c)-s._c.mpf(1)/3) if s.events else None
            if error is not None:assert error<s._c.mpf(10)**(-digits+4)
            rows.append(dict(case='nonlinear_grazing',digits=digits,n=1,detection=mode,seconds=times,median_seconds=statistics.median(times),events=[str(e.time) for e in s.events],event_time_error=str(error),steps=s.steps,diagnostics=s.event_detection))
    package=Path(w.__file__).resolve().parent
    sources={str(package/p):hashlib.sha256((package/p).read_bytes()).hexdigest() for p in ['numerics/ode.py','numerics/ode_events.py','numerics/ode_equations.py','numerics/ode_taylor.py']}
    sources[str(Path(w._core.__file__).resolve())]=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest()
    return dict(python=platform.python_version(),platform=platform.platform(),peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,source_sha256=sources,benchmark_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--repeats',type=int,default=5);a=p.parse_args()
    Path(a.output).write_text(json.dumps(run(a.repeats),indent=2)+'\n')
