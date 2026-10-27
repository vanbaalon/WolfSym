"""Exploratory preparation probes; no production solver is modified.

Run in an isolated process. Monkeypatches are scoped and restored. Prototype
caches are deliberately single-threaded and machine-only. Timings include all
existing validation; these are not new Mathematica comparisons.
"""
from pathlib import Path
from collections import OrderedDict
from contextlib import contextmanager
from fractions import Fraction
import argparse,cProfile,hashlib,inspect,json,platform,pstats,statistics,subprocess,textwrap,time
import wolfsymb as w
from wolfsymb.numerics import optimize as opt, functions as nf
HERE=Path(__file__).resolve().parent


def case(name,n=0):
    if n:
        variables=w.symbols(' '.join('probe'+str(i) for i in range(n)))
        objective=sum((i+1)*(v-1)**2 for i,v in enumerate(variables))
        if name.startswith('chain'):
            objective+=sum((a-b)**2 for a,b in zip(variables,variables[1:]))
        return lambda:w.find_minimum(objective,variables,[0]*n),variables,objective
    x=w.symbol('probeX')
    return lambda:w.find_minimum((x-1-w.rational(1,10**30))**2,x,1,digits=70,tol='1e-55'),[x],None


def verify(r,n):
    assert r.converged and r.stability.classification=='strict_local_minimum',r
    assert float(r.stability.scaled_violation)==0
    if n:
        assert max(abs(float(v)-1) for v in r.point)<1e-9
        assert abs(float(r.value))<1e-16 and float(r.stability.stationarity)<1e-8
    else:
        c=r.point[0].to_mpmath().context
        assert abs(r.point[0].to_mpmath(c)-1-c.mpf('1e-30'))<c.mpf('1e-55')


def timing(call,n,repeats=7):
    verify(call(),n);samples=[]
    for _ in range(repeats):
        t=time.perf_counter();r=call();samples.append(time.perf_counter()-t);verify(r,n)
    return dict(seconds=statistics.median(samples),samples=samples)


@contextmanager
def prototype(prepared=False,rationals=False,output_cache=False):
    original_eval=nf.NumericFunction._eval_expr
    original=opt._Prepared;original_scalars=(opt.scalar,nf.scalar);cache=OrderedDict()
    def cached(expressions,variables,ctx):
        if ctx.dps>15:return original(expressions,variables,ctx)
        exprs=tuple(expressions) if isinstance(expressions,(list,tuple)) else (expressions,)
        key=(exprs,tuple(variables),ctx.prec)
        if key not in cache:
            cache[key]=original(expressions,variables,ctx)
            if len(cache)>32:cache.popitem(last=False)
        cache.move_to_end(key)
        return cache[key]
    def exact_scalar(value,ctx):
        if isinstance(value,w.Expr) and value.kind=='number':
            f=Fraction(value.to_python())
            return ctx.mpf(f.numerator)/f.denominator
        return original_scalars[0](value,ctx)
    try:
        if output_cache:
            source=textwrap.dedent(inspect.getsource(original_eval))
            old='if len(self._lowered)>=64:self._lowered.clear()'
            assert source.count(old)==1
            source=source.replace(old,'if len(self._lowered)>=max(64,2*len(self._expressions)):self._lowered.clear()')
            namespace={};exec(compile(source,'<output-cache-prototype>','exec'),nf.__dict__,namespace)
            nf.NumericFunction._eval_expr=namespace['_eval_expr']
        if prepared:opt._Prepared=cached
        if rationals:opt.scalar=nf.scalar=exact_scalar
        yield
    finally:
        opt._Prepared=original;opt.scalar,nf.scalar=original_scalars
        nf.NumericFunction._eval_expr=original_eval


def profile(call):
    p=cProfile.Profile();p.enable();call();p.disable()
    stats=pstats.Stats(p);entries=[]
    for (path,line,name),(primitive,calls,selftime,cumulative,_) in stats.stats.items():
        if 'wolfsymb' in path and name in ('__init__','_values','_eval_expr','_compile_program','scalar','_stability','_quadratic_candidate','_derivatives'):
            entries.append(dict(file=path.split('wolfsymb/')[-1],line=line,function=name,calls=calls,self_seconds=selftime,cumulative_seconds=cumulative))
    return sorted(entries,key=lambda e:-e['cumulative_seconds'])[:18]


def run():
    rows=[]
    for name,n in [('diagonal20',20),('diagonal100',100),('diagonal300',300),('chain100',100),('cancellation70',0)]:
        call,variables,objective=case(name,n)
        opt._derivatives.cache_clear()
        t=time.perf_counter();r=call();cold=time.perf_counter()-t;verify(r,n)
        row=dict(name=name,n=n,first_call_seconds=cold,baseline=timing(call,n),profile=profile(call))
        if n:
            h=opt._derivatives(objective,tuple(variables))[1]
            row['hessian_entries']=len(h);row['hessian_nonzeros']=sum(e!=w.number(0) for e in h)
        with prototype(prepared=True):row['reuse_machine_preparation']=timing(call,n)
        with prototype(rationals=True):row['rational_conversion']=timing(call,n)
        with prototype(output_cache=True):row['output_cache']=timing(call,n)
        with prototype(prepared=True,rationals=True,output_cache=True):
            row['combined']=timing(call,n)
            row['combined_profile']=profile(call)
        rows.append(row)
        print(name,[(k,round(row[k]['seconds']*1000,3)) for k in ('baseline','reuse_machine_preparation','output_cache','rational_conversion','combined')])
    # Check reuse across different initial points and objectives, not a solved-answer cache.
    x=w.symbol('probeCross')
    with prototype(prepared=True,rationals=True,output_cache=True):
        for target,initial in [(1,0),(1,7),(-2,3),(1,-6)]:
            r=w.find_minimum((x-target)**2,x,initial)
            assert r.converged and abs(float(r.point[0])-target)<1e-12
    import scipy,numpy,mpmath
    extension=Path(w._core.__file__)
    return dict(source_commit=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),native_sha256=hashlib.sha256(extension.read_bytes()).hexdigest(),python=platform.python_version(),platform=platform.platform(),scipy=scipy.__version__,numpy=numpy.__version__,mpmath=mpmath.__version__,scope='Single-process exploratory monkeypatches; public solver plus existing independent validation. First-call timing clears symbolic derivative cache and includes any lazy backend imports. Seven warm samples. No new Mathematica runs. Prepared cache machine-only, single-threaded; not production-ready.',rows=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    args.output.write_text(json.dumps(run(),indent=2)+'\n')
