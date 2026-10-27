"""Diagnostic cProfile snapshot; profiling times are not benchmark wall times."""
from pathlib import Path
import argparse,cProfile,hashlib,json,pstats
import wolfsymb as w
from wolfsymb.numerics import optimize as opt
from wolfsymb.numerics.cache import clear_caches
from physics_preparation_traversal import cases
from scipy.optimize import minimize
from scipy.linalg import cho_factor

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True)
    p.add_argument('--case',default='dense600');p.add_argument('--label',required=True);a=p.parse_args()
    call=next(call for name,n,d,call,truth in cases() if name==a.case)
    clear_caches();opt._derivatives.cache_clear()
    profiler=cProfile.Profile();r=profiler.runcall(call)
    assert r.converged and r.stability.classification=='strict_local_minimum'
    stats=pstats.Stats(profiler);rows=[]
    for (path,line,name),(primitive,total,self_time,cumulative,callers) in sorted(stats.stats.items(),key=lambda item:-item[1][3])[:30]:
        path=path.split('/python/wolfsymb/')[-1] if '/python/wolfsymb/' in path else Path(path).name
        rows.append(dict(file=path,line=line,function=name,primitive_calls=primitive,calls=total,self_seconds=self_time,cumulative_seconds=cumulative))
    a.output.write_text(json.dumps(dict(case=a.case,label=a.label,native_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),total_calls=stats.total_calls,total_seconds=stats.total_tt,rows=rows),indent=2)+'\n')
