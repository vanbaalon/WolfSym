"""Interleaved full solves for thread-sensitive small and large block controls."""
import json,resource,statistics,hashlib
from pathlib import Path
import physics_n5g_blocks as b
original=(b.ode_radau.Radau,b.ode_radau.Dense,b.ode_radau.coefficients)
def select(v):
    b.w._core.NFloatLUFactor=b.CLASS
    b.ode_radau.Radau,b.ode_radau.Dense,b.ode_radau.coefficients=original
    if v=='parent':b.select(v)
rows=[]
for n,d,s in [(2,50,17),(2,200,41),(20,30,9)]:
    for v in ['parent','blocks']:select(v);b.ivp(n,d,s)
    for i in range(4):
        for v in (['parent','blocks'] if i%2==0 else ['blocks','parent']):
            select(v);rows.append(dict(states=n,digits=d,stages=s,variant=v,**b.ivp(n,d,s)))
    print(n,d,{v:statistics.median(c['seconds'] for c in rows if c['states']==n and c['digits']==d and c['variant']==v) for v in ['parent','blocks']},flush=True)
Path('tests/benchmarks/physics_n5g_full_pairs.json').write_text(json.dumps(dict(scope='interleaved same-process full solve plus 64 full-state outputs; four runs per variant after warm-ups',source_sha256={f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in ['bindings/numeric_lu.hpp','python/wolfsymb/numerics/ode_radau.py','tests/benchmarks/physics_n5g_full_pairs.py']},native_sha256=hashlib.sha256(Path(b.w._core.__file__).read_bytes()).hexdigest(),flint_threads=b.w.get_threads(),cases=rows,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2)+'\n')
