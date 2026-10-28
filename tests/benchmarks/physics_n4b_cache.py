"""Alternating complete branch timings with only the reference-spline cache toggled."""
import importlib,json,statistics,time,hashlib
from pathlib import Path
import numpy as np
from tests.benchmarks.physics_n4b_continuation import workload,audit
c=importlib.import_module('wolfsymb.numerics.continuation')
cache=c._reference_cache
samples={True:[],False:[]};cpu={True:[],False:[]};outputs={}
try:
    for enabled in (False,True):
        c._reference_cache=cache if enabled else lambda fn:fn
        workload()
    for trial in range(7):
        for enabled in ((False,True) if trial%2==0 else (True,False)):
            c._reference_cache=cache if enabled else lambda fn:fn
            start=time.perf_counter();started_cpu=time.process_time();branch,profiles=workload();cpu[enabled].append(time.process_time()-started_cpu);samples[enabled].append(time.perf_counter()-start)
            audit(branch,profiles);outputs[enabled]=(branch,profiles)
finally:c._reference_cache=cache
assert outputs[True][0].callback_calls==outputs[False][0].callback_calls
assert all(np.array_equal(a,b) for a,b in zip(outputs[True][1],outputs[False][1]))
result={('cached' if enabled else 'uncached'):dict(seconds=times,median_seconds=statistics.median(times),cpu_seconds=cpu[enabled],median_cpu_seconds=statistics.median(cpu[enabled])) for enabled,times in samples.items()}
result['identical_profiles_and_callback_counts']=True
result['sha256']={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ('python/wolfsymb/numerics/continuation.py','tests/benchmarks/physics_n4b_cache.py','tests/benchmarks/physics_n4b_continuation.py')}
Path('tests/benchmarks/physics_n4b_cache_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(result)
