from pathlib import Path
import json,time,statistics,resource
import wolfsymb as w
x=w.symbol('x');rows=[]
for n in [8,16,32]:
 start=time.perf_counter();s=w.RationalLinearSystem.from_scalar([1]+[0]*(n-1)+[1],x,max_dimension=n);prep=time.perf_counter()-start
 times=[]
 for _ in range(3):
  start=time.perf_counter();r=s.transport([0,1],digits=30);times.append(time.perf_counter()-start)
 assert (s.transport([1,0],digits=30).matrix@r.matrix).contains_identity()
 row=dict(dimension=n,preparation_seconds=prep,seconds=statistics.median(times),requested_digits=30,working_digits=r.working_digits,condition_estimate=r.condition_estimate,inverse_identity=True,process_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss);rows.append(row);print(row,flush=True)
Path('tests/benchmarks/physics_stage10_scale_results.json').write_text(json.dumps(dict(methodology='Constant companion stress to explicit dimension bound32; median of3 full certified transports, inverse enclosure check. No Mathematica speedup claim.',rows=rows),indent=2)+'\n')
