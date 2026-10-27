import time,statistics,json,hashlib
import wolfsymb as w
from wolfsymb.numerics import optimize as o
v=tuple(w.symbols(' '.join('auditH'+str(i) for i in range(300))))
f=sum((i+1)*(x-1)**2 for i,x in enumerate(v))+sum((a-b)**2 for a,b in zip(v,v[1:]))+sum((a-b)**2 for a,b in zip(v,v[2:]))
r=w.find_minimum(f,v,[0]*300);samples=[]
for _ in range(35):
 t=time.perf_counter();r=w.find_minimum(f,v,[0]*300);samples.append(time.perf_counter()-t)
 assert r.converged
h=o._derivatives(f,v)[1]
print(json.dumps(dict(seconds=statistics.median(samples),samples=samples,bandwidth=h.bandwidth,entries=len(h.expressions),layout_sha256=hashlib.sha256(str((h.positions,h.expressions)).encode()).hexdigest())))
