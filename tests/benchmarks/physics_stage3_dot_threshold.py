"""Measure the one-shot storage crossover; packing is inside every timed call."""
import json
import argparse
import hashlib
import random
import statistics
import timeit
from pathlib import Path
import wolfsymb as w

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
args=parser.parse_args()
w.set_threads(4)
rng=random.Random(612);rows=[]
for n in [2,4,8,12,16,24,32,48,64,96,128]:
    a=[[w.number(rng.randrange(-99,100)) for _ in range(n)] for _ in range(n)]
    b=[r[:] for r in a]
    r=dict(n=n,output_entries=n*n)
    for name,compact in [('list',False),('compact_one_shot',True)]:
        fn=lambda:w.matrix_dot(a,b,compact=compact)
        fn();r[name+'_ms']=statistics.median(timeit.repeat(fn,number=30,repeat=7))/30*1000
    rows.append(r);print(r,flush=True)
args.output.write_text(json.dumps(dict(seed=612,
    extension_sha256=hashlib.sha256(Path(w._core.__file__).read_bytes()).hexdigest(),
    runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    protocol='7 warm batches of 30 calls; packing and product included; exact Expr inputs; shared CPU load',
    threshold_entries=256,reason='retain readable small outputs; compact is faster well before this conservative display threshold',
    results=rows),indent=2)+'\n')
