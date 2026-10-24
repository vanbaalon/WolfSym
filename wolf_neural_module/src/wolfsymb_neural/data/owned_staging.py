"""Resumable, outcome-independent owned input selection; one SQLite writer.

The historical collection is regenerated, never repinned. No endpoint, teacher
score, notebook expression, or frozen expression shard is read by selection.
"""
import argparse
from collections import Counter,defaultdict
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import time

from .. import kernel
from ..contracts import Budget
from ..learning.arithmetic import Encoder
from ..serialization import digest_json
from . import owned_curriculum as C
from . import owned_extensions as X
from .authored_extra import _atomic,_pool_loop,_validate_job
from .benchmark_corpus_v2 import _exclusive

VERSION='owned-staging/1'
ROOT=Path(__file__).parents[1]
SOURCES=('data/owned_staging.py','data/owned_curriculum.py','data/owned_extensions.py','data/search_seed_families.py',
         'data/authored_extra_families.py','data/benchmark_v1.py','learning/arithmetic.py',
         'learning/multistep.py','kernel.py','check.py','contracts.py','serialization.py')
LIMITS=Budget(max_nodes=20000,max_terms=20000,max_coefficient_bits=128,max_power=128)


def screen(descriptor,seconds=20):
    """Called only in a disposable subprocess with an external wall deadline."""
    from ..learning.multistep import GuardedChecker
    from .search_seeds import supported,stratum
    from .benchmark_v1 import renaming_fingerprint
    kernel.ws.set_threads(1);start=time.monotonic()
    with kernel.ws.time_limit(seconds):
        constructor = X if descriptor.get('schema') == X.VERSION else C
        row=constructor.row(descriptor);expr=kernel.decode(row['expression_cbor'])
        if supported(expr):raise ValueError('unsupported owned rational input')
        Encoder(entries=0).prepare(expr,budget=LIMITS)
        leaves=kernel.ws.leaf_count(expr)
        if not 20<=leaves<=10000:raise ValueError('outside control/size bounds')
        symbols=kernel.symbols(expr)
        if not symbols:raise ValueError('trivial constant, not a seed')
        if len(symbols)>4:raise ValueError('over four symbols: unresolved isolation key')
        guards=[kernel.decode(c['expression_cbor']) for c in row['conditions']]
        # Feature digits bound source constants; exact evaluation can naturally
        # produce much larger fractions without making those features invalid.
        checker=GuardedChecker(expr,guards,replace(LIMITS,max_coefficient_bits=16384),point_count=8);checker.check(expr)
        canonical=kernel.digest(kernel.canonical_rational(expr))
        key=renaming_fingerprint(expr,seconds=max(.001,seconds-(time.monotonic()-start)))
        return {'status':'screened','row':row,'leaves':leaves,'stratum':stratum(leaves),
                'canonical':canonical,'renaming':key,'digest':kernel.digest(expr),
                'independent_defined_points':8,'seconds':time.monotonic()-start}


def _worker(task):
    try:
        result=subprocess.run([sys.executable,'-m','wolfsymb_neural.data.owned_staging','worker'],input=json.dumps(task['descriptor']),
            text=True,capture_output=True,timeout=task['timeout'],env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'})
        if result.returncode:return {'status':'unresolved','reason':'worker_exit','returncode':result.returncode,'detail':result.stderr[-1000:]}
        return json.loads(result.stdout)
    except subprocess.TimeoutExpired:return {'status':'unresolved','reason':'wall_timeout'}
    except (ValueError,OSError) as error:return {'status':'unresolved','reason':type(error).__name__+': '+str(error)}


def held_keys(corpora):
    keys=set();digests=set();receipts=[]
    for directory in map(Path,corpora):
        path=directory/'corpus.sqlite'
        with sqlite3.connect(f'{path.resolve().as_uri()}?mode=ro',uri=True) as db:
            rows=db.execute("SELECT digest,fingerprint FROM tasks WHERE split!='train'").fetchall()
        keys.update(k for d,k in rows);digests.update(d for d,k in rows)
        receipts.append({'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'key_rows':len(rows)})
    return keys,digests,receipts


def select(results,protected_keys=(),protected_digests=(),*,train=2000,validation=500):
    """Whole ancestry conflicts excluded; canonical equivalents count once.

    Greedy round robin by recipe and size, never by solver success. A retained
    validation construction cannot donate a coefficient variant to training.
    """
    ready=[r for r in results if r['status']=='screened'];bad=set();reasons=[];owners={}
    for item in ready:
        row=item['row'];component=row['component']
        if item['renaming'] in protected_keys or item['digest'] in protected_digests:
            bad.add(component);reasons.append({'component':component,'id':row['id'],'reason':'protected_key'})
        for kind in ('canonical','renaming'):
            previous=owners.setdefault((kind,item[kind]),row)
            if previous['split']!=row['split']:
                training=row if row['split']=='train' else previous
                bad.add(training['component']);reasons.append({'component':training['component'],'id':training['id'],'reason':'cross_partition_equivalence'})
    bins=defaultdict(list)
    for item in ready:
        row=item['row']
        if row['component'] not in bad:
            bins[(row['split'],row['provenance']['descriptor']['family'],item['stratum'])].append(item)
    for group in bins.values():group.sort(key=lambda r:r['row']['id'])
    ordered=[];seen=set();counts=Counter()
    while bins:
        for key in sorted(list(bins)):
            group=bins[key]
            item=group.pop(0)
            if not group:del bins[key]
            if item['renaming'] in seen:continue
            seen.add(item['renaming']);ordered.append(item)
    selected=[]
    for split,quota in [('train',train),('validation',validation)]:
        large=[r for r in ordered if r['row']['split']==split and r['stratum']!='under_100']
        small=[r for r in ordered if r['row']['split']==split and r['stratum']=='under_100']
        controls=min(quota//10,len(large)//9,len(small))
        retained=large[:quota-controls]+small[:controls];selected.extend(retained);counts[split]=len(retained)
    return selected,{'excluded_components':sorted(bad),'rejections':reasons,
        'selection':'recipe/size round robin before teacher outcomes; <=10% small controls',
        'requested':{'train':train,'validation':validation},'selected':dict(counts),
        'shortages':{s:max(0,q-counts[s]) for s,q in [('train',train),('validation',validation)]}}


def run(directory,partition_path,*,count=2500,workers=8,seconds=3500,corpora=(),train=2000,validation=500,constructors='curriculum'):
    _validate_job(workers,seconds);directory=Path(directory);partition_path=Path(partition_path)
    if constructors not in ('curriculum','extensions'):raise ValueError('unknown constructors')
    constructor = X if constructors == 'extensions' else C
    historical=json.loads(partition_path.read_text());partition=historical['identity']['partition']
    keyset,digests,receipts=held_keys(corpora)
    identity={'schema':VERSION,'constructors':constructor.VERSION,'kernel':kernel.provenance(),'historical_partition_sha256':hashlib.sha256(partition_path.read_bytes()).hexdigest(),
        'count':count,'quotas':{'train':train,'validation':validation},'protected':receipts,
        'sources':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in SOURCES}}
    with _exclusive(directory):
        pin=directory/'identity.json'
        if pin.exists() and json.loads(pin.read_text())!=json.loads(json.dumps(identity)):raise ValueError('staging source/kernel/input changed; use a fresh directory')
        _atomic(pin,identity)
        for name in SOURCES:
            path=directory/'sources'/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes((ROOT/name).read_bytes())
        with sqlite3.connect(directory/'staging.sqlite') as db:
            db.execute('CREATE TABLE IF NOT EXISTS cases(id TEXT PRIMARY KEY,descriptor TEXT NOT NULL,result TEXT NOT NULL)')
            known={r[0] for r in db.execute('SELECT id FROM cases')}
            tasks=[{'id':digest_json(d),'descriptor':d,'timeout':25.} for d in constructor.descriptors(partition,count=count)]
            def save(task,result):
                db.execute('INSERT INTO cases VALUES(?,?,?)',(task['id'],json.dumps(task['descriptor']),json.dumps(result)));db.commit()
            def beat():
                db.commit();print(json.dumps({'screened':db.execute('SELECT COUNT(*) FROM cases').fetchone()[0],'total':count}),flush=True)
            _pool_loop(tasks,_worker,save,workers=workers,seconds=seconds,beat=beat,skip=lambda t:t['id'] in known)
            results=[json.loads(r[0]) for r in db.execute('SELECT result FROM cases ORDER BY id')]
        chosen,selection=select(results,keyset,digests,train=train,validation=validation)
        rows=[i['row'] for i in chosen];_atomic(directory/'rows.json',rows)
        summary={'schema':VERSION,'identity':digest_json(identity),'completed':len(results),'planned':count,
            'status':'complete' if len(results)==count else 'checkpointed','screening':dict(Counter(r['status'] for r in results)),
            'exclusions':dict(Counter(r.get('reason','') for r in results if r['status']!='screened')),
            'selection':selection,'frozen_expression_shards_opened':False,'external_expression_used':False,'promotion_ready':False,
            'by_split':{s:{'seeds':sum(r['row']['split']==s for r in chosen),
                'named_recipes':len({r['row']['provenance']['descriptor']['family'] for r in chosen if r['row']['split']==s}),
                'ancestry_components':len({r['row']['component'] for r in chosen if r['row']['split']==s}),
                'strata':dict(Counter(r['stratum'] for r in chosen if r['row']['split']==s))} for s in ('train','validation')},
            'review_sample':[{k:v for k,v in i.items() if k!='row'}|{'id':i['row']['id'],'descriptor':i['row']['provenance']['descriptor']} for i in chosen[:50]]}
        _atomic(directory/'report.json',summary);return summary


def main():
    if sys.argv[1:]==['worker']:
        import resource
        resource.setrlimit(resource.RLIMIT_CORE,(0,0))
        resource.setrlimit(resource.RLIMIT_CPU,(24,25))
        try:result=screen(json.loads(sys.stdin.read(1<<20)))
        except Exception as error:result={'status':'unresolved','reason':type(error).__name__+': '+str(error)[:300]}
        print(json.dumps(result));return
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory');parser.add_argument('--partition',required=True)
    parser.add_argument('--count',type=int,default=2500);parser.add_argument('--seconds',type=float,default=3500)
    parser.add_argument('--workers',type=int,default=8);parser.add_argument('--train',type=int,default=2000);parser.add_argument('--validation',type=int,default=500)
    parser.add_argument('--constructors',choices=('curriculum','extensions'),default='curriculum')
    parser.add_argument('--protected',action='append',default=[]);a=parser.parse_args()
    print(json.dumps(run(a.directory,a.partition,count=a.count,workers=a.workers,seconds=a.seconds,corpora=a.protected,train=a.train,validation=a.validation,constructors=a.constructors),indent=2))

if __name__=='__main__':main()
