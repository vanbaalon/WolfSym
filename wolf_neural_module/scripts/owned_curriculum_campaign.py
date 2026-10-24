"""Owned-data campaigns; each invocation is bounded and resumable."""
import argparse
from collections import Counter,defaultdict
from dataclasses import replace
import json
from pathlib import Path
import time

from wolfsymb_neural import kernel
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic,sha
from wolfsymb_neural.serialization import digest_json

ROOT=Path(__file__).resolve().parents[1]


def tranche(staging,*,train=400,validation=100):
    staging=Path(staging);identity=D._manifest(staging/'identity.json');report=D._manifest(staging/'report.json')
    if report['identity']!=digest_json(identity) or report['status']!='complete':raise ValueError('staging identity/incomplete')
    package=ROOT/'src/wolfsymb_neural'
    if any(sha(package/p)!=v for p,v in identity['sources'].items()):raise ValueError('owned source pins differ; do not repin historical data')
    if identity['kernel']!=kernel.provenance():raise ValueError('annotation kernel differs')
    rows=D._manifest(staging/'rows.json');selected=[]
    for role,limit in [('train',train),('validation',validation)]:
        candidates=[r for r in rows if r['split']==role];groups=defaultdict(list)
        for row in candidates:groups[row['provenance']['descriptor']['family']].append(row)
        ordered=[group[i] for i in range(max(map(len,groups.values()),default=0)) for _,group in sorted(groups.items()) if i<len(group)]
        selected.extend(ordered[:limit])
    return selected,{'staging_identity':report['identity'],'staging_report_sha256':sha(staging/'report.json'),
        'row_file_sha256':sha(staging/'rows.json'),'selection':'recipe round-robin before teacher outcomes',
        'requested':{'train':train,'validation':validation},'selected':dict(Counter(r['split'] for r in selected))}


def diagnose(comparison,output):
    report=D._manifest(comparison);by={(o['seed'],o['case'],o['seconds'],o['method']):o for o in report['observations']}
    cases=defaultdict(list);artifacts=0
    for pair in report['pairs']:
        if pair['delta']>=0:continue
        records={}
        for method in ('b2','neural'):
            o=by[(pair['seed'],pair['case'],pair['seconds'],method)];path=(ROOT/o['path_artifact']).resolve()
            if not path.is_relative_to((ROOT/'local').resolve()) or sha(path)!=o['path_sha256']:raise ValueError('loss artifact identity')
            document=D._manifest(path)['document'];replay(document);artifacts+=1
            records[method]={'before':o['before'],'after':o['after'],'actions_attempted':o['actions'],
                'enumeration_complete':document['stats']['enumeration_complete'],
                'verification_failures':o['verification_failures'],'steps':[s['action'] for s in document['trace']],
                'source_digest':document['source_digest'],'path_sha256':o['path_sha256']}
        if records['b2']['source_digest']!=records['neural']['source_digest']:raise ValueError('paired inputs differ')
        cases[pair['case']].append({'seed':pair['seed'],'seconds':pair['seconds'],**records})
    result={'schema':'owned-curriculum-loss-analysis/1','comparison_sha256':sha(comparison),'pairs':sum(map(len,cases.values())),
        'unique_inputs':len(cases),'checked_path_artifacts':artifacts,'cases':dict(cases),'validation_used_for_training':False,
        'finding':'remaining quality losses use collection/quotient continuations deprioritized by guided search',
        'causal_status':'ranking/frontier-order hypothesis; action/variable truncation and schedule not isolated',
        'implementation_response':'broader original TRAIN computations and graph-derived continuation decisions; no copied validation paths'}
    atomic(output,(json.dumps(result,indent=2)+'\n').encode());return result


def probe(dataset,output):
    """Exact within-panel feature aliasing, using TRAIN observations only."""
    import numpy as np
    from wolfsymb_neural.learning.checkpoint import read_tensors
    manifest=D._manifest(Path(dataset)/'dataset.json');examples=[];pairs=0;conflicts=0;panels=0
    for case in manifest['cases']:
        if case['split']!='train' or 'tensors' not in case:continue
        arrays=read_tensors(Path(case.get('artifact_directory',dataset))/'cases'/f'{case["id"]}.safetensors',case['tensors']['shapes'])
        known=np.flatnonzero(arrays['mask']>0);panels+=1
        for position,i in enumerate(known):
            for j in known[position+1:]:
                if not np.array_equal(arrays['x'][i],arrays['x'][j]):continue
                pairs+=1;gap=abs(float(arrays['ns2_benefit'][i]-arrays['ns2_benefit'][j]))
                if gap<=.001:continue
                conflicts+=1
                if len(examples)<20:examples.append({'case':case['id'],'component':case['component'],
                    'actions':[case['actions'][i],case['actions'][j]],'observed_work_penalized_gap':gap})
    result={'schema':'train-feature-aliasing/1','dataset':manifest['id'],'train_panels':panels,'identical_feature_pairs':pairs,
        'conflicting_pairs':conflicts,'examples':examples,'validation_or_test_used':False,
        'architecture_gate':'investigate designated-variable features' if conflicts else 'exact within-panel aliasing not demonstrated; keep current encoder',
        'limitations':['absence of exact collisions does not establish adequate representation or exclude approximate aliasing',
                       'best-known continuation differences can include differing bounded search discoveries']}
    atomic(output,(json.dumps(result,indent=2)+'\n').encode());return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=('prepare','graph','controls','inverse','untrained','losses','probe','audit','yield','audit-tranche'))
    p.add_argument('--staging',type=Path,default=ROOT/'local/round4-owned-staging-v2');p.add_argument('--dataset',type=Path,default=ROOT/'local/round4-owned-teachers-v1')
    p.add_argument('--output',type=Path);p.add_argument('--comparison',type=Path,default=ROOT/'local/round3-controller-student-models-v1/comparison-amortized.json')
    p.add_argument('--base-dataset',type=Path,help='Append TRAIN recipes as a view over this existing garden')
    p.add_argument('--constructor-version',help='Filter original TRAIN sources for graph/yield/audit commands')
    p.add_argument('--acquired',action='store_true',help='Audit only newly acquired cases, including checked student detours')
    p.add_argument('--train',type=int,default=400);p.add_argument('--validation',type=int,default=100)
    p.add_argument('--seconds',type=float,default=3500);p.add_argument('--workers',type=int,default=8);args=p.parse_args();kernel.ws.set_threads(1)
    if args.command=='prepare':
        rows,receipt=tranche(args.staging,train=args.train,validation=args.validation)
        if args.base_dataset:
            if any(r['split']!='train' for r in rows):raise ValueError('augmentation must leave held inputs unchanged')
            held=list(D.rows_from_view(args.base_dataset,split='validation'))
            reserved,isolation=D.reserve([*held,*rows])
            if any(r['id'] not in isolation['keys'] for r in held):raise ValueError('held key unresolved; isolation not established')
            selected={r['id'] for r in reserved if r['split']=='train'}
            rows=[r for r in rows if r['id'] in selected]
            receipt['base_validation_isolation']=isolation
        args.dataset.mkdir(parents=True,exist_ok=True);pin=args.dataset/'inputs.json'
        encoded=(json.dumps({'rows':rows,'receipt':receipt},indent=2)+'\n').encode()
        if pin.exists() and pin.read_bytes()!=encoded:raise ValueError('teacher tranche changed')
        atomic(pin,encoded)
        if args.base_dataset:
            result=D.augment(args.base_dataset,rows,args.dataset,budget=replace(D.DEFAULT,catalogue='v3',max_actions=64,
                max_depth=8,max_candidates=8,max_subsets=8,seconds=5),panel_size=12,maximum=128,seconds=args.seconds,workers=args.workers)
        else:
            result=D.prepare(rows,args.dataset,budget=replace(D.DEFAULT,catalogue='v3',max_actions=64,max_depth=8,max_candidates=8,
                max_subsets=8,seconds=5),panel_size=12,maximum=128,seconds=args.seconds,workers=args.workers)
    elif args.command in ('yield','audit-tranche'):
        from wolfsymb_neural.learning import data_yield
        if args.output is None:raise ValueError('source diagnostics require --output')
        constructor=args.constructor_version or 'owned-extensions/1'
        case_ids=None
        if args.acquired:
            manifest=D._manifest(args.dataset/'dataset.json')
            if 'base_case_ids' not in manifest:raise ValueError('acquisition base case identities missing')
            old=set(manifest['base_case_ids']);case_ids=[r['id'] for r in manifest['cases'] if r['id'] not in old]
        result=(data_yield.summarize(args.dataset,args.output,constructor=constructor) if args.command=='yield'
                else data_yield.audit(args.dataset,args.output,constructor=constructor,seconds=args.seconds,case_ids=case_ids))
    elif args.command=='graph':
        from wolfsymb_neural.learning.graph_views import prepare
        result=prepare(args.dataset,args.output or ROOT/'local/round4-owned-graph-v1',seconds=args.seconds,constructor_version=args.constructor_version)
    elif args.command=='inverse':
        from wolfsymb_neural.learning.inverse_control import prepare
        result=prepare(args.dataset,args.output or ROOT/'local/round4-inverse-control-v1',seconds=args.seconds)
    elif args.command=='controls':
        from wolfsymb_neural.learning.inverse_seeds import seeds
        rows,reservations=D.reserve(list(seeds()),corpora=[ROOT/'local/benchmark-candidate-v3',ROOT/'local/benchmark-coverage-v2-r2'])
        destination=args.output or ROOT/'local/round4-owned-controls-v1';destination.mkdir(parents=True,exist_ok=True)
        atomic(destination/'reservations.json',(json.dumps(reservations,indent=2)+'\n').encode())
        result=D.augment(args.dataset,rows,destination,budget=replace(D.DEFAULT,catalogue='v3',max_actions=64,max_depth=8,
            max_candidates=8,max_subsets=8,seconds=5),panel_size=12,maximum=128,seconds=args.seconds,workers=args.workers)
    elif args.command=='untrained':
        from wolfsymb_neural.learning import controller as M
        destination=args.output or ROOT/'local/round4-untrained-models-v1';result={}
        for seed in (0,1,2):
            result[str(seed)]=M.save(destination/f'seed-{seed}'/'best',M.initialize(seed,0,conditional=True,catalogue='v3'),width=0,
                training={'configuration':{'seed':seed,'width':0,'conditional':True,'untrained_control':True,'fitting_performed':False}})['id']
    elif args.command=='losses':result=diagnose(args.comparison,args.output or ROOT/'reports/round4_loss_analysis.json')
    elif args.command=='probe':result=probe(args.dataset,args.output or ROOT/'reports/round4_feature_probe.json')
    else:
        from wolfsymb_neural.garden.store import GardenStore
        from wolfsymb_neural.garden.audit import audit
        manifest=D._manifest(args.dataset/'dataset.json')
        if not 0<args.seconds<=3600:raise ValueError('audit job bound')
        started=time.monotonic()
        def deadline():
            if time.monotonic()-started>=args.seconds:raise TimeoutError('bounded audit incomplete; no release')
        def progress(record):
            print(json.dumps(record),flush=True)
        with GardenStore(manifest['garden_directory']) as store:
            with kernel.ws.time_limit(args.seconds):checked=audit(store,deadline=deadline,progress=progress)
        result={'garden':checked,'semantic':D.audit_semantics(args.dataset),'labels':D.index_labels(args.dataset)}
        if args.output:atomic(args.output,(json.dumps(result,indent=2)+'\n').encode())
    print(json.dumps({k:v for k,v in result.items() if k in ('status','id','garden','derived_train_decisions','pairs','unique_inputs','checked_path_artifacts')},indent=2))

if __name__=='__main__':main()
