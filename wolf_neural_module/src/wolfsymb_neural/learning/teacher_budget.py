"""Feedback allocation of bounded teacher waves using measured job CPU time.

The threshold is soft: a dispatched wave can overshoot it. CPU-dependent input
selection is an acquisition observation, never a mathematical label. Completed
wave plans and case files are durable; an interrupted wave resumes before any
new work is selected. There is one garden writer, inside controller_data.
"""
from collections import Counter, defaultdict
from dataclasses import asdict
import json
import math
from pathlib import Path
import time

from .. import kernel
from ..serialization import digest_json, load_json
from . import controller_data as D
from .checkpoint import atomic, sha, read_tensors
from .data_yield import panel_metrics

VERSION='teacher-cpu-allocation/1'
SHARES={'failure':.5,'uniform':.25,'detour':.25}


def validate(queues, shares, cpu_seconds, maximum, workers):
    if (not queues or set(queues)!=set(shares) or not math.isfinite(cpu_seconds) or not 0<cpu_seconds<=28800
            or type(maximum) is not int or not 1<=maximum<=512 or type(workers) is not int or not 1<=workers<=8
            or any(not math.isfinite(v) or v<=0 for v in shares.values())
            or not math.isclose(sum(shares.values()),1.,abs_tol=1e-9)):
        raise ValueError('teacher CPU allocation bounds/shares')
    ids=[r['id'] for rows in queues.values() for r in rows]
    if len(ids)!=len(set(ids)):raise ValueError('duplicate queue job identity')
    for name,rows in queues.items():
        for row in rows:
            if (row['split']!='train' or row.get('evaluation_only')
                    or row['provenance'].get('external_expression_used') is not False
                    or row['provenance'].get('teacher_allocation')!=name):
                raise ValueError('owned TRAIN allocation required')


def wave(queues, shares, history, *, workers=8, maximum=64, cpu_seconds=120):
    """Weighted virtual CPU progress with reservations for this bounded wave.

    Queue order is fixed before teacher outcomes. Reservations use the mean of
    that queue's last eight completed costs (one CPU-second before observations).
    They control dispatch only; reports charge actual costs, including failures.
    """
    validate(queues,shares,cpu_seconds,maximum,workers)
    by_id={r['id']:name for name,rows in queues.items() for r in rows}
    done=set();spent=Counter();costs=defaultdict(list)
    for item in history:
        ident=item['id'];cpu=item['cpu_seconds']
        if ident in done or ident not in by_id or not math.isfinite(cpu) or cpu<0:
            raise ValueError('invalid CPU allocation history')
        done.add(ident);name=by_id[ident];spent[name]+=cpu;costs[name].append(cpu)
    if sum(spent.values())>=cpu_seconds or len(done)>=maximum:return []
    available={k:[r for r in rows if r['id'] not in done] for k,rows in queues.items()}
    reserved=Counter();chosen=[]
    for _ in range(min(workers,maximum-len(done))):
        names=[k for k,v in available.items() if v]
        if not names:break
        name=min(names,key=lambda k:((spent[k]+reserved[k])/shares[k],k))
        chosen.append(available[name].pop(0))
        recent=costs[name][-8:]
        reserved[name]+=max(.001,sum(recent)/len(recent)) if recent else 1.
    return chosen


def _save(path,value):atomic(path,(json.dumps(value,indent=2)+'\n').encode())


def prepare(base_dataset, queues_directory, output, *, budget, seconds=900, cpu_seconds=120,maximum=64,workers=8):
    if not math.isfinite(seconds) or not 0<seconds<=3600:raise ValueError('one-hour acquisition bound')
    base_dataset,queues_directory,output=map(Path,(base_dataset,queues_directory,output))
    _,base=D.load(base_dataset);document=load_json(queues_directory/'queues.json');queues=document['queues']
    if document['dataset_id']!=base['id']:raise ValueError('queues belong to another dataset')
    validate(queues,SHARES,cpu_seconds,maximum,workers)
    owners={r['component']:r['split'] for r in base['cases']}
    if any(owners.setdefault(r['component'],r['split'])!=r['split'] for rows in queues.values() for r in rows):
        raise ValueError('acquisition ancestry crosses base partitions')
    sources=(__file__,D.__file__,Path(__file__).with_name('data_yield.py'))
    identity={'schema':VERSION,'base_dataset':base['id'],'queues_sha256':sha(queues_directory/'queues.json'),
              'budget':asdict(budget),'shares':SHARES,'cpu_seconds':cpu_seconds,'maximum':maximum,'workers':workers,
              'kernel':kernel.provenance(),'sources':{Path(p).name:sha(p) for p in sources}}
    output.mkdir(parents=True,exist_ok=True);pin=output/'identity.json'
    if pin.exists() and load_json(pin)!=identity:raise ValueError('allocation source/configuration changed; use a fresh output')
    _save(pin,identity)
    for source in sources:atomic(output/'sources'/(sha(source)+'.py'),Path(source).read_bytes())
    started=time.monotonic();history=[];cases=[];index=0;garden_summary=base.get('garden')
    while True:
        directory=output/'waves'/f'{index:04d}';plan=directory/'plan.json'
        chosen=wave(queues,SHARES,history,workers=workers,maximum=maximum,cpu_seconds=cpu_seconds)
        planned={'identity':digest_json(identity),'rows':chosen}
        if plan.exists() and load_json(plan)!=planned:raise ValueError('wave plan changed or corrupted')
        if not chosen:break
        _save(plan,planned)
        remaining=seconds-(time.monotonic()-started)
        if remaining<=1:return {'status':'checkpointed','completed':len(history),'pending_wave':index,'interrupted_cpu_accounting':'partial or lost child work is not attributed; threshold is not a hard CPU cap'}
        result=D.prepare(chosen,directory,budget=budget,panel_size=12,maximum=128,workers=min(workers,len(chosen)),
                         seconds=remaining,garden_directory=base['garden_directory'])
        if result.get('status')=='checkpointed':
            _save(output/'interrupted.json',{'unattributed_child_cpu_possible':True})
            _save(output/'progress.json',{'status':'checkpointed','completed_waves':index,'completed_jobs':len(history),
                  'pending_wave':index,'unattributed_interrupted_cpu_possible':True})
            return load_json(output/'progress.json')
        metadata={r['id']:r for r in result['cases']}
        garden_summary=result['garden']
        for row in chosen:
            case=metadata[row['id']];cpu=case['teacher_cpu_seconds']
            if not math.isfinite(cpu) or cpu<0:raise ValueError('missing measured CPU cost')
            if digest_json(load_json(directory/'cases'/(row['id']+'.json')))!=digest_json(case):raise ValueError('teacher case differs from frozen wave')
            history.append({'id':row['id'],'category':row['provenance']['teacher_allocation'],'cpu_seconds':cpu,
                            'case':str((directory/'cases'/(row['id']+'.json')).resolve()),
                            'sha256':sha(directory/'cases'/(row['id']+'.json'))})
            cases.append({**case,'artifact_directory':str(directory.resolve())})
        _save(output/'progress.json',{'status':'running','completed_waves':index+1,'history':history})
        print(json.dumps({'teacher_jobs':len(history),'teacher_cpu_seconds':sum(r['cpu_seconds'] for r in history)}),flush=True)
        index+=1
    inherited=[{**r,'artifact_directory':str(Path(r.get('artifact_directory',base_dataset)).resolve())} for r in base['cases']]
    old={r['id'] for r in inherited}
    if old & {r['id'] for r in cases}:raise ValueError('acquisition overlaps base case identities')
    manifest={**base,'identity':{**base['identity'],'acquisition':identity},'cases':[*inherited,*cases],
              'base_dataset_id':base['id'],'base_case_ids':[r['id'] for r in inherited],
              'garden':garden_summary,'shared_expression_store':True,'validation_unchanged':True,'promotion_ready':False}
    manifest.pop('id',None);manifest['id']=digest_json(manifest);_save(output/'dataset.json',manifest);D.load(output)
    spent=Counter();informative=Counter();admitted=Counter();attempted=Counter()
    for item,case in zip(history,cases):
        name=item['category'];spent[name]+=item['cpu_seconds'];attempted[name]+=1
        if 'tensors' not in case:continue
        admitted[name]+=1
        arrays=read_tensors(Path(case['artifact_directory'])/'cases'/(case['id']+'.safetensors'),case['tensors']['shapes'])
        informative[name]+=panel_metrics(arrays)['informative_panels']
    total=sum(spent.values());done={r['id'] for r in history}
    report={'schema':VERSION,'status':'complete','identity':identity,'dataset_id':manifest['id'],'history':history,
            'teacher_cpu_seconds':dict(spent),'total_teacher_cpu_seconds':total,
            'actual_cpu_shares':{k:spent[k]/total if total else 0 for k in SHARES},
            'target_share_error':{k:spent[k]/total-SHARES[k] if total else None for k in SHARES},
            'attempted_jobs':dict(attempted),'admitted_panels':dict(admitted),'informative_panels':dict(informative),
            'available_jobs':{k:len(v) for k,v in queues.items()},
            'exhausted_queues':[k for k,v in queues.items() if all(r['id'] in done for r in v)],
            'cpu_threshold_overshoot_seconds':max(0,total-cpu_seconds),
            'stop_reason':'cpu_threshold' if total>=cpu_seconds else 'job_limit' if len(history)>=maximum else 'queues_exhausted',
            'selection_is_cpu_timing_dependent':True,'cpu_scope':'completed teacher jobs, including unresolved and duplicate jobs; setup/admission outside worker excluded',
            'hard_cpu_cap':False,'new_independent_ancestry_claimed':False,'frozen_test_opened':False,'production_promoted':False}
    report['unattributed_interrupted_cpu_possible']=(output/'interrupted.json').exists()
    _save(output/'allocation-report.json',report);return report
