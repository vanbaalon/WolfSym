"""Resumable owned-TRAIN B2 plateau collection and checked teacher export."""
import argparse
from dataclasses import asdict
from pathlib import Path
import time
import numpy as np

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.check import replay
from wolfsymb_neural.errors import ResourceLimit, VerificationError
from wolfsymb_neural.learning import plateau_bridges as B
from wolfsymb_neural.learning.controller_data import _manifest
from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.learning.decision_pilot import read_checked, write_checked
from wolfsymb_neural.learning.failure_coverage import _pin
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.learning.search_diagnostics import GraphArchive
from wolfsymb_neural.serialization import digest_json, load_json
from wolfsymb_neural.actions import execute
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning.arithmetic import Encoder
from wolfsymb_neural.learning.oracle import pack
from wolfsymb_neural.search.native import from_raw_action, native_limits

MODULE=Path(__file__).resolve().parents[1]


def probe(directory,job_seconds=900):
    """Conditional offline-hint headroom on admitted TRAIN decisions; no fit."""
    report=load_json(directory/'report.json');config=report['identity']['config']
    rows=load_json(directory/'teacher-rows.json')
    if sha(directory/'teacher-rows.json')!=report['teacher_rows_sha256']:raise ValueError('bridge teachers changed')
    parameters,checkpoint=M.load(MODULE/config['checkpoint'])
    output=directory/'probe-v2';identity={'schema':B.VERSION+'/probe','source_sha256':sha(__file__),
        'bridge_report_sha256':sha(directory/'report.json'),'policy':checkpoint['id'],'kernel':kernel.provenance(),
        'budgets':[.1,1.0],'discovery_in_allowance':False,'frozen_test_access':False}
    _pin(output/'identity.json',identity);observations=[];ranks=[]
    kernel.ws.set_threads(1);started=time.monotonic()
    with DeadlineSolver(profile='audit-lazy',max_children=512,reuse_admission=True) as baseline, \
         DeadlineSolver(MODULE/config['checkpoint'],profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True) as policy, \
         DeadlineSolver(MODULE/config['checkpoint'],profile='audit-lazy',max_children=512,reserve_every=4,reuse_admission=True,oracle_mode='priority') as oracle:
        for row in rows:
            if time.monotonic()-started+8>=job_seconds:
                print({'status':'checkpointed','observations':len(observations)},flush=True);return
            B.require_train(row);source=kernel.decode(row['expression_cbor']);budget=Budget(seconds=1,**config['budget'])
            raw,_=kernel.ws._core.neural.Session().enumerate(source,native_limits(budget))
            actions=[from_raw_action(a,budget,row['conditions']) for a in raw]
            expert=Action.from_dict(row['teacher_continuation'][0]['action'])
            if expert not in actions:
                ranks.append({'id':row['id'],'status':'expert_outside_fresh_root_catalogue'});continue
            values=M.forward(parameters,Encoder().prepare(source,budget=budget).actions(actions,budget=budget,conditions=row['conditions']))[:,0]
            order=sorted(range(len(actions)),key=lambda i:(-int(np.rint(values[i]/.001)),actions[i].id))
            ranks.append({'id':row['id'],'component':row['component'],'rank':order.index(actions.index(expert))+1,'candidates':len(actions)})
            current=source;hints=[]
            for step in row['teacher_continuation']:
                action=Action.from_dict(step['action']);nodes={kernel.digest(n):n for n in kernel.validate(current,budget)};a=action.arguments
                hints.append({'source':kernel.encode(current),'target':kernel.encode(nodes[action.target]),
                    'variable':kernel.encode(nodes[a.variable]) if a.variable else None,'operation':action.operation,
                    'subset':list(a.subset),'inner_op':a.inner_op,'coeff_op':a.coeff_op})
                current=execute(current,action,budget=budget,conditions=row['conditions'])
                if kernel.digest(current)!=step['after']:raise VerificationError('probe teacher replay differs')
            hint=pack(source,budget,hints)
            for seconds in (.1,1.0):
                b=Budget(seconds=seconds,**config['budget'])
                # Alternate orders deterministically; this remains one post-hoc block.
                arms=[('b2',baseline),('policy',policy),('oracle',oracle)]
                if int(row['id'][:2],16)%2:arms.reverse()
                for method,solver in arms:
                    path=output/'observations'/(digest_json([row['id'],seconds,method])+'.json.gz')
                    if path.exists():envelope=read_checked(path)['envelope']
                    else:
                        options={'_oracle_hint':hint} if method=='oracle' else {}
                        envelope=solver.solve_resident(source,budget=b,**options)
                        if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('bridge probe replay differs')
                        write_checked(path,{'envelope':envelope})
                    observations.append({'id':row['id'],'component':row['component'],'seconds':seconds,'method':method,
                        'before':envelope['result']['complexity_before'],'after':envelope['result']['complexity_after'],
                        'worker_completed':envelope['worker_completed'],'path_replayed':True,
                        'artifact':str(path.relative_to(output)),'sha256':sha(path)})
    by={(r['id'],r['seconds'],r['method']):r for r in observations};comparisons={}
    for comparator in ('b2','policy'):
        comparisons[comparator]={}
        for seconds in (.1,1.0):
            group=[r for r in observations if r['method']=='oracle' and r['seconds']==seconds]
            differences=[(by[r['id'],seconds,comparator]['after']-r['after'])/r['before'] for r in group]
            comparisons[comparator][str(seconds)]={'wins':sum(d>0 for d in differences),'ties':sum(d==0 for d in differences),
                'losses':sum(d<0 for d in differences),'mean_root_normalized_gain':float(np.mean(differences)) if differences else None}
    save(output/'report.json',{'identity':identity,'ranks':ranks,'observations':observations,'comparisons':comparisons,
        'paths_replayed':len(observations),'model_updates':False,'production_promoted':False,
        'limits':['post-hoc TRAIN decision states, not independent inputs','offline hints exclude discovery; conditional headroom only',
                  'fresh-root target selection differs from the original non-root frontier catalogue']})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=900)
    parser.add_argument('--probe',action='store_true')
    args=parser.parse_args()
    if not 0<args.seconds<=3600:raise ValueError('one-hour job bound')
    if args.probe:return probe(args.output,args.seconds)
    config=load_json(MODULE/'configs/performance_round18.json')
    if kernel.ws._core.neural.version()!=config['native_version']:raise ValueError('bridge native runtime differs')
    prepared=load_json(MODULE/config['prepared']/'prepared.json')
    dataset=_manifest(MODULE/config['dataset']/'dataset.json')
    if dataset['id']!=prepared['identity']['dataset']:raise ValueError('bridge dataset differs')
    sources={r['id']:r for r in dataset['cases']}
    cases=[r for r in prepared['cases'] if r['id'] in config['screen_roots']]
    if len(cases)!=len(config['screen_roots']):raise ValueError('bridge roots missing')
    for case in cases:
        row=sources[case['id']]
        B.require_train(row)
        if row['provenance'].get('source')!='original_constructor' or row['root']!=case['root']:
            raise ValueError('bridge root provenance differs')
    identity={'schema':B.VERSION+'/pilot','config':config,'kernel':kernel.provenance(),
        'dataset_sha256':sha(MODULE/config['dataset']/'dataset.json'),
        'prepared_sha256':sha(MODULE/config['prepared']/'prepared.json'),
        'sources':{'script':sha(__file__),'miner':sha(B.__file__)},
        'native_source':load_json(MODULE.parent/'.build/round18-source.json')}
    _pin(args.output/'identity.json',identity)
    budget=Budget(**{**config['budget'],**config['bridge_teacher']})
    started=time.monotonic();records=[];teachers={}
    kernel.ws.set_threads(1)
    with GraphArchive(prepared['garden_directory']) as archive, DeadlineSolver(profile='audit-lazy',max_children=512,
            trace_events=config['trace']['events'],trace_bytes=config['trace']['bytes'],reuse_admission=True) as solver:
        for case in cases:
            ident=case['id'];raw_path=args.output/'observations'/(ident+'.json.gz')
            if time.monotonic()-started+budget.seconds+2>=args.seconds:
                print({'status':'checkpointed','roots':len(records)},flush=True);return
            expr,conditions,_=archive.node(case['root'])
            row={k:sources[ident][k] for k in ('id','component','split','provenance')}
            row.update(expression_cbor=kernel.encode(expr),conditions=conditions)
            if raw_path.exists():envelope=read_checked(raw_path)['envelope']
            else:
                envelope=solver.solve_resident(expr,budget=budget)
                if replay(envelope['result'])!=kernel.decode(envelope['result']['output_cbor']):raise VerificationError('B2 selected path replay differs')
                write_checked(raw_path,{'envelope':envelope,'case':ident,'selected_path_replayed':True})
            mined_path=args.output/'mined'/(ident+'.json.gz')
            if mined_path.exists():record=read_checked(mined_path)['record']
            else:
                try:
                    with kernel.ws.time_limit(min(30,max(.001,args.seconds-(time.monotonic()-started)))):
                        record=B.mine(row,envelope,**config['plateau'])
                    record['audit_status']='checked'
                except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                    record={'case':ident,'component':row['component'],'bridges':[],'episodes':0,'audit_status':'censored','reason':str(error)}
                except VerificationError as error:
                    save(args.output/'QUARANTINED.json',{'case':ident,'reason':str(error)})
                    raise
                write_checked(mined_path,{'record':record,'raw_sha256':sha(raw_path)})
            if read_checked(mined_path)['raw_sha256']!=sha(raw_path):raise ValueError('bridge observation changed')
            for bridge in record['bridges']:teachers.setdefault(bridge['id'],bridge['teacher_row'])
            records.append({'case':ident,'component':row['component'],'before':case['before'],
                'after':envelope['result']['complexity_after'],'worker_completed':envelope['worker_completed'],
                'episodes':record['episodes'],'bridges':len(record['bridges']),'audit_status':record['audit_status'],
                'observation':str(raw_path.relative_to(args.output)),'observation_sha256':sha(raw_path),
                'mined':str(mined_path.relative_to(args.output)),'mined_sha256':sha(mined_path)})
            print({'roots':len(records),'bridges':len(teachers),'case':ident[:12]},flush=True)
    rows=list(teachers.values());save(args.output/'teacher-rows.json',rows)
    bridges=[b for r in records for b in read_checked(args.output/r['mined'])['record']['bridges']]
    report={'schema':identity['schema'],'status':'complete','identity':identity,'roots':len(records),
        'components':len({r['component'] for r in records}),'episodes':sum(r['episodes'] for r in records),
        'verified_bridges':len(rows),'bridge_components':len({r['component'] for r in rows}),
        'multi_step_bridges':sum(b['bridge_steps']>=2 for b in bridges),
        'temporary_growth_bridges':sum(b['teacher_row']['provenance']['temporary_growth'] for b in bridges),
        'frontier_branch_bridges':sum(not b['decision_is_incumbent'] for b in bridges),
        'observed_attempts_avoided':[b['episode']['breakthrough_attempts']-b['episode']['cut_attempts']-b['bridge_steps'] for b in bridges],
        'teacher_rows_sha256':sha(args.output/'teacher-rows.json'),'records':records,
        'frozen_test_access':False,'model_updates':False,'production_promoted':False,
        'limits':['timing-selected TRAIN teachers, not independent roots','offline route replay excludes discovery; not a speedup claim',
                  'unexecuted alternatives stay unknown; new rows need matched sibling teachers before ranking fits']}
    save(args.output/'report.json',report)
    print({k:v for k,v in report.items() if k not in ('identity','records','observed_attempts_avoided')},flush=True)


if __name__=='__main__':main()
