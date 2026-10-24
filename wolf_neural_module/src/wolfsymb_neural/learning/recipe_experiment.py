"""Train-only portfolio headroom, then matched deterministic/learned evaluation."""
from dataclasses import asdict
import base64
import json
from pathlib import Path
import time
from .. import kernel,Budget,simplify
from ..check import replay
from ..garden.store import GardenStore
from ..serialization import digest_json,load_json
from . import recipes as R,controller_data as D
from .checkpoint import atomic,sha


def run(dataset,directory,*,seconds=3500,train_count=16,output=None):
    if not 0<seconds<=3600:raise ValueError('one-hour experiment envelope')
    dataset,directory=Path(dataset),Path(directory);directory.mkdir(parents=True,exist_ok=True);started=time.monotonic()
    _,manifest=D.load(dataset);cases=[r for r in manifest['cases'] if 'tensors' in r]
    groups={}
    for row in sorted(cases,key=lambda r:r['id']):
        if row['split']=='train':groups.setdefault(row['component'],[]).append(row)
    selected=[g[i] for i in range(max(map(len,groups.values()),default=0)) for _,g in sorted(groups.items()) if i<len(g)][:train_count]
    budget=Budget(seconds=.2,catalogue='v2',max_actions=256,max_candidates=4,max_subsets=4,max_depth=8,max_terms=20000)
    identity={'dataset_id':manifest['id'],'kernel':kernel.provenance(),'registry':digest_json(R.REGISTRY),'budget':asdict(budget),
              'case_ids':[r['id'] for r in selected],'recipe_source_sha256':sha(Path(R.__file__)),'experiment_sha256':sha(Path(__file__))}
    pin=directory/'identity.json'
    if pin.exists() and load_json(pin)!=identity:raise ValueError('recipe experiment resume identity differs')
    atomic(pin,json.dumps(identity,indent=2).encode());records=[];fit_rows=[]
    with GardenStore(manifest.get('garden_directory',dataset/'garden')) as store:
        def expression(row):
            blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(row['root'],)).fetchone()[0]
            return kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
        for row in selected:
            path=directory/'cases'/f'{row["id"]}.json';expr=expression(row)
            if path.exists():record=load_json(path)
            else:
                if time.monotonic()-started>=seconds:return {'status':'checkpointed','cases':len(records)}
                base=simplify(expr,budget=budget,backend='native')
                if replay(base.to_dict())!=base.value:raise ValueError('recipe teacher B2 replay')
                oracle=R.oracle(expr,budget=budget)
                checked=[]
                for r in oracle['recipes']:
                    if replay(r['trace'])!=kernel.decode(r['trace']['output_cbor']):raise ValueError('recipe primitive replay')
                    checked.append({**{k:v for k,v in r.items() if k!='trace'},'trace':r['trace']['trace'],'output_digest':r['trace']['output_digest']})
                record={'id':row['id'],'root':row['root'],'component':row['component'],'split':'train','before':base.complexity_before,
                        'baseline_after':base.complexity_after,'baseline_seconds':base.stats.elapsed_seconds,
                        'oracle':{**{k:v for k,v in oracle.items() if k!='recipes'},'recipes':checked}}
                atomic(path,(json.dumps(record)+'\n').encode())
            records.append(record);fit_rows.append({**record,'expression_cbor':kernel.encode(expr)})
        headroom=sum(r['oracle']['best_benefit']>1-r['baseline_after']/max(1,r['before'])+1e-9 for r in records)
        selector=None;checkpoint=None
        if headroom:
            selector=R.fit(fit_rows);checkpoint=selector.save(directory/'selector',{'experiment':digest_json(identity),'input_ids':[r['id'] for r in selected]})
        observations=[]
        held=[r for r in cases if r['split']=='validation']
        for index,row in enumerate(held):
            expr=expression(row)
            for allowance in (.1,1.):
                b=Budget(**{**asdict(budget),'seconds':allowance})
                methods=[('b2',lambda:simplify(expr,budget=b,backend='native')),
                         ('deterministic_recipes',lambda:R.search(expr,budget=b))]
                if selector:methods.append(('learned_recipes',lambda:R.search(expr,budget=b,selector=selector)))
                shift=index%len(methods)
                for method,execute in methods[shift:]+methods[:shift]:
                    if time.monotonic()-started>=seconds:return {'status':'checkpointed','teacher_cases':len(records),'evaluations':len(observations)}
                    result=execute()
                    if replay(result.to_dict())!=result.value:raise ValueError('recipe evaluation replay')
                    observations.append({'case':row['id'],'component':row['component'],'seconds':allowance,'method':method,
                        'before':result.complexity_before,'after':result.complexity_after,'actions':result.stats.actions_attempted,
                        'elapsed_seconds':result.stats.elapsed_seconds,'overrun_seconds':result.stats.budget_overrun_seconds})
    report={'schema':'recipe-headroom/2','identity':identity,'teacher_cases':len(records),'oracle_beats_b2_cases':headroom,
            'selector_trained':selector is not None,'selector_checkpoint_id':checkpoint['id'] if checkpoint else None,
            'headroom_gate':'passed_for_pilot' if headroom else 'no_headroom_do_not_train',
            'offline_oracle_total_seconds':sum(r['oracle']['total_seconds'] for r in records),
            'observations':observations,'frozen_test_opened':False,'production_promoted':False,
            'limitations':['offline perfect recipe choice is not deployable speed evidence','small held pilot; kernel calls may overrun','new action library has its own deterministic control']}
    atomic(output or directory/'report.json',(json.dumps(report,indent=2)+'\n').encode());return report
