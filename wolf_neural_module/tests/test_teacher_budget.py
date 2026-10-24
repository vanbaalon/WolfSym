from dataclasses import replace
import json

import pytest

from wolfsymb_neural.learning import teacher_budget as A, controller_data as D
from wolfsymb_neural.search.native import available


def queues(count=100):
    return {name:[{'id':f'{name}/{i}','split':'train','component':name,
                   'provenance':{'teacher_allocation':name,'external_expression_used':False}}
                  for i in range(count)] for name in A.SHARES}


def test_consumed_cpu_feedback_balances_variable_costs_instead_of_row_counts():
    q=queues();history=[]
    while rows:=A.wave(q,A.SHARES,history,workers=1,maximum=400,cpu_seconds=200):
        row=rows[0];history.append({'id':row['id'],'cpu_seconds':10 if row['id'].startswith('failure') else 1})
    spent={name:sum(r['cpu_seconds'] for r in history if r['id'].startswith(name)) for name in q}
    total=sum(spent.values())
    assert total>=200
    assert all(abs(spent[k]/total-share)<.05 for k,share in A.SHARES.items())
    assert sum(r['id'].startswith('failure') for r in history)<sum(r['id'].startswith('uniform') for r in history)
    assert A.wave(q,A.SHARES,history,workers=1,maximum=400,cpu_seconds=200)==[]


def test_parallel_reservations_limits_and_exhausted_supply():
    q=queues(3)
    selected=A.wave(q,A.SHARES,[],workers=8,maximum=5,cpu_seconds=10)
    assert len(selected)==len({r['id'] for r in selected})==5
    q['failure']=[]
    history=[]
    while rows:=A.wave(q,A.SHARES,history,workers=8,maximum=100,cpu_seconds=100):
        history.extend({'id':r['id'],'cpu_seconds':1} for r in rows)
    assert len(history)==6
    assert A.wave(q,A.SHARES,history,workers=8,maximum=100,cpu_seconds=100)==[]
    assert A.wave(queues(),A.SHARES,[{'id':'failure/0','cpu_seconds':2}],maximum=1)==[]


def test_invalid_shares_history_and_held_rows_fail_before_dispatch():
    q=queues()
    for history in ([{'id':'missing','cpu_seconds':1}], [{'id':'failure/0','cpu_seconds':float('nan')}],
                    [{'id':'failure/0','cpu_seconds':1}]*2):
        with pytest.raises(ValueError):A.wave(q,A.SHARES,history)
    with pytest.raises(ValueError):A.wave(q,{**A.SHARES,'failure':.8},[])
    q['uniform'][0]['split']='validation'
    with pytest.raises(ValueError,match='TRAIN'):A.wave(q,A.SHARES,[])


@pytest.mark.skipif(not available(),reason='native checked teachers')
def test_real_cpu_wave_resume_keeps_pending_plan_and_reports_soft_overshoot(tmp_path,monkeypatch):
    root=next(D.contrast_seeds(1));base=tmp_path/'base'
    limits=replace(D.DEFAULT,catalogue='v3',seconds=1,max_actions=8,max_depth=3,max_candidates=4,max_subsets=4)
    original=D.prepare;original([root],base,budget=limits,panel_size=12,maximum=128,workers=1)
    _,manifest=D.load(base);directory=tmp_path/'queues';directory.mkdir()
    q={name:[{**root,'id':str(i+1)*64,'provenance':{**root['provenance'],'teacher_allocation':name}}]
       for i,name in enumerate(A.SHARES)}
    (directory/'queues.json').write_text(json.dumps({'dataset_id':manifest['id'],'queues':q}))
    output=tmp_path/'allocation'
    monkeypatch.setattr(D,'prepare',lambda *a,**k:{'status':'checkpointed'})
    paused=A.prepare(base,directory,output,budget=limits,cpu_seconds=.000001,maximum=3,workers=1,seconds=10)
    assert paused['status']=='checkpointed' and not (output/'dataset.json').exists()
    plan=(output/'waves/0000/plan.json').read_bytes()
    monkeypatch.setattr(D,'prepare',original)
    result=A.prepare(base,directory,output,budget=limits,cpu_seconds=.000001,maximum=3,workers=1,seconds=10)
    assert result['status']=='complete' and len(result['history'])==1
    assert result['stop_reason']=='cpu_threshold' and result['cpu_threshold_overshoot_seconds']>0
    assert result['unattributed_interrupted_cpu_possible'] and result['hard_cpu_cap'] is False
    assert (output/'waves/0000/plan.json').read_bytes()==plan
    assert A.prepare(base,directory,output,budget=limits,cpu_seconds=.000001,maximum=3,workers=1,seconds=10)==result
    broken=json.loads(plan);broken['rows'][0]['component']='tampered'
    (output/'waves/0000/plan.json').write_text(json.dumps(broken))
    with pytest.raises(ValueError,match='wave plan'):A.prepare(base,directory,output,budget=limits,cpu_seconds=.000001,maximum=3,workers=1,seconds=10)
