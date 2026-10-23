import json
from dataclasses import asdict
import pytest

from wolfsymb_neural import Budget, Goal, kernel
from wolfsymb_neural.garden.labels import label_family
from wolfsymb_neural.garden.store import GardenStore
from wolfsymb_neural.garden.seeds import descriptor, expression, protected_templates
from wolfsymb_neural.search.native import available


def test_graph_labels_credit_temporary_growth_and_mask_infeasible_branch(tmp_path):
    with GardenStore(tmp_path) as store:
        with store.db:
            store.db.execute("INSERT INTO families VALUES('f','synthetic','train','canonical','{}','admitted')")
            for node,cost,form in [('s',40,0),('grow',70,0),('good',10,1),('trap',20,0)]:
                store.db.execute('INSERT INTO nodes VALUES(?,?,?,?,?,?)',(node,'blob','[]',cost,form,'{}'))
            store.db.execute("INSERT INTO seeds VALUES('f','s',0)")
            for ordinal,(source,target,action) in enumerate([('s','grow','grow'),('grow','good','finish'),('s','trap','greedy')]):
                store.db.execute('INSERT INTO edges VALUES(?,?,?,?,?,?,?,?,?)',
                                 (str(ordinal),'f',source,target,json.dumps({'id':action}),1,'{}',.01,1))
        ordinary=label_family(store,'f')
        def labels(goal):
            return {json.loads(action)['id']:(q,p,coverage) for action,q,p,coverage in store.db.execute(
                "SELECT l.action,l.q,l.probability,l.coverage FROM labels l JOIN queries q ON q.id=l.query WHERE q.family='f' AND q.source='s' AND q.goal=?",(goal,))}
        q=labels(ordinary['goal'])
        assert q['grow'][0]==pytest.approx(.27) and q['greedy'][0]==pytest.approx(.51)
        assert q['grow'][1]>q['greedy'][1]
        required=label_family(store,'f',Goal(required_form='common_denominator_factored'))
        q=labels(required['goal'])
        assert q['greedy']==(None,0.,'unresolved') and q['grow'][1]==1


def test_seed_sizes_and_historical_test_reservation(tmp_path):
    for index,split in [(0,'train'),(18,'train'),(1,'validation'),(7,'validation')]:
        row=descriptor(index,split=split)
        assert 100<=kernel.ws.leaf_count(expression(row))<=999
    with pytest.raises(ValueError):descriptor(0,split='test')
    p=tmp_path/'manifest.json'
    p.write_text(json.dumps({'identity':{'registry':{'templates':[
        {'split':'test','relationship_group':'irreducible_spectra'}]}}}))
    assert 'quadratic_spectral_sum' in protected_templates([p])


@pytest.mark.skipif(not available(),reason='optional native graph builder')
def test_audited_garden_to_masked_v2_training_tensors(tmp_path):
    np=pytest.importorskip('numpy')
    if kernel.ws._core.neural.version()<'0.1.5':pytest.skip('requires guided graph runtime')
    from wolfsymb_neural.garden.builder import build_family
    from wolfsymb_neural.learning.graph_teacher import prepare
    from wolfsymb_neural.learning.teacher import load_dataset
    from wolfsymb_neural.learning.features import Shape
    budget=Budget(seconds=30,catalogue='v2',max_actions=96,max_candidates=2,max_subsets=8,max_depth=12)
    garden=tmp_path/'garden';output=tmp_path/'data'
    with GardenStore(garden) as store:
        with store.db:
            store.db.execute("INSERT INTO meta VALUES('builder_config',?)",(json.dumps({'seed_mode':'coverage_v2','budget':asdict(budget)}),))
        for split,index in [('train',0),('validation',1)]:
            record=build_family((descriptor(index,split=split),asdict(budget),30,
                                 {'policy':'best_first','teachers':('b2',),'teacher_actions':32}))
            assert 'error' not in record,record
            assert store.admit(record)
    receipt=prepare(garden,output,train=1,validation=1,shape=Shape(nodes=128,actions=128),seconds=60)
    data,manifest=load_dataset(output)
    assert manifest['id']==receipt['id'] and receipt['audit']['passed']
    assert receipt['identity']['catalogue']=='v2'
    for split in ('train','validation'):
        assert np.isfinite(data[split]['cost_target']).all()
        assert data[split]['policy_target'].sum()==pytest.approx(1.)
        assert not data[split]['policy_target'][data[split]['policy_mask']==0].any()
    with pytest.raises(FileExistsError):prepare(garden,output,train=1,validation=1)


def test_modular_checker_validates_each_operand_once(monkeypatch):
    from wolfsymb_neural.garden.checking import check_modular
    before=kernel.parse('(x+y)^3');after=kernel.ws.expand(before)
    original=kernel.validate;calls=[]
    def validate(expr,*args,**kwargs):calls.append(expr);return original(expr,*args,**kwargs)
    monkeypatch.setattr(kernel,'validate',validate)
    result=check_modular(before,after,'0'*64,Budget())
    assert result['status']=='passed' and result['points']==16
    assert calls==[before,after]


def test_padded_node_trimming_preserves_predictions():
    np=pytest.importorskip('numpy')
    from wolfsymb_neural.actions import enumerate_actions
    from wolfsymb_neural.learning.features import encode,batch,trim_batch
    from wolfsymb_neural.learning.model import initialize,forward
    source=kernel.parse('(x+y)^3');actions,_=enumerate_actions(source)
    full=batch([encode(source,actions)])
    trimmed=trim_batch(full)
    assert trimmed['node'].shape[1]<full['node'].shape[1]
    a,b=forward(initialize(),full),forward(initialize(),trimmed)
    for key in a:np.testing.assert_allclose(a[key],b[key],atol=1e-5,rtol=1e-4)
