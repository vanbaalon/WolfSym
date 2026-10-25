from dataclasses import asdict
import pytest

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.actions import execute
from wolfsymb_neural.learning.plateau_bridges import longer
from wolfsymb_neural.search.native import available, native_limits, from_raw_action


def supported():
    return available('v3') and kernel.ws._core.neural.capabilities().get('candidate_context') == 'native-candidate-context/1'


def fixture():
    root=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)')
    budget=Budget(seconds=30,catalogue='v3',max_candidates=64,max_subsets=8)
    original=kernel.conditions(root,budget);session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    raw,_=session.enumerate(root,native_limits(budget))
    first=from_raw_action(next(a for a in raw if a['operation']=='cancel' and a['target']==kernel.parse('(x^2-1)/(x-1)')),budget,original)
    shortcut=from_raw_action(next(a for a in raw if a['operation']=='cancel' and a['target']==root),budget,original)
    noop=from_raw_action(next(a for a in raw if a['operation']=='factor_content' and a['target']==root),budget,original)
    assert execute(root,noop,budget=budget,conditions=original)==root
    child=execute(root,first,budget=budget,conditions=original)
    child_raw,_=session.enumerate(child,native_limits(budget))
    second=from_raw_action(next(a for a in child_raw if a['operation']=='cancel' and a['target']==child),budget,original)
    end=execute(child,second,budget=budget,conditions=original)
    assert end==execute(root,shortcut,budget=budget,conditions=original)
    events=[]

    def emit(kind,source,action=None,**kw):
        e={'sequence':len(events),'kind':kind,'source':kernel.digest(source),'action_id':action.id if action else '',
           'operation':action.operation if action else '', 'outcome':'','child':'','cost':0,'priority':0,'depth':int(source==child),
           'elapsed_seconds':len(events)*.0001}
        if action:e.update(target=action.target,subset=list(action.arguments.subset),variable=action.arguments.variable,
                           inner_op=action.arguments.inner_op,coeff_op=action.arguments.coeff_op)
        e.update(kw);events.append(e)

    emit('expand',root);emit('enumerate',root,cost=len(raw))
    for a in raw:emit('proposal',root,from_raw_action(a,budget,original))
    emit('select',root,noop);emit('attempt',root,noop);emit('result',root,noop,outcome='identity')
    emit('select',root,first);emit('attempt',root,first)
    emit('result',root,first,outcome='checked_child',child=kernel.digest(child),cost=kernel.ws.leaf_count(child))
    emit('incumbent',root,first,child=kernel.digest(child),cost=kernel.ws.leaf_count(child))
    emit('expand',child);emit('enumerate',child,cost=len(child_raw))
    for a in child_raw:emit('proposal',child,from_raw_action(a,budget,original))
    emit('select',child,second);emit('attempt',child,second)
    emit('result',child,second,outcome='checked_child',child=kernel.digest(end),cost=kernel.ws.leaf_count(end))
    emit('incumbent',child,second,child=kernel.digest(end),cost=kernel.ws.leaf_count(end))
    emit('select',root,shortcut);emit('attempt',root,shortcut)
    emit('result',root,shortcut,outcome='checked_child',child=kernel.digest(end),cost=kernel.ws.leaf_count(end))
    row={'id':'longer-fixture','component':'owned-longer','split':'train','expression_cbor':kernel.encode(root),
         'provenance':{'external_expression_used':False}}
    document={'source_cbor':kernel.encode(root),'source_digest':kernel.digest(root),'strategy':'b2','budget':asdict(budget),
              'complexity_before':kernel.ws.leaf_count(root),'check':{'accepted':True},
              'stats':{'decision_trace':{'events':events,'omitted_events':0}}}
    return row,document,shortcut


@pytest.mark.skipif(not supported(),reason='native context optional')
def test_longer_keeps_actual_first_better_later_and_shortest_observed_routes():
    row,doc,_=fixture()
    result=longer(row,{'result':doc},min_attempts=1,min_seconds=0,min_gain=0)
    assert result['schema']=='checked-plateau-bridges/2'
    assert [(b['route_selection'],b['bridge_steps'],b['costs'][-1]) for b in result['bridges']]==[
        ('first_breakthrough',1,14),('best_later_creation_route',2,4),('shortest_observed_route',1,4)]
    for bridge in result['bridges']:
        assert bridge['checks']['endpoint']['accepted'] and bridge['checks']['endpoint']['samples']>=8
        assert all(c['exact_and_independent']['accepted'] and c['modular']['status'] in ('passed','not_sampled') for c in bridge['checks']['edges'])
        assert bridge['teacher_row']['candidate_context']['remaining_depth']>0
        assert bridge['teacher_row']['component']==row['component']
        assert bridge['unknown_alternatives_masked'] and bridge['observed_graph_only']


@pytest.mark.skipif(not supported(),reason='native context optional')
def test_later_shortcut_not_pending_at_cut_is_not_injected():
    row,doc,shortcut=fixture()
    events=[e for e in doc['stats']['decision_trace']['events'] if not (e['kind']=='proposal' and e['action_id']==shortcut.id)]
    for i,e in enumerate(events):e['sequence']=i
    doc['stats']['decision_trace']['events']=events
    result=longer(row,{'result':doc},min_attempts=1,min_seconds=0,min_gain=0)
    assert [(b['bridge_steps'],b['costs'][-1]) for b in result['bridges']]==[(1,14),(2,4)]
    with pytest.raises(ValueError):longer({**row,'split':'validation'},{'result':doc})
    with pytest.raises(ValueError):longer(row,{'result':doc},maximum_per_plateau=4)
