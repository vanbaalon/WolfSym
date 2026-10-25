from copy import deepcopy
from dataclasses import replace
import numpy as np
import pytest

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning import targeted_routes as T, controller_data as D, inner_partition as P
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available, native_limits, from_raw_action


def test_teacher_preflight_validates_coupled_trace_limits_without_launching_workers():
    solvers=T.teacher_solvers('local/checkpoint')
    assert all(s.process is None for s in solvers.values())
    assert solvers['b2'].trace_events and solvers['b2'].trace_bytes
    assert solvers['policy'].trace_events==solvers['policy'].trace_bytes==0


def test_fit_sibling_selection_preserves_reservations_and_targets_named_recipes():
    rows = []; index = {}; costs = {}
    groups = [*T.FAILURES, *(f'group-{i}' for i in range(13))]
    for group in groups:
        for i in range(5):
            ident = digest_json([group,i]); descriptor = {'family':T.FAILURES.get(group,'control'), 'instance':i,'component':group}
            rows.append({'id':ident,'component':group,'split':'train','root':ident,
                'provenance':{'source':'original_constructor','external_expression_used':False,'descriptor':descriptor}})
            costs[ident] = (130,200,400,1200,2000)[i]
            index[digest_json(descriptor)] = {'status':'screened', **{k:k+ident for k in ('canonical','renaming','digest')}}
    partition=P.freeze(rows,{},identity={}); confirmation={'cases':[]}
    selected=T.select(rows,partition,costs,index,confirmation)
    assert selected==T.select(rows[::-1],partition,costs,index,confirmation)
    fit={g['canonical_component'] for g in partition['groups'] if g['inner_split']=='fit'}
    assert {r['component'] for r in selected}==fit
    assert all(sum(r['component']==g for r in selected)==(3 if g in T.FAILURES else 2) for g in fit)
    denied=selected[0]
    confirmation={'cases':[{'id':'reserved',**denied['keys']}]}
    refreshed=T.select(rows,partition,costs,index,confirmation)
    assert denied['id'] not in {r['id'] for r in refreshed}
    assert denied['id'] not in {r['id'] for r in T.select(rows,partition,costs,index,{'cases':[]},exclude=[denied['id']])}
    broken=deepcopy(rows)
    for r in broken:
        if r['component']==denied['component']:r['provenance']['student_segments']=[{}]
    with pytest.raises(ValueError,match='missing targeted fit group'):
        T.select(broken,partition,costs,index,{'cases':[]})


@pytest.mark.skipif(not available('v3'),reason='native contrast teachers optional')
def test_contrast_first_moves_get_identical_unguided_deep_budgets_and_masked_padding():
    expr=kernel.parse('(x^2-1)/(x-1)+(y^2-1)/(y-1)')
    budget=Budget(seconds=3,catalogue='v3',max_actions=48,max_states=64,max_depth=8,max_candidates=4,max_subsets=4)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',512)
    raw,_=session.enumerate(expr,native_limits(budget));guards=kernel.conditions(expr,budget)
    required=[from_raw_action(next(a for a in raw if a['operation']==op and a['target']==expr),budget,guards).to_dict()
              for op in ('cancel','together')]
    row={'id':'a'*64,'component':'owned-test','split':'train','expression_cbor':kernel.encode(expr),'conditions':guards,
         'provenance':{'source':'original_constructor'},'proposal_profile':'audit-lazy',
         'required_panel_actions':required,'panel_action_limit':3}
    arrays,case,graph=D.matched(row,budget=budget,panel_size=12,maximum=192)
    assert all(a in case['actions'] for a in required) and len(case['actions'])==3
    observations=[o for o in case['observations'] if 'continuation_budget' in o]
    assert observations and len({digest_json(o['continuation_budget']) for o in observations})==1
    assert observations[0]['continuation_budget']['max_states']==63
    assert all(not o.get('offline_teacher_proposed') and not o.get('guided_actions') for o in observations)
    assert not np.any(arrays['mask'][3:]) and not np.any(arrays['cost_mask'][3:])
    assert case['contrast_panel']['padding_masked']==9
    assert all(n['check']['points']>=8 for n in graph['nodes'])
    assert all(e['exact'] and e['modular']['status'] in ('passed','not_sampled') for e in graph['edges'])
    bad=deepcopy(row);bad['required_panel_actions'][0]=replace(Action.from_dict(required[0]),target='0'*64).to_dict()
    with pytest.raises(VerificationError,match='outside live'):
        D.matched(bad,budget=budget,panel_size=12,maximum=192)
    bad=deepcopy(row);bad['teacher_continuation']=[{'action':required[0],'after':'0'*64}]
    with pytest.raises(ValueError,match='cannot force'):
        D.matched(bad,budget=budget,panel_size=12,maximum=192)


@pytest.mark.skipif(not available('v3'),reason='native contrast teachers optional')
def test_empty_optional_contrast_selection_preserves_the_default_fixed_work_panel():
    row=next(D.contrast_seeds(1))
    budget=replace(D.DEFAULT,catalogue='v3',seconds=2,max_actions=4,max_depth=3,max_candidates=2,max_subsets=2)
    left,a,_=D.matched(row,budget=budget,panel_size=12,maximum=32)
    right,b,_=D.matched({**row,'required_panel_actions':[],'panel_action_limit':12},
                       budget=budget,panel_size=12,maximum=32)
    assert a['actions']==b['actions']
    for key in ('x','mask','benefit','steps','ns2_benefit'):
        np.testing.assert_array_equal(left[key],right[key])
