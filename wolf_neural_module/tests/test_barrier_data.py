import pytest

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.learning.barrier_data import candidates
from wolfsymb_neural.learning.frontier_context import enumerate_panel
from wolfsymb_neural.search.native import available


def graph():
    return {'family':'f','split':'train','costs':{'root':1000,'up':1200,'end':700,'down':900},
            'edges':[{'id':'a','source':'root','target':'up'},
                     {'id':'b','source':'up','target':'end'},
                     {'id':'c','source':'root','target':'down'},
                     {'id':'d','source':'up','target':'root'}]}


def test_strict_barrier_is_observed_graph_limited_and_requires_profitable_growth():
    g=graph();rows=candidates(g)
    root=next(r for r in rows if r['source']=='root')
    assert root['before']==1000 and root['after']==700 and root['monotone_best']==900
    assert root['steps']==2 and root['scope']=='observed_graph_only'
    assert root['work_penalized_benefit']==pytest.approx(.28)
    assert root==next(r for r in candidates({**g,'edges':list(reversed(g['edges']))}) if r['source']=='root')
    g['edges'].append({'id':'e','source':'down','target':'end'})
    assert not candidates(g)  # The same cost can now be reached without growth.
    with pytest.raises(ValueError):candidates({**g,'split':'validation'})


def test_tiny_gains_cycles_and_one_step_growth_are_not_barrier_targets():
    g=graph();g['costs']['end']=989;g['costs']['down']=995
    assert not candidates(g)  # Two-step work exceeds the small endpoint gain.
    assert not candidates(graph(),min_leaves=1300)
    with pytest.raises(ValueError):candidates(graph(),max_depth=1)


@pytest.mark.skipif(not available('v3'),reason='native v3 optional')
def test_fresh_audited_teacher_profile_is_explicit_and_defaults_stay_legacy():
    expr=kernel.parse('(x^2+y+z)^4+(y-1)^2');budget=Budget(catalogue='v3',max_candidates=2,max_subsets=2)
    row={'expression_cbor':kernel.encode(expr),'proposal_profile':'audit-lazy'}
    raw,_=enumerate_panel(row,budget)
    s=kernel.ws._core.neural.Session();s.search_profile('audit-lazy')
    from wolfsymb_neural.search.native import native_limits
    expected,_=s.enumerate(expr,native_limits(budget));assert raw==expected
    default,_=enumerate_panel({'expression_cbor':row['expression_cbor']},budget)
    old,_=kernel.ws._core.neural.Session().enumerate(expr,native_limits(budget));assert default==old
    with pytest.raises(ValueError):enumerate_panel({**row,'proposal_profile':'typo'},budget)


@pytest.mark.skipif(not available('v3'),reason='native v3 optional')
def test_ancestral_guard_cannot_make_a_standalone_runtime_route_feasible():
    from wolfsymb_neural.learning.barrier_data import admit
    from wolfsymb_neural.learning.inner_partition import freeze,select
    from wolfsymb_neural.search.native import from_raw_action,native_limits
    from wolfsymb_neural.actions import execute
    rows=[{'id':str(i),'component':f'group-{i}','split':'train','family':'f',
           'provenance':{'external_expression_used':False}} for i in range(16)]
    partition=freeze([{k:v for k,v in r.items() if k!='family'} for r in rows],{},identity={})
    parent=select([{k:v for k,v in r.items() if k!='family'} for r in rows],partition,'fit')[0]
    parent={**parent,'family':'f'}
    expr=kernel.parse('1/((x-a)*(x-b))');budget=Budget(seconds=30,catalogue='v3',max_candidates=8,max_subsets=8)
    guards=(*kernel.conditions(expr,budget),*kernel.conditions(kernel.parse('1/(a-b)'),budget))
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    raw,_=session.enumerate(expr,native_limits(budget))
    chosen=next(a for a in raw if a['operation']=='apart' and a['target']==expr and a['variable']==kernel.parse('x'))
    action=from_raw_action(chosen,budget,guards);child=execute(expr,action,budget=budget,conditions=guards)
    assert not kernel.domain_implied(expr,child,budget,kernel.conditions(expr,budget))
    edge={'id':'edge','source':'s','target':'t','action':action}
    graph={'family':'f','split':'train','edges':[edge]}
    candidate={'id':'candidate','family':'f','source':'s','path':[edge],'before':kernel.ws.leaf_count(expr),'after':kernel.ws.leaf_count(child)}
    class Archive:
        def node(self,ident):
            value=expr if ident=='s' else child
            return value,guards,kernel.ws.leaf_count(value)
    result=admit(candidate,graph,parent,partition,Archive(),budget=budget)
    assert result['status']=='excluded' and result['reason']=='runtime_source_domain_cannot_admit'
