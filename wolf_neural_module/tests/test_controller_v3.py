"""New contract, typed interactions and checked v3 guidance."""
from dataclasses import replace
import numpy as np
import pytest
from wolfsymb_neural import kernel,Budget,simplify
from wolfsymb_neural.actions import enumerate_actions
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import arithmetic as A,controller as M,reversible
from wolfsymb_neural.search.native import available,native_limits,from_raw_action

NATIVE=available('v3') and hasattr(kernel.ws._core.neural,'controller_predict_typed')


def test_v3_checkpoint_is_distinct_and_never_pads_v2(tmp_path):
    p=M.initialize(7,0,conditional=True,catalogue='v3')
    m=M.save(tmp_path,p,width=0);loaded,_=M.load(tmp_path)
    assert (m['features'],m['dimension'],m['schema'],m['action_version'])==('arithmetic-relations/5',413,'arithmetic-controller/4','rational-macros/3')
    assert loaded['policy.op'].shape==(393,11)
    expr=kernel.parse('x^3+2*x^2+3*x+4');budget=Budget(catalogue='v3')
    actions,_=enumerate_actions(expr,budget=budget)
    x=A.Encoder().prepare(expr).actions(actions,budget=budget)
    for row,action in zip(x,actions):assert row[412]==(action.operation=='horner')
    with pytest.raises((ValueError,IndexError)):M.forward(M.initialize(),x)
    with pytest.raises(ValueError,match='catalogue'):A.Encoder().prepare(expr).actions(actions,budget=replace(budget,catalogue='v2'))


@pytest.mark.skipif(not NATIVE,reason='typed native inference required')
@pytest.mark.parametrize('catalogue',['v2','v3'])
@pytest.mark.parametrize('width',[0,32,64])
def test_typed_numpy_native_scores_and_candidate_correspondence(catalogue,width):
    expr=kernel.parse('(x^3+2*x^2+3*x+4)/(y+1)+x/(y+2)');b=Budget(catalogue=catalogue,max_candidates=6,max_subsets=4)
    rows,_=kernel.ws._core.neural.Session().controller_panel(expr,native_limits(b));actions=[from_raw_action(r,b) for r in rows]
    x=A.Encoder().prepare(expr).actions(actions,budget=b)
    np.testing.assert_allclose(x,[r['features'] for r in rows],atol=1e-6,rtol=1e-6)
    assert [a.id for a in actions]==[r['action_id'] for r in rows]
    p=M.initialize(3,width,conditional=True,catalogue=catalogue)
    rng=np.random.default_rng(9)
    for name in ('op','inner','coeff'):p['policy.'+name][:]=rng.normal(0,.025,p['policy.'+name].shape)
    native=kernel.ws._core.neural.controller_predict_typed(width,p['input.w'].ravel().tolist(),p['input.b'].tolist(),p.get('output.w',np.array([])).ravel().tolist(),p.get('output.b',np.array([])).tolist(),x.shape[-1],*[p['policy.'+n].ravel().tolist() for n in ('op','inner','coeff')],x.tolist())
    np.testing.assert_allclose(M.forward(p,x),native,atol=1e-5,rtol=1e-4)


@pytest.mark.skipif(not NATIVE,reason='typed native inference required')
def test_v3_native_lazy_policy_actually_selects_horner(tmp_path):
    p=M.initialize(0,0,conditional=True,catalogue='v3');p['input.w'][:]=0;p['input.b'][:]=[0,-20,0]
    p['policy.op'][-1,-1]=1
    M.save(tmp_path,p,width=0);policy=M.ControllerPolicy(tmp_path,amortized=False)
    expr=kernel.parse('x^3+2*x^2+3*x+4');b=Budget(catalogue='v3',seconds=10,max_actions=1,max_candidates=1,max_subsets=1)
    result=simplify(expr,strategy='neural',model=policy,budget=b,backend='native')
    assert not result.fallback_reason and result.stats.controller_calls>=1
    assert result.stats.pending_queued>0 and result.trace[0].action.operation=='horner'
    assert result.complexity_after<result.complexity_before and replay(result.to_dict())==result.value
    mismatch=simplify(expr,strategy='neural',model=policy,budget=replace(b,catalogue='v2'),backend='native')
    assert mismatch.fallback_reason and mismatch.stats.controller_calls==0


def test_original_seed_groups_are_reproducible_and_partitioned():
    rows=list(reversible.seeds(2));roles={}
    assert len(rows)==24 and len({r['id'] for r in rows})==24
    for row in rows:
        assert reversible.regenerate(row['provenance'])==row
        assert roles.setdefault(row['component'],row['split'])==row['split']
        assert row['provenance']['external_expression_used'] is False
        assert kernel.validate(kernel.decode(row['expression_cbor']),Budget())


def test_domain_implication_requires_an_exact_factor_argument():
    b=Budget(catalogue='v3')
    assert kernel.domain_implied(kernel.parse('1/(x^2-1)'),kernel.parse('1/(x-1)'),b)
    assert kernel.domain_implied(kernel.parse('1/(2*x+2)'),kernel.parse('1/(x+1)^3'),b)
    assert not kernel.domain_implied(kernel.parse('1/(a*x+b)'),kernel.parse('1/a'),b)
    assert not kernel.domain_implied(kernel.parse('x'),kernel.parse('1/y'),b)
    from wolfsymb_neural.errors import ResourceLimit
    with pytest.raises(ResourceLimit):kernel.domain_implied(kernel.parse('1/(x^2-1)'),kernel.parse('1/(x-1)'),b,deadline=lambda:(_ for _ in ()).throw(ResourceLimit('wall_time')))


@pytest.mark.skipif(not NATIVE,reason='native v3 domain checks required')
def test_content_sign_and_fractional_coefficients_have_native_parity():
    from wolfsymb_neural.contracts import ActionArguments
    rng=np.random.default_rng(17);b=Budget(catalogue='v3');session=kernel.ws._core.neural.Session()
    for _ in range(60):
        c=[int(x) for x in rng.integers(-9,10,6)]
        expr=kernel.parse(f'{c[0]}/3*x^2+{c[1]}/5*x+{c[2]}/7+{c[3]}/2*y^2+{c[4]}*y+{c[5]}*x*y')
        if expr.kind!='add':continue
        assert session.apply(expr,expr,'factor_content',native_limits(b))==kernel.transform(expr,'factor_content',ActionArguments(),10000)


def test_cached_source_verification_matches_independent_reference():
    from wolfsymb_neural.check import EndpointVerifier,verify
    expr=kernel.parse('x^3+3*x^2+3*x+1');b=Budget()
    verifier=EndpointVerifier(expr,b)
    for after in (kernel.parse('(x+1)^3'),kernel.horner(expr,kernel.parse('x'))):
        assert verifier.check(after)==verify(expr,after,budget=b)
    assert len(verifier.points)==8


@pytest.mark.skipif(not NATIVE,reason='native incumbent protocol required')
def test_final_timeout_preserves_earlier_independently_checked_incumbent(monkeypatch):
    from wolfsymb_neural.search import native
    from wolfsymb_neural.errors import ResourceLimit
    expr=kernel.parse('x^3+3*x^2+3*x+1');b=Budget(catalogue='v3',seconds=10,max_actions=6,max_candidates=1)
    module=kernel.ws._core.neural;raw=module.Session().search(expr,native_limits(b),'leaf_count','b2','')
    assert raw['value']!=expr and raw['trace']
    actions,_=module.Session().enumerate(expr,native_limits(b));horner=next(a for a in actions if a['operation']=='horner' and a['target']==expr)
    earlier=kernel.horner(expr,kernel.parse('x'));final=kernel.parse('(x+1)^3')
    raw={**raw,'value':earlier,'best_checked':earlier,'cost_after':kernel.ws.leaf_count(earlier),'trace':[{**horner,'after':earlier}]}
    original=native.EndpointVerifier.check
    def check(self,after,**kwargs):
        if after==final:raise ResourceLimit('wall_time')
        return original(self,after,**kwargs)
    monkeypatch.setattr(native.EndpointVerifier,'check',check)
    class Session:
        def set_incumbent_callback(self,callback):self.callback=callback
        def search(self,*args):
            self.callback(raw)
            return {**raw,'value':final,'best_checked':final,'cost_after':kernel.ws.leaf_count(final)}
    session=Session();result=native.search(expr,budget=b,session=session)
    assert result.value==earlier and result.check.samples==8 and result.trace
    assert result.stop_reason=='verified_incumbent_after_verification_limit'
    assert not result.search_complete and session.callback is None
    assert replay(result.to_dict())==earlier


@pytest.mark.skipif(not NATIVE,reason='parent checked adapter required')
@pytest.mark.parametrize('catalogue',['v1','v2','v3'])
@pytest.mark.parametrize('text',['(x^2-1)/(x-1)','x^3+2*x^2+3*x+4','(w+(x^2-1)/(x-1))*(z+(x^2-1)/(x-1))'])
def test_parent_owned_search_retains_typed_module_trace(catalogue,text):
    module=kernel.ws._core.neural
    if not hasattr(module.Session,'parent_search'):pytest.skip('parent adapter unavailable')
    b=Budget(catalogue=catalogue,seconds=10,max_actions=32,max_depth=3,max_candidates=3,max_subsets=3)
    expr=kernel.parse(text)
    ref=module.Session().search(expr,native_limits(b),'leaf_count','b2','')
    result=module.Session().parent_search(expr,native_limits(b),'leaf_count','')
    assert result['value']==ref['value'] and result['trace']==ref['trace']
    assert result['stats']['actions_attempted']==ref['stats']['actions_attempted']
    assert result['goal_satisfied']==ref['goal_satisfied']


@pytest.mark.skipif(not NATIVE,reason='parent checked adapter required')
def test_parent_adapter_has_explicit_zero_empty_and_form_semantics():
    module=kernel.ws._core.neural
    if not hasattr(module.Session,'parent_search'):pytest.skip('parent adapter unavailable')
    expr=kernel.parse('x^3+2*x^2+3*x+4');b=Budget(catalogue='v3',seconds=10,max_candidates=1,max_actions=6)
    zero=module.Session().parent_search(expr,native_limits(replace(b,seconds=0)))
    empty=module.Session().parent_search(expr,native_limits(replace(b,max_candidates=0)))
    assert zero['value']==empty['value']==expr and not zero['trace'] and not empty['trace']
    assert zero['stats']['actions_attempted']==empty['stats']['actions_attempted']==0
    constrained=module.Session().parent_search(expr,native_limits(b),'leaf_count','common_denominator_factored')
    assert constrained['value']==expr and constrained['goal_satisfied'] and constrained['best_checked']!=expr


@pytest.mark.skipif(not NATIVE,reason='parent checked adapter required')
def test_parent_adapter_uses_the_same_independent_result_boundary():
    from wolfsymb_neural.search.native import search
    if not hasattr(kernel.ws._core.neural.Session,'parent_search'):pytest.skip('parent adapter unavailable')
    expr=kernel.parse('(x^2-1)/(x-1)');b=Budget(catalogue='v3',seconds=10,max_actions=32,max_candidates=2)
    result=search(expr,budget=b,engine='parent')
    assert result.check.samples==8 and result.complexity_after<result.complexity_before
    assert replay(result.to_dict())==result.value
    with pytest.raises(ValueError,match='B2'):search(expr,budget=b,engine='parent',strategy='neural')


@pytest.mark.skipif(not NATIVE,reason='native typed controller required')
def test_installation_does_not_override_comparison_resource_limits(tmp_path):
    p=M.initialize(0,0,conditional=True,catalogue='v3');p['input.b'][0]=1
    M.save(tmp_path,p,width=0);policy=M.ControllerPolicy(tmp_path,amortized=False)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',0)
    policy.install(session)
    result=session.search(kernel.parse('x^3+2*x^2+3*x+4'),native_limits(Budget(catalogue='v3',seconds=10)),'leaf_count','neural','')
    assert result['stats']['distinct_children']==0 and result['stats']['budget_limit']=='max_children'


@pytest.mark.skipif(not NATIVE,reason='v3 scheduling required')
def test_amortized_v3_consults_the_root_within_its_existing_allowance(tmp_path):
    p=M.initialize(0,0,conditional=True,catalogue='v3');p['input.w'][:]=0;p['input.b'][:]=[0,-20,0];p['policy.op'][-1,-1]=1
    M.save(tmp_path,p,width=0)
    expr=kernel.parse('x^3+2*x^2+3*x+4');b=Budget(catalogue='v3',seconds=1,max_actions=1,max_candidates=1)
    result=simplify(expr,strategy='neural',model=M.ControllerPolicy(tmp_path),budget=b,backend='native')
    assert result.stats.controller_calls>=1 and result.trace[0].action.operation=='horner'
    assert result.check.samples==8 and replay(result.to_dict())==result.value


@pytest.mark.skipif(not NATIVE,reason='v3 student mining required')
def test_student_mining_preserves_catalogue_and_refuses_held_inputs(tmp_path):
    from wolfsymb_neural.learning import controller_data as D
    p=M.initialize(0,0,conditional=True,catalogue='v3');M.save(tmp_path,p,width=0)
    policy=M.ControllerPolicy(tmp_path,amortized=False);row=next(reversible.seeds(1))
    rows=list(D.student_seeds([row],policy,maximum=1,budget=Budget(catalogue='v3',seconds=1,max_actions=8,max_candidates=1)))
    assert len(rows)==1 and rows[0]['split']=='train' and not rows[0]['provenance']['student_fallback']
    assert rows[0]['provenance']['student_budget']['catalogue']=='v3'
    for held in ({**row,'split':'validation'},{**row,'evaluation_only':True}):
        with pytest.raises(ValueError,match='train only'):list(D.student_seeds([held],policy))
