"""Train boundary, preserved domains and honest teacher qualification."""
from dataclasses import replace
import pytest
from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.actions import domain_digest
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.learning.strong_teacher import CheckedPath, discover, select_train
from wolfsymb_neural.learning.search_diagnostics import replay_guarded
from wolfsymb_neural.search.native import available, search


def row(text='(x^2-1)/(x-1)', ident='a', component='a', split='train'):
    expr = kernel.parse(text)
    return {'id': ident, 'component': component, 'split': split,
            'expression_cbor': kernel.encode(expr), 'provenance': {}}


def test_teacher_selection_is_balanced_larger_first_and_rejects_held():
    rows = [row('x+1', 's'), row('x+y+z+2', 'l'), row('x+3', 'other', 'b')]
    assert [r['id'] for r in select_train(rows, 3, 1)] == ['l', 'other', 's']
    assert select_train(rows, 3, 100) == []
    with pytest.raises(ValueError, match='training'):
        select_train([row(split='validation')])
    with pytest.raises(ValueError, match='training'):
        discover(row(split='validation'), Budget())
    with pytest.raises(ValueError, match='duplicate'):
        select_train([rows[0], rows[0]])


@pytest.mark.skipif(not available(), reason='optional native runtime')
def test_teacher_path_rebinds_hidden_construction_guards_and_replays():
    source = row()
    budget = Budget(seconds=2, catalogue='v2', max_candidates=4, max_actions=32)
    extra = kernel.conditions(kernel.parse('1/(y+2)'), budget)
    source['conditions'] = extra
    expr = kernel.decode(source['expression_cbor'])
    result = search(expr, budget=budget)
    path = CheckedPath(source, result)
    assert path.edges and {c['digest'] for c in extra} <= {c['digest'] for c in path.conditions}
    assert path.edges[0]['action'].domain_digest == domain_digest(expr, path.conditions, budget)
    doc = path.document(result)
    assert replay_guarded(doc) == result.value
    q = path.qualify(budget)
    assert q['all_steps_replayed'] and q['catalogue_compatible']
    assert q['offline_discovery_excluded'] and not q['deployable_speed_claim']
    with pytest.raises(VerificationError, match='input'):
        CheckedPath(row('x+7'), result)
    with pytest.raises(VerificationError, match='endpoint'):
        CheckedPath(source, replace(result, complexity_after=123))


@pytest.mark.skipif(not available(), reason='optional native runtime')
def test_qualification_does_not_hide_catalogue_truncation_or_zero_allowance():
    source = row()
    budget = Budget(seconds=2, catalogue='v2', max_candidates=4, max_actions=32)
    path, _, observation = discover(source, budget)
    assert observation['trace']['per_edge_discovery_times_available'] is False
    assert not observation['globally_optimal']
    q = path.qualify(replace(budget, max_candidates=0))
    assert not q['catalogue_compatible'] and not q['all_steps_replayed']
    zero = path.qualify(replace(budget, seconds=0))
    assert not zero['all_steps_replayed']


@pytest.mark.skipif(not available(), reason='optional native runtime')
def test_guided_continuation_counts_work_and_preserves_checks():
    from wolfsymb_neural.contracts import Step
    from wolfsymb_neural.learning import controller_data as D
    from wolfsymb_neural.learning.teacher_continuations import guided_graph
    from wolfsymb_neural.search.native import native_limits, from_raw_action
    expr = kernel.parse('(x+1)*(x+2)')
    budget = replace(D.DEFAULT, max_actions=4, max_depth=2, max_candidates=1)
    session = kernel.ws._core.neural.Session()
    raw, _ = session.enumerate(expr, native_limits(budget))
    expand = next(a for a in raw if a['operation']=='expand')
    child = session.apply(expr, expr, 'expand', native_limits(budget))
    steps = [Step(from_raw_action(expand, budget), kernel.digest(child)).to_dict()]
    graph = guided_graph(session, expr, steps, budget=budget, maximum=3, conditions=())
    assert graph['guided_actions']==1 and len(graph['nodes'])<=3
    assert len(graph['attempts'])<=budget.max_actions and graph['guided_work_charged']
    assert graph['nodes'][graph['edges'][0]['target_index']]==child
    assert not graph['complete']
    limited = guided_graph(session, expr, steps, budget=replace(budget,max_actions=0), maximum=3, conditions=())
    assert limited['guided_actions']==0 and not limited['attempts']
    limited = guided_graph(session, expr, steps, budget=replace(budget,max_states=1), maximum=3, conditions=())
    assert len(limited['nodes'])==1 and len(limited['attempts'])<=budget.max_actions
    source = row('(x+1)*(x+2)', '0'*64)
    source['teacher_continuation']=steps
    arrays, metadata, record = D.matched(source,budget=budget,panel_size=2,maximum=8)
    assert steps[0]['action'] in metadata['actions']
    assert any(o.get('offline_teacher_proposed') for o in metadata['observations'])
    assert all(n['check']['points']==8 for n in record['nodes'])
    assert all(e['exact'] for e in record['edges'])
    bad = {**source, 'teacher_continuation': [{**steps[0], 'after':'0'*64}]}
    with pytest.raises(VerificationError, match='endpoint'):
        D.matched(bad,budget=budget,panel_size=2,maximum=8)


@pytest.mark.skipif(not available(), reason='optional native runtime')
def test_teacher_prefix_rows_preserve_origin_and_reject_held_augmentation():
    from wolfsymb_neural.learning.teacher_continuations import training_rows
    source = row()
    source['provenance']={'origin':'owned'}
    budget = Budget(seconds=2,catalogue='v2',max_candidates=4,max_actions=32)
    path, result, observation = discover(source,budget)
    observation.update(case=source['id'],status='checked',qualification={'1.0':path.qualify(budget)})
    report={'identity':{'model_id':'offline'},'paired':[{'case':source['id'],'headroom':True}],
            'observations':[observation]}
    rows=list(training_rows([source],report))
    assert rows and rows[0]['provenance']['origin']=='owned'
    assert rows[0]['teacher_continuation'] and rows[0]['split']=='train'
    assert rows[0]['provenance']['student_segments'][0]['trace']==[]
    assert rows[0]['expression_cbor']==source['expression_cbor']
    with pytest.raises(ValueError, match='training'):
        list(training_rows([{**source,'split':'validation'}],report))
