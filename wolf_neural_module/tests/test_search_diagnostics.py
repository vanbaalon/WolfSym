"""Finite-graph ceilings, preserved guards and deadline-admitted quality."""
from dataclasses import replace
import json
import pytest
from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.garden.store import GardenStore
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.search_diagnostics import best_path, anytime, GraphArchive, replay_known_path, replay_guarded
from wolfsymb_neural.search.native import available


def test_observed_graph_path_handles_cycles_and_depth_limits():
    def edge(a,b): return {'id':a+b,'source':a,'target':b}
    edges=[edge('a','b'),edge('b','a'),edge('b','c'),edge('a','d')]
    costs={'a':100,'b':120,'c':10,'d':40}
    assert best_path('a',edges,costs,1)['endpoint']=='d'
    result=best_path('a',edges,costs,2)
    assert result['cost']==10 and len(result['path'])==2
    assert best_path('a',edges,costs,0)['path']==()
    with pytest.raises(ValueError):best_path('x',edges,costs,2)


def test_anytime_ignores_late_and_worse_outputs():
    rows=[{'seconds':.25,'cost':80},{'seconds':.5,'cost':90},{'seconds':.75,'cost':20},{'seconds':1.01,'cost':1}]
    r=anytime(rows,100,1,20)
    assert r['normalized_anytime_cost']==.7
    assert r['time_to_target_seconds']==.75 and r['final_admitted_cost']==20
    assert anytime([],100,0,99)['time_to_target_seconds'] is None
    with pytest.raises(ValueError):anytime([{'seconds':-1,'cost':4}],10,1)


def test_runtime_checker_retains_eight_deterministic_independent_points():
    from wolfsymb_neural.learning.multistep import GuardedChecker
    expr=kernel.parse('x+1');budget=Budget()
    runtime=GuardedChecker(expr,[],budget,point_count=8)
    teaching=GuardedChecker(expr,[],budget)
    assert len(runtime.points)==8 and runtime.points==teaching.points[:8]
    runtime.check(expr)
    with pytest.raises(ValueError):GuardedChecker(expr,[],budget,point_count=7)


@pytest.mark.skipif(not available(),reason='native garden required')
def test_live_catalogue_and_exact_guarded_path_replay(tmp_path):
    expr=kernel.parse('(x^2-1)/(x-1)');guard=kernel.parse('z')
    condition={'kind':'nonzero','expression':kernel.text(guard),'expression_cbor':kernel.encode(guard),'digest':kernel.digest(guard)}
    row={'id':'a'*64,'component':'fixture','split':'train','expression_cbor':kernel.encode(expr),
         'conditions':(condition,),'provenance':{'source':'fixture'}}
    budget=replace(D.DEFAULT,seconds=5,max_actions=8,max_candidates=2,max_depth=4)
    _,case,record=D.matched(row,budget=budget,panel_size=4,maximum=16)
    with GardenStore(tmp_path) as store:assert store.admit(record)
    with GraphArchive(tmp_path) as archive:
        graph=archive.graph(case['family']);path=best_path(graph['root'],graph['edges'],graph['costs'],4)
        out=replay_known_path(archive,graph,path['path'],budget)
        assert out['catalogue_compatible'] and out['all_steps_replayed']
        assert out['result']['complexity_after']<out['result']['complexity_before']
        assert replay_guarded(out)==kernel.decode(out['result']['output_cbor'])
        assert condition in out['result']['conditions']
        public = replay_known_path(archive, graph, path['path'], budget, visible_domain_only=True)
        assert condition not in public['initial_conditions']
        from wolfsymb_neural.check import replay
        assert replay(public['result']) == kernel.decode(public['result']['output_cbor'])
        out['initial_conditions']=[]
        with pytest.raises(Exception):replay_guarded(out)


@pytest.mark.skipif(not available(),reason='native snapshots required')
def test_supervisor_incumbent_times_are_admission_times():
    from wolfsymb_neural.learning.deadline import DeadlineSolver
    with DeadlineSolver() as solver:
        solver.warm()
        out=solver.solve(kernel.parse('(x^2-1)/(x-1)'),budget=Budget(seconds=1,catalogue='v2',max_actions=16,max_candidates=1))
    assert out['incumbent_clock']=='supervisor_admission'
    assert all(0<=r['seconds']<=1 for r in out['incumbents'])
    result=anytime(out['incumbents'],out['result']['complexity_before'],1)
    assert result['final_admitted_cost']==out['result']['complexity_after']
