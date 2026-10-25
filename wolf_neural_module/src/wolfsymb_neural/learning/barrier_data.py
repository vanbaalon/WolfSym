"""Checked growth-barrier witnesses mined from an existing fit-only garden.

Barriers refer to the observed finite graph. Missing non-increasing alternatives
are unknown; this is neither proof that growth is mathematically necessary nor
evidence that live B2 cannot find an easier route.
"""
from dataclasses import asdict, replace
import time

from .. import kernel
from ..actions import domain_digest, execute
from ..check import verify
from ..contracts import Budget
from ..errors import VerificationError
from ..garden.checking import check_modular
from ..search.native import native_limits, from_raw_action
from ..serialization import digest_json
from . import inner_partition as P
from .multistep import GuardedChecker
from .search_diagnostics import best_path

VERSION='checked-graph-barriers/1'


def candidates(graph, *, min_leaves=100, max_leaves=10000, max_depth=8, work_penalty=.01):
    if graph['split']!='train':raise ValueError('barrier mining accepts global TRAIN only')
    if not 1<=min_leaves<=max_leaves or not 2<=max_depth<=16 or not 0<=work_penalty<1:
        raise ValueError('barrier mining bounds')
    edges=graph['edges'];costs=graph['costs']
    monotone=[e for e in edges if costs[e['target']]<=costs[e['source']]]
    result=[]
    for source,scale in sorted(costs.items()):
        if not min_leaves<=scale<=max_leaves:continue
        best=best_path(source,edges,costs,max_depth)
        if len(best['path'])<2 or 1-best['cost']/scale-work_penalty*len(best['path'])<=0:continue
        greedy=best_path(source,monotone,costs,max_depth)
        if best['cost']>=greedy['cost']:continue
        result.append({'id':digest_json([VERSION,graph['family'],source,[e['id'] for e in best['path']]]),
            'family':graph['family'],'source':source,'endpoint':best['endpoint'],
            'path':best['path'],'before':scale,'after':best['cost'],'monotone_best':greedy['cost'],
            'steps':len(best['path']),'work_penalized_benefit':1-best['cost']/scale-work_penalty*len(best['path']),
            'scope':'observed_graph_only'})
    return result


def admit(candidate, graph, parent, partition, archive, *, budget=None):
    """Fresh v3 catalogue correspondence and exact/domain-guarded path replay."""
    if P.role(parent,partition)!='fit' or graph['split']!='train':raise ValueError('fit-only graph source required')
    if candidate['family']!=graph['family'] or parent['family']!=graph['family']:
        raise VerificationError('barrier family ancestry differs')
    budget=budget or Budget(seconds=30,catalogue='v3',max_candidates=8,max_subsets=8,max_depth=8,max_terms=20000)
    if budget.catalogue!='v3' or len(candidate['path'])>budget.max_depth:raise ValueError('barrier catalogue/depth differs')
    source,guards,scale=archive.node(candidate['source']);current=source
    if scale!=candidate['before']:raise VerificationError('barrier source cost differs')
    initial_nodes=int(kernel.node_stats(source)[0])
    runtime_guards=kernel.conditions(source,budget)
    guard_values=[kernel.decode(c['expression_cbor']) for c in guards]
    checker=GuardedChecker(source,guard_values,budget)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',512)
    suffix=[];checks=[];sizes=[scale];mappings=[]
    for edge in candidate['path']:
        if edge not in graph['edges']:raise VerificationError('barrier edge absent from checked source graph')
        old=edge['action']
        if old.version!='rational-macros/3':raise ValueError('barrier requires original v3 edges')
        if kernel.digest(current)!=old.source:raise VerificationError('barrier source snapshot differs')
        action=replace(old,domain_digest=domain_digest(current,guards,budget))
        raw,complete=session.enumerate(current,native_limits(budget))
        live=[from_raw_action(a,budget,guards) for a in raw]
        if action not in live:
            return {'status':'excluded','reason':'target_outside_fresh_audited_catalogue','candidate':candidate['id']}
        tick=time.monotonic();child=execute(current,action,budget=budget,conditions=guards)
        seconds=time.monotonic()-tick
        expected,_,cost=archive.node(edge['target'])
        if child!=expected or kernel.ws.leaf_count(child)!=cost:raise VerificationError('barrier replay endpoint differs')
        if not kernel.domain_implied(current,child,budget,runtime_guards):
            return {'status':'excluded','reason':'runtime_source_domain_cannot_admit','candidate':candidate['id']}
        if int(kernel.node_stats(child)[0])>initial_nodes*budget.growth_factor:
            return {'status':'excluded','reason':'configured_growth_limit','candidate':candidate['id']}
        exact=verify(current,child,budget=budget)
        if not exact.accepted:raise VerificationError('barrier edge exact/independent check disagrees')
        checker.check(child)
        modular=check_modular(current,child,digest_json([VERSION,action.id,edge['target']]),budget)
        checks.append({'exact_and_independent':asdict(exact),'guarded_points':8,'modular':modular,'runtime_domain_implied':True})
        mappings.append({'observed_id':old.id,'rebound_id':action.id,'catalogue_size':len(live),'catalogue_complete':complete})
        suffix.append({'action':action.to_dict(),'after':kernel.digest(child),'replay_operation_seconds':seconds})
        current=child;sizes.append(cost)
    if sizes[-1]!=candidate['after'] or not any(b>a for a,b in zip(sizes,sizes[1:])):
        raise VerificationError('barrier growth or terminal cost differs')
    final=verify(source,current,budget=budget);checker.check(current)
    if not final.accepted:raise VerificationError('barrier endpoint check disagrees')
    ident=digest_json([VERSION,candidate['id'],[s['action']['id'] for s in suffix],partition['id']])
    row={'id':ident,'component':parent['component'],'split':'train','inner_partition':partition['id'],'inner_split':'fit',
        'expression_cbor':kernel.encode(source),'conditions':guards,'teacher_continuation':suffix,
        'proposal_profile':'audit-lazy',
        'provenance':{**parent['provenance'],'source':'checked_graph_barrier','source_root_id':parent['id'],
            'source_family':graph['family'],'source_state':candidate['source'],'external_expression_used':False,
            'temporary_growth':True,'new_independent_ancestry':False,
            'runtime_source_domain_implied':True,
            'teacher_scope':'best-known finite observed graph barrier; live B2 difficulty unestablished'}}
    if P.role(row,partition)!='fit':raise VerificationError('barrier row crossed ancestry')
    return {'status':'checked','candidate':candidate['id'],'teacher_row':row,'costs':sizes,
        'checks':{'endpoint':asdict(final),'edges':checks},'identity_mappings':mappings,
        'monotone_observed_best':candidate['monotone_best'],'unknown_alternatives_masked':True,
        'scope':'observed_graph_only','is_plateau_observation':False}
