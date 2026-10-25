"""Action-conditioned feasible bounds from checked, fit-only search routes.

Terminal and work-penalized bounds may have different witnesses. Neither is an
optimal value, a negative label for an unknown action, nor a live-time promise.
"""
from collections import defaultdict
from dataclasses import asdict, replace
from pathlib import Path
import numpy as np

from .. import kernel
from ..actions import domain_digest, execute
from ..check import verify
from ..contracts import Action, Budget, ACTION_V3
from ..errors import ResourceLimit, VerificationError
from ..garden.checking import check_modular
from ..search.native import native_limits, from_raw_action
from ..serialization import digest_json
from . import inner_partition as P
from .multistep import GuardedChecker
from .checkpoint import sha
from .decision_pilot import read_checked

VERSION='checked-route-bounds/1'


def descriptor(action):
    """Grouping alone may ignore guards; admission must validate their binding."""
    return digest_json({k:v for k,v in action.items() if k not in ('id','schema','domain_digest')})


def select_routes(candidates, *, penalty=.01):
    """Take best terminal and best penalized routes separately per first move."""
    if not np.isfinite(penalty) or not 0<=penalty<1:raise ValueError('route work penalty')
    groups=defaultdict(list)
    for route in candidates:
        steps=route['trace'];before=route['before'];after=route['after']
        if not steps:continue
        if (type(before) is not int or before<1 or type(after) is not int or after<1
                or route['source']!=steps[0]['action']['source']):
            raise ValueError('route source/cost correspondence')
        if after>=before:continue
        key=(route['source'],descriptor(steps[0]['action']))
        groups[key].append(route)
    selected={}
    for key,items in sorted(groups.items()):
        for objective in ('terminal','ns2'):
            best=min(items,key=lambda r:((r['after']/r['before']+(penalty*len(r['trace']) if objective=='ns2' else 0)),
                                         len(r['trace']),r['id']))
            entry=selected.setdefault(best['id'],{'route':best,'objectives':[]})
            entry['objectives'].append(objective)
    return [selected[k] for k in sorted(selected)]


def admit(row, candidate, partition, budget, cache):
    """Check the observed domain, rebind guards, and replay the whole route."""
    if P.role(row,partition)!='fit':raise ValueError('route refresh accepts fit only')
    if budget.catalogue!='v3' or not 1<=len(candidate['trace'])<=min(budget.max_depth,budget.max_actions):
        raise ValueError('route catalogue/action/depth bounds')
    source=kernel.decode(row['expression_cbor']);origin=kernel.digest(source)
    if candidate['source']!=origin or candidate['before']!=kernel.ws.leaf_count(source):
        raise VerificationError('route input identity differs')
    guards=tuple(row['conditions']);runtime_guards=kernel.conditions(source,budget)
    observed_guards=guards if candidate['origin_kind']=='stored_witness' else runtime_guards
    if candidate['origin_kind'] not in ('stored_witness','live_search'):raise ValueError('unrecognized route source')
    checker=GuardedChecker(source,[kernel.decode(c['expression_cbor']) for c in guards],budget)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',512)
    current=source;recent=[];trace=[];costs=[candidate['before']];checks=[];mappings=[]
    root_nodes=int(kernel.node_stats(source)[0]);domain_key=domain_digest(source,guards,budget)
    for step in candidate['trace']:
        old=Action.from_dict(step['action'])
        if (old.version!=ACTION_V3 or old.source!=kernel.digest(current)
                or old.domain_digest!=domain_digest(current,observed_guards,budget)):
            raise VerificationError('observed route action/domain binding differs')
        action=replace(old,domain_digest=domain_digest(current,guards,budget))
        if not trace and row.get('path_context') is not None:
            from .path_context import enumerate_panel
            raw,_=enumerate_panel(row,budget,expr=current,conditions=guards)
        else:raw,_=session.enumerate(current,native_limits(budget),recent=recent)
        live=[from_raw_action(a,budget,guards) for a in raw]
        if action not in live:
            return {'status':'excluded','reason':'action_outside_live_recent_catalogue','candidate':candidate['id']}
        key=digest_json([VERSION,origin,domain_key,digest_json(runtime_guards),action.id,step['after']])
        found=cache.get(key)
        if found is None:
            child=execute(current,action,budget=budget,conditions=guards)
            if kernel.digest(child)!=step['after']:raise VerificationError('refreshed route replay differs')
            if not kernel.domain_implied(current,child,budget,runtime_guards):
                return {'status':'excluded','reason':'runtime_source_domain_cannot_admit','candidate':candidate['id']}
            if int(kernel.node_stats(child)[0])>root_nodes*budget.growth_factor:
                return {'status':'excluded','reason':'growth_limit','candidate':candidate['id']}
            exact=verify(current,child,budget=budget);checker.check(child)
            if not exact.accepted:raise VerificationError('route edge check disagrees')
            evidence={'id':key,'action':action.to_dict(),'after':step['after'],
                'check':asdict(exact),'guarded_points':8,'runtime_domain_implied':True,
                'modular':check_modular(current,child,key,budget)}
            # Run-local owning handles only. No failure/timeout enters the cache.
            if len(cache)>=64:cache.clear()
            cache[key]=(current,child,evidence)
        else:
            before,child,evidence=found
            if before!=current:raise VerificationError('cached route context differs')
        checks.append(evidence);trace.append({'action':action.to_dict(),'after':step['after']})
        mappings.append({'observed_id':old.id,'rebound_id':action.id})
        old_nodes=set(kernel.validate(current,budget))
        recent=[n for n in kernel.validate(child,budget) if n not in old_nodes]
        current=child;costs.append(kernel.ws.leaf_count(child))
    if costs[-1]!=candidate['after']:raise VerificationError('refreshed route cost differs')
    endpoint=verify(source,current,budget=budget);checker.check(current)
    if not endpoint.accepted:raise VerificationError('refreshed endpoint check disagrees')
    proof={'schema':VERSION+'/route','source_case':row['id'],'component':row['component'],
        'inner_partition':partition['id'],'first_action':trace[0]['action']['id'],
        'trace':trace,'costs':costs,'checks':checks,'endpoint_check':asdict(endpoint),
        'identity_mappings':mappings,'budget':asdict(budget),'penalty':.01,
        'source_evidence':candidate['evidence'],'scope':'checked feasible route; not optimal or wall-time guaranteed'}
    if row.get('path_context') is not None:proof['path_context_id']=row['path_context']['id']
    proof['id']=digest_json(proof)
    return {'status':'checked','candidate':candidate['id'],'proof':proof}


def pack_panel(row, proofs, partition, budget, *, panel_size=12):
    """Bound-only rows have no point, policy, timing, stop or semantic targets."""
    from .arithmetic import Encoder, contract
    if P.role(row,partition)!='fit' or not 1<=panel_size<=64:raise ValueError('route panel provenance/size')
    source=kernel.decode(row['expression_cbor']);guards=row['conditions']
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',512)
    if row.get('path_context') is not None:
        from .path_context import enumerate_panel
        raw,complete=enumerate_panel(row,budget,expr=source,conditions=guards)
    else:raw,complete=session.enumerate(source,native_limits(budget))
    live={}
    for a in raw:
        typed=from_raw_action(a,budget,guards);live[typed.id]=typed
    groups=defaultdict(list)
    for proof in proofs:
        if proof['source_case']!=row['id'] or proof['component']!=row['component'] or proof['inner_partition']!=partition['id']:
            raise VerificationError('bound source/ancestry differs')
        groups[proof['first_action']].append(proof)
    if not groups or len(groups)>panel_size:raise ResourceLimit('route bound panel capacity')
    if any(a not in live for a in groups):raise VerificationError('bound first move absent from live panel')
    chosen=[live[a] for a in sorted(groups)]
    for a in raw:
        action=from_raw_action(a,budget,guards)
        if len(chosen)>=panel_size:break
        if action not in chosen:chosen.append(action)
    _,dimension=contract('v3');encoder=Encoder().prepare(source,budget=budget)
    arrays={'x':np.zeros((panel_size,dimension),np.float32),
        **{k:np.zeros(panel_size,np.float32) for k in ('mask','benefit','steps','ns2_benefit','log_seconds','cost_mask','censored')},
        'semantic_left':encoder.local[source].vector.copy(),'semantic_right':encoder.local[source].vector.copy(),
        'semantic_equal':np.array(1,np.float32),'semantic_mask':np.array(0,np.float32)}
    arrays['x'][:len(chosen)]=encoder.actions(chosen,budget=budget,conditions=guards)
    bounds=[]
    for action in chosen:
        routes=groups.get(action.id)
        if not routes:bounds.append(None);continue
        terminal=min(routes,key=lambda p:(p['costs'][-1]/p['costs'][0],len(p['trace']),p['id']))
        penalized=min(routes,key=lambda p:(p['costs'][-1]/p['costs'][0]+.01*len(p['trace']),len(p['trace']),p['id']))
        bounds.append({'action_id':action.id,'benefit':1-terminal['costs'][-1]/terminal['costs'][0],
            'ns2_benefit':1-penalized['costs'][-1]/penalized['costs'][0]-.01*len(penalized['trace']),
            'terminal_witness':terminal['id'],'ns2_witness':penalized['id']})
    identity=digest_json([VERSION,row['id'],bounds,[a.id for a in chosen],partition['id']])
    metadata={'id':identity,'component':row['component'],'split':'train',
        'provenance':{**row['provenance'],'source':'checked_route_bound_refresh','bound_source_case':row['id']},
        'inner_split':'fit','inner_partition':partition['id'],'actions':[a.to_dict() for a in chosen],
        'route_bounds_schema':VERSION,'route_bounds':bounds,'catalogue_complete':complete,
        'route_bound_budget':asdict(budget),
        'observations':[],'point_targets':'none; one-sided bounds only','cost_targets':'masked; no fresh native timing',
        'unknown_alternatives_masked':True,'source_case':row['id']}
    if row.get('path_context') is not None:metadata['path_context']=row['path_context']
    return arrays,metadata


def floors(case, arrays):
    if case.get('route_bounds_schema')!=VERSION:raise ValueError('route bound schema')
    if (case.get('split')!='train' or case.get('inner_split')!='fit'
            or len(case['route_bounds'])!=len(case['actions']) or len(case['actions'])>len(arrays['mask'])):
        raise ValueError('bound source or action correspondence')
    if any(np.any(arrays[k]) for k in ('mask','cost_mask','censored','semantic_mask')):
        raise ValueError('bound-only cases cannot fabricate resolved or timing targets')
    result={k:np.zeros_like(arrays['mask'],dtype=np.float32) for k in ('witness_floor_mask','witness_benefit','witness_ns2_benefit')}
    for i,entry in enumerate(case['route_bounds']):
        if entry is None:continue
        if (entry['action_id']!=case['actions'][i]['id'] or not np.isfinite(entry['benefit'])
                or not np.isfinite(entry['ns2_benefit']) or not 0<entry['benefit']<1
                or entry['ns2_benefit']>entry['benefit']+1e-6):raise ValueError('invalid route bound')
        result['witness_floor_mask'][i]=1;result['witness_benefit'][i]=entry['benefit'];result['witness_ns2_benefit'][i]=entry['ns2_benefit']
    return result


def validate_case(case, directory, arrays):
    """Verify content-addressed proof artifacts before the common data loader."""
    directory=Path(directory);proofs={}
    for reference in case['route_proofs']:
        ident=reference['id']
        if len(ident)!=64 or any(c not in '0123456789abcdef' for c in ident):raise ValueError('proof identity path')
        path=directory/'routes'/(ident+'.json.gz')
        if path.is_symlink() or sha(path)!=reference['sha256']:raise ValueError('route proof checksum/path')
        proof=read_checked(path)['proof'];body=dict(proof);claimed=body.pop('id')
        if (digest_json(body)!=claimed or claimed!=ident or proof['schema']!=VERSION+'/route'
                or proof['source_case']!=case['source_case'] or proof['component']!=case['component']
                or proof['inner_partition']!=case['inner_partition'] or proof['first_action']!=proof['trace'][0]['action']['id']
                or not proof['endpoint_check']['accepted'] or len(proof['trace'])!=len(proof['checks'])
                or len(proof['costs'])!=len(proof['trace'])+1 or any(type(c) is not int or c<1 for c in proof['costs'])
                or not 1<=len(proof['trace'])<=min(proof['budget']['max_depth'],proof['budget']['max_actions'])
                or proof['budget']!=case['route_bound_budget'] or ident in proofs):
            raise ValueError('route proof admission differs')
        if proof.get('path_context_id')!=case.get('path_context',{}).get('id'):
            raise ValueError('route proof path context differs')
        if case.get('path_context') is not None:
            context=dict(case['path_context']);context_id=context.pop('id',None)
            if digest_json(context)!=context_id or context['source']!=proof['trace'][0]['action']['source']:
                raise ValueError('route proof path context identity differs')
        if 'teacher_lineage' in case.get('provenance',{}):
            from .teacher_lineage import validate_case as validate_lineage
            lineage=validate_lineage(case)
            if proof['source_evidence'].get('teacher_lineage')!=lineage:raise ValueError('route proof teacher lineage differs')
        for index,(step,check) in enumerate(zip(proof['trace'],proof['checks'])):
            if (step['action']!=check['action'] or step['after']!=check['after']
                    or index>0 and step['action']['source']!=proof['trace'][index-1]['after']
                    or not check['check']['accepted'] or check['guarded_points']<8 or not check['runtime_domain_implied']
                    or check['modular']['status'] not in ('passed','not_sampled')):raise ValueError('route edge evidence differs')
        proofs[ident]=proof
    for entry in case['route_bounds']:
        if entry is None:continue
        for field,objective in (('terminal_witness','benefit'),('ns2_witness','ns2_benefit')):
            proof=proofs[entry[field]]
            expected=1-proof['costs'][-1]/proof['costs'][0]-(proof['penalty']*len(proof['trace']) if objective=='ns2_benefit' else 0)
            if proof['first_action']!=entry['action_id'] or abs(expected-entry[objective])>1e-6:
                raise ValueError('bound credited to a different action or route')
    floors(case,arrays)
