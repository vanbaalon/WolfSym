"""Replay persistent edges rather than trusting stored check-status strings."""
import base64
import json

from .. import kernel
from ..actions import StateCache,execute
from ..check import domain_conditions
from ..contracts import Action,Budget,Goal
from ..data.templates import TEMPLATES,expression,template_seed
from ..serialization import digest_json
from ..errors import ResourceLimit
from .checking import EndpointChecker,check_modular


def _family(store,family,template,split,canonical,provenance,deadline=None):
    if provenance.get('version')=='matched-controller-data/2':
        from ..learning.controller_data import audit_family
        return audit_family(store,family,provenance,deadline)
    sized=provenance.get('version')=='owned-coverage-garden/1'
    if sized:
        from .seeds import descriptor,expression as sized_seed
        from ..data.benchmark_v2 import REGISTRY
        expected=descriptor(provenance['index'],provenance['master_seed'],split,provenance['excluded'])
        valid=template in REGISTRY and REGISTRY[template]['split']==split and split!='test'
    else:
        expected=template_seed(provenance['index'],provenance['master_seed'],split)
        valid=template in TEMPLATES and TEMPLATES[template]['split']==split and split!='test'
    if not valid:
        raise ValueError('template leakage or unknown template')
    if provenance!=expected or family!=expected['id'] or template!=expected['template']:
        raise ValueError('family provenance does not identify a synthetic construction')
    root=store.db.execute('SELECT root FROM seeds WHERE family=?',(family,)).fetchone()[0]
    rows=store.db.execute('SELECT id,blob,domain,cost,form,check_json FROM nodes WHERE id IN (SELECT source FROM edges WHERE family=? UNION SELECT target FROM edges WHERE family=? UNION SELECT root FROM seeds WHERE family=?)',(family,family,family)).fetchall()
    expressions,domains={},{}
    for identity,blob,domain,cost,form,check in rows:
        expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode())
        conditions=json.loads(domain)
        if identity!=digest_json({'expression':kernel.digest(expr),'conditions':conditions,'schema':'garden-state/1'}):
            raise ValueError('garden node identity mismatch')
        if kernel.ws.leaf_count(expr)!=cost or json.loads(check)['status']!='passed':
            raise ValueError('invalid garden endpoint metadata')
        if bool(form)!=kernel.form_satisfied(expr,Goal(required_form='common_denominator_factored')):
            raise ValueError('invalid hard-form metadata')
        expressions[identity]=expr; domains[identity]=conditions
    # Regenerate from the synthetic descriptor. Evaluation-only CBOR, including
    # research/Mathematica expressions, cannot be relabelled as a seed.
    if expressions[root]!=(sized_seed(expected) if sized else expression(template,expected['seed'])):
        raise ValueError('seed differs from its synthetic construction')
    if kernel.digest(kernel.canonical_rational(expressions[root]))!=canonical:
        raise ValueError('garden canonical-group mismatch')
    checker=EndpointChecker(expressions[root]); memo=StateCache(Budget(catalogue='v2'))
    for identity,value in expressions.items():
        checker.check(value)
        if list(domain_conditions(expressions[root],value,Budget()))!=domains[identity]:
            raise ValueError('garden domain conditions differ from source/endpoint')
    replayed=0; forward={}
    for edge_id,source,target,action,exact,modular in store.db.execute('SELECT id,source,target,action,exact,modular FROM edges WHERE family=? ORDER BY id',(family,)):
        if deadline:deadline()
        action=Action.from_dict(json.loads(action))
        if edge_id!=digest_json({'family':family,'source':source,'action':action.id,'target':target}):
            raise ValueError('edge identity mismatch')
        value=execute(expressions[source],action,budget=Budget(catalogue='v2'),conditions=domains[root],memo=memo)
        # execute proves the changed subtree exactly before caching it.
        # Replaying the rebuilding step establishes this edge by congruence;
        # repeating a full-expression rational normalization is unnecessary.
        if value!=expressions[target]:
            raise ValueError('edge replay/equality failed')
        actual=check_modular(expressions[source],value,edge_id,Budget())
        if actual!=json.loads(modular) or exact!=1: raise ValueError('edge check metadata mismatch')
        replayed+=1
        forward.setdefault(source,set()).add(target)
    reached={root}; pending=[root]
    while pending:
        for target in forward.get(pending.pop(),()):
            if target not in reached:reached.add(target);pending.append(target)
    if reached!=set(expressions):raise ValueError('garden contains endpoints unreachable from its checked seed')
    from ..check import replay
    for document, in store.db.execute('SELECT document FROM teachers WHERE family=?',(family,)):
        document=json.loads(document)
        if document['source_digest']!=kernel.digest(expressions[root]): raise ValueError('teacher source mismatch')
        replay(document)
    return replayed


def audit(store,progress=None,deadline=None):
    summary=store.summary()
    if summary['quarantined'] or summary['unchecked_edges']:
        raise ValueError('garden contains quarantined or unchecked records')
    families=list(store.db.execute('SELECT id,template,split,canonical,provenance FROM families ORDER BY id'))
    replayed=0
    for ordinal,(family,template,split,canonical,provenance) in enumerate(families):
        if deadline:deadline()
        provenance=json.loads(provenance)
        try:
            replayed+=_family(store,family,template,split,canonical,provenance,deadline)
        except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded):
            raise # inconclusive resource limits are not mathematical disagreements
        except Exception as error:
            store.quarantine(family,provenance,f'audit disagreement: {type(error).__name__}: {error}')
            with store.db: store.db.execute("UPDATE families SET status='quarantined' WHERE id=?",(family,))
            raise
        if progress:progress({'families_replayed':ordinal+1,'edges_replayed':replayed})
    return {**summary,'schema':'garden-audit/1','passed':True,'edges_replayed':replayed,
            'template_overlap':0,'synthetic_seed_regeneration':True,
            'trust':'exact; independent sampling; no production certificate'}
