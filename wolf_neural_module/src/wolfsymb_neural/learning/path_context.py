"""Locally executable decisions on checked paths, not historical search queues."""
from .. import kernel
from ..actions import domain_digest
from ..errors import VerificationError
from ..search.native import native_limits, from_raw_action
from ..serialization import digest_json

VERSION = 'checked-path-context/1'
PROPOSAL_LIMITS = ('max_candidates','max_subsets','max_nodes','max_terms','max_power','max_coefficient_bits','growth_factor')


def capture(expr, previous, guards, budget, evidence):
    old = set(kernel.validate(previous, budget)) if previous is not None else set(kernel.validate(expr, budget))
    recent = [n for n in kernel.validate(expr, budget) if n not in old]
    session = kernel.ws._core.neural.Session(); session.search_profile('audit-lazy',512)
    raw, complete = session.enumerate(expr,native_limits(budget),recent=recent)
    body = {'schema':VERSION,'source':kernel.digest(expr),'domain':domain_digest(expr,guards,budget),
        'recent':[kernel.digest(n) for n in recent],'catalogue':budget.catalogue,
        'remaining_depth':budget.max_depth,'remaining_actions':budget.max_actions,
        'proposal_limits':{k:getattr(budget,k) for k in PROPOSAL_LIMITS},
        'actions':[from_raw_action(a,budget,guards).to_dict() for a in raw],
        'catalogue_complete':complete,'evidence':evidence,
        'scope':'full local catalogue after a checked path prefix; not observed pending actions or a resumed search'}
    body['id']=digest_json(body)
    return body


def enumerate_panel(row, budget, *, expr=None, conditions=None):
    context=row['path_context'];body=dict(context);ident=body.pop('id')
    source=kernel.decode(row['expression_cbor']) if expr is None else expr
    guards=row['conditions'] if conditions is None else conditions
    if (digest_json(body)!=ident or body['schema']!=VERSION or body['source']!=kernel.digest(source)
            or body['catalogue']!=budget.catalogue or body['domain']!=domain_digest(source,guards,budget)
            or row.get('candidate_context') is not None):
        raise VerificationError('checked path context identity differs')
    if (type(body['remaining_depth']) is not int or type(body['remaining_actions']) is not int
            or not 0<budget.max_depth<=body['remaining_depth'] or not 0<budget.max_actions<=body['remaining_actions']
            or body['proposal_limits']!={k:getattr(budget,k) for k in PROPOSAL_LIMITS}):
        raise VerificationError('checked path context resource limits differ')
    nodes={kernel.digest(n):n for n in kernel.validate(source,budget)}
    if len(set(body['recent']))!=len(body['recent']) or any(k not in nodes for k in body['recent']):
        raise VerificationError('checked path context contains stale recent targets')
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',512)
    raw,complete=session.enumerate(source,native_limits(budget),recent=[nodes[k] for k in body['recent']])
    actions=[from_raw_action(a,budget,guards).to_dict() for a in raw]
    if actions!=body['actions'] or complete!=body['catalogue_complete']:
        raise VerificationError('checked path catalogue correspondence differs')
    return raw,complete
