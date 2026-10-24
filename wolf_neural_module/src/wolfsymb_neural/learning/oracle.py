"""Bounded research-only queue hints, never evidence or executable checkpoints.

Hints contain owning, structural CBOR expressions. They can only reprioritize
actions already proposed by native search; normal exact/domain/endpoint checks
remain in place. Discovery and qualification are explicitly offline.
"""
from dataclasses import asdict
import json

from .. import kernel
from ..contracts import ActionArguments, OPERATIONS_V3
from ..serialization import digest_json

VERSION = 'checked-path-oracle/1'
MAX_BYTES = 2 << 20
MAX_STEPS = 8


def resources(budget):
    return {k: v for k, v in asdict(budget).items() if k != 'seconds'}


def pack(source, budget, actions):
    body = {'schema': VERSION, 'root': kernel.digest(source), 'resources': resources(budget), 'actions': actions}
    body['id'] = digest_json(body)
    if len(actions) > MAX_STEPS or len(json.dumps(body).encode()) > MAX_BYTES:
        raise ValueError('oracle hint bound')
    return body


def decode(payload, source, budget):
    if not isinstance(payload, dict) or set(payload) != {'schema', 'root', 'resources', 'actions', 'id'}:
        raise ValueError('oracle hint schema')
    if len(json.dumps(payload).encode()) > MAX_BYTES:raise ValueError('oracle hint bound')
    body = dict(payload);identity = body.pop('id')
    actions = body['actions']
    if (digest_json(body) != identity or body['schema'] != VERSION or body['root'] != kernel.digest(source)
            or body['resources'] != resources(budget) or not isinstance(actions, list) or len(actions) > min(MAX_STEPS, budget.max_depth)):
        raise ValueError('oracle source/resource binding')
    result = []
    for index, item in enumerate(actions):
        if set(item) != {'source', 'target', 'variable', 'operation', 'subset', 'inner_op', 'coeff_op'}:
            raise ValueError('oracle action schema')
        if item['operation'] not in OPERATIONS_V3:raise ValueError('oracle operation')
        expr = kernel.decode(item['source']);target = kernel.decode(item['target'])
        variable = kernel.decode(item['variable']) if item['variable'] is not None else None
        nodes = kernel.validate(expr, budget)
        if (expr.context != source.context or target not in nodes or index == 0 and expr != source
                or variable is not None and (variable.kind != 'symbol' or variable not in nodes)):
            raise ValueError('oracle action ownership/source')
        args = ActionArguments(tuple(item['subset']), kernel.digest(variable) if variable is not None else '', item['inner_op'], item['coeff_op'])
        result.append({'source': expr, 'target': target, 'variable': variable, 'operation': item['operation'],
                       'subset': list(args.subset), 'inner_op': args.inner_op, 'coeff_op': args.coeff_op})
    return result
