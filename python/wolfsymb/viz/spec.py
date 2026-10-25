"""Portable VisualSpec v1. No live kernel handles or executable source code."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import math

from .scale import spec_budget, PACKED_SPEC_BYTES

MAX_BYTES = 1_000_000
OPS = {'number', 'input', 'add', 'mul', 'pow', 'sin', 'cos', 'tan', 'exp', 'log',
       'abs', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh', 'asinh', 'acosh', 'atanh'}


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=True, allow_nan=False)


def _finite(value):
    if type(value) not in (int, float) or not math.isfinite(value) or abs(value) > 1e100:
        raise ValueError('expected a finite number with magnitude <= 1e100')


def _text(value, limit=4096):
    if not isinstance(value, str) or len(value) > limit:
        raise ValueError('invalid or oversized text')


def validate(spec):
    """Validate before rendering; bounded operations, backward references, no code."""
    if isinstance(spec,dict) and 'algebra' in spec:
        from .algebra import validate_algebra
        validate_algebra(spec)
    if isinstance(spec, dict) and 'complex_analysis' in spec:
        from .complex_analysis import validate_complex
        validate_complex(spec)
    if isinstance(spec,dict) and 'three' in spec and spec.get('schema')!='wolfsymb.visual/5':raise ValueError('3D nodes require VisualSpec v5')
    if isinstance(spec,dict) and spec.get('schema')=='wolfsymb.visual/5':
        from .three import validate_three
        validate_three(spec)
        from .scene import point,materialize
        base={**spec,'schema':'wolfsymb.visual/2','hidden_layers':[],'scene':materialize([point((0,0),opacity=0).to_dict()])}
        # 3D references were checked against 3D nodes; validate common fields separately.
        base.pop('three',None)
        base.pop('interaction_history',None)
        validate(base)
        if 'interaction_history' in spec:
            from .interaction import validate_history
            validate_history(spec,spec['interaction_history'])
        return spec
    if isinstance(spec, dict) and spec.get('schema') == 'wolfsymb.visual/3':
        from .composition import validate_document
        return validate_document(spec)
    if isinstance(spec,dict) and spec.get('schema')=='wolfsymb.visual/4':
        from .scientific import validate_scientific
        validate_scientific(spec)
        base={**spec,'schema':'wolfsymb.visual/2'}
        base.pop('complex_analysis', None)
        if not base['layers'] and not base['scene']:
            from .scene import point,materialize
            base['scene']=materialize([point((0,0),opacity=0).to_dict()])
        base['hidden_layers']=[i for i in base.get('hidden_layers',[]) if i in {l['id'] for l in base['layers']}]
        validate(base)
        if len(canonical(spec).encode())>spec_budget(spec):raise ValueError('VisualSpec exceeds 1 MB')
        if set(spec.get('hidden_layers',[]))-{p['id'] for p in spec['plots']}-{p['id'] for p in spec['layers']}:raise ValueError('unknown hidden layer')
        return spec
    if not isinstance(spec, dict) or spec.get('schema') not in ('wolfsymb.visual/1', 'wolfsymb.visual/2'):
        raise ValueError('unsupported VisualSpec schema')
    if len(canonical(spec).encode()) > spec_budget(spec):
        raise ValueError('VisualSpec exceeds 1 MB')
    for name in ('title', 'xlabel', 'ylabel'):
        _text(spec[name])
    if spec['theme'] not in ('paper', 'explore', 'dark', 'talk'):
        raise ValueError('unsupported theme')
    for name in ('width', 'height'):
        if type(spec[name]) is not int or not 240 <= spec[name] <= 2400:
            raise ValueError('figure dimensions must be integers in [240, 2400]')
    for name in ('domain', 'yrange'):
        r = spec[name]
        if r is None and name == 'yrange':
            continue
        if not isinstance(r, list) or len(r) != 2:
            raise ValueError('invalid axis range')
        for x in r:
            _finite(x)
        if r[0] >= r[1] or r[1] - r[0] < max(abs(r[0]), abs(r[1]), 1) * 1e-14:
            raise ValueError('axis range is reversed or too narrow')
    from .interaction import validate_interactions
    validate_interactions(spec)
    scene = spec.get('scene', [])
    version2 = spec['schema'] == 'wolfsymb.visual/2'
    if not version2 and 'scene' in spec:
        raise ValueError('scene nodes require VisualSpec v2')
    if version2:
        from .scene import validate_scene
        validate_scene(scene)
        if type(spec['axes']) is not bool or type(spec['clip_to_view']) is not bool or spec['aspect'] not in ('auto', 'equal'):
            raise ValueError('invalid scene view options')
    inputs = spec['inputs']
    if not isinstance(inputs, list) or not (0 if version2 and not spec['layers'] else 1) <= len(inputs) <= 17:
        raise ValueError('invalid inputs')
    ids = set()
    for i, v in enumerate(inputs):
        _text(v['id'], 128); _text(v['name']); _text(v['latex'])
        if v['id'] in ids:
            raise ValueError('duplicate input identity')
        ids.add(v['id'])
        if i:
            for key in ('min', 'max', 'value'):
                _finite(v[key])
            if not v['min'] <= v['value'] <= v['max'] or v['min'] >= v['max'] or (v['step'] is not None and (not isinstance(v['step'], (float,int)) or v['step'] <= 0)):
                raise ValueError('invalid parameter bounds')
            if v['step'] is not None:
                _finite(v['step'])
    layers = spec['layers']
    if not isinstance(layers, list) or not (0 if version2 else 1) <= len(layers) <= 8:
        raise ValueError('expected 1–8 curves')
    if not layers and not scene:
        raise ValueError('a figure requires curves or scene nodes')
    layer_ids = set()
    for layer in layers:
        if 'color' in layer:
            from .scene import validate_style
            validate_style({'stroke':layer['color']})
        _text(layer['id'], 128)
        if layer['id'] in layer_ids:
            raise ValueError('duplicate layer identity')
        layer_ids.add(layer['id'])
        for key in ('expression', 'latex', 'expression_hash', 'context_hash'):
            _text(layer['source'][key])
        _text(layer['label'])
        program = layer['program']
        if not isinstance(program, list) or not 1 <= len(program) <= 512:
            raise ValueError('program must have 1–512 instructions')
        depths = []
        for index, node in enumerate(program):
            op = node['op']
            if op not in OPS:
                raise ValueError('unsupported opcode')
            args = node.get('args', [])
            if not isinstance(args, list) or len(args) > 64 or any(type(j) is not int or not 0 <= j < index for j in args):
                raise ValueError('invalid instruction references')
            if op == 'number':
                _finite(node['value'])
                if args:
                    raise ValueError('number cannot have arguments')
            elif op == 'input':
                if node['id'] not in ids or args:
                    raise ValueError('unknown input')
            elif op in ('add', 'mul'):
                if not args:
                    raise ValueError('empty arithmetic instruction')
            elif len(args) != (2 if op == 'pow' else 1):
                raise ValueError('invalid opcode arity')
            depths.append(1 + max((depths[j] for j in args), default=0))
            if depths[-1] > 64:
                raise ValueError('program depth exceeds 64')
        if type(layer['output']) is not int or not 0 <= layer['output'] < len(program):
            raise ValueError('invalid output')
        if len(layer['guards']) > 64 or len(layer['exclusions']) > 128:
            raise ValueError('too many domain guards')
        for guard in layer['guards']:
            if guard['kind'] not in ('nonzero', 'positive', 'nonnegative'):
                raise ValueError('invalid guard')
            for k in ('node', 'root'):
                j = guard[k] if k == 'node' else guard.get(k)
                if (k == 'node' and j is None) or (j is not None and (type(j) is not int or not 0 <= j < len(program))):
                    raise ValueError('invalid guard reference')
        for x in layer['exclusions']:
            _finite(x)
    if spec['quality'] not in ('adaptive', 'preview'):
        raise ValueError('unsupported sampling quality')
    if 'hidden_layers' in spec and (not isinstance(spec['hidden_layers'],list) or len(set(spec['hidden_layers']))!=len(spec['hidden_layers']) or set(spec['hidden_layers'])-layer_ids):
        raise ValueError('invalid hidden layer identities')
    return spec


@dataclass(frozen=True)
class VisualSpec:
    """An immutable canonical JSON value; ``to_dict`` always returns a copy."""
    _json: str

    def __post_init__(self):
        if not isinstance(self._json, str) or len(self._json.encode()) > PACKED_SPEC_BYTES:
            raise ValueError('VisualSpec exceeds 1 MB')
        try:
            value = json.loads(self._json)
            validate(value)
        except (KeyError, TypeError, RecursionError, OverflowError, IndexError, AttributeError) as exc:
            raise ValueError('malformed VisualSpec') from exc
        object.__setattr__(self, '_json', canonical(value))

    @classmethod
    def from_dict(cls, value):
        return cls(canonical(value))

    @classmethod
    def from_json(cls, value):
        return cls(value)

    def to_dict(self):
        return json.loads(self._json)

    def to_json(self):
        return self._json

    @property
    def digest(self):
        return hashlib.sha256(self._json.encode()).hexdigest()
