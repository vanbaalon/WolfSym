"""JSON control declarations and validation, shared by parent and worker."""
from fractions import Fraction
from dataclasses import dataclass
import re
import math
from types import MappingProxyType
from . import _json, _label, _number, _integer

POLICIES = ('observation', 'algorithm', 'driven')


def validate_value(spec, value):
    kind = spec['kind']
    if kind == 'select':
        if not isinstance(value, str) or value not in spec['options']:
            raise ValueError('value is not an available choice')
    elif kind in ('slider', 'number'):
        if spec.get('digits'):
            if not isinstance(value, str) or len(value) > 512 or not re.fullmatch(r'[+-]?(?:\d+(?:/\d+)?|(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d{1,4})?)', value):
                raise ValueError('use exact integer/rational or precision-qualified decimal text')
            if '.' in value:
                mantissa = re.split('[eE]', value)[0]
                significant = mantissa.lstrip('+-').replace('.', '').lstrip('0')
                if len(significant) < spec['digits']:
                    raise ValueError('decimal text supplies fewer digits than declared')
            try:
                v = Fraction(value)
            except (ValueError, ZeroDivisionError):
                raise ValueError('invalid exact/decimal value') from None
            lo, hi = Fraction(spec['minimum']), Fraction(spec['maximum'])
        else:
            v = _number(value);lo, hi = spec['minimum'], spec['maximum']
        if not lo <= v <= hi:
            raise ValueError('control value outside bounds')
        if spec.get('step') is not None:
            quotient=(v-lo)/spec['step']
            if not math.isfinite(quotient) or abs(quotient-round(quotient))>1e-9:
                raise ValueError('control value does not lie on its declared step grid')
    elif kind == 'button':
        _integer(value, 0, 1000000)
    else:
        raise ValueError('unknown control kind')
    return value


def declaration(kind, value, *, label, policy, minimum=None, maximum=None, step=None, options=None, digits=None):
    _label(label)
    if policy not in POLICIES:
        raise ValueError('N2 supports observation, algorithm or driven controls; new static problems require a new run')
    spec = dict(kind=kind, label=label, policy=policy, value=value)
    if kind in ('slider','number'):
        if digits is not None:
            _integer(digits, 2, 200)
            if kind != 'number' or not all(isinstance(x,str) and len(x)<=512 for x in (minimum,maximum)):
                raise ValueError('precision controls require number fields and string bounds')
            # Bounds are exact rational/decimal data, never executable expressions.
            if any(not re.fullmatch(r'[+-]?(?:\d+(?:/\d+)?|\d*\.\d+(?:[eE][+-]?\d{1,4})?)', x) for x in (minimum, maximum)):
                raise ValueError('invalid precision-control bounds')
            lo,hi=Fraction(minimum),Fraction(maximum)
            spec['digits']=digits
        else:
            lo,hi=_number(minimum),_number(maximum)
        if lo>=hi:raise ValueError('minimum must precede maximum')
        spec.update(minimum=minimum,maximum=maximum)
        if step is not None:
            if digits or _number(step)<=0:raise ValueError('step must be a positive machine number')
            spec['step']=step
    elif kind=='select':
        if not isinstance(options,(list,tuple)) or not 1<=len(options)<=32:
            raise ValueError('select requires 1..32 distinct choices')
        spec['options']=[_label(x) for x in options]
        if len(set(options))!=len(options):raise ValueError('duplicate choices')
    validate_value(spec,value)
    if len(_json(spec))>4096:raise ValueError('control declaration too large')
    return spec


@dataclass(frozen=True)
class ControlState:
    """Immutable values applied at one explicit checkpoint, not requested edits."""
    values: object
    revision: int
    _changed: object
    _presses: object

    def __init__(self, values, revision, changed, presses):
        object.__setattr__(self, 'values', MappingProxyType(dict(values)))
        object.__setattr__(self, 'revision', revision)
        object.__setattr__(self, '_changed', frozenset(changed))
        object.__setattr__(self, '_presses', MappingProxyType(dict(presses)))
    def __getitem__(self,key):return self.values[key]
    def changed(self,key):return key in self._changed
    def pressed(self,key):return self._presses.get(key,0)


class Stopped(BaseException):
    """Cooperative cancellation, optionally carrying a bounded partial result."""
    partial = None
