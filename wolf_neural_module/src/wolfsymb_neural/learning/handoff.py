"""Explicit deterministic-first native search settings; no ML imports."""
import math

DEFAULTS = {'stall_actions': 16, 'stall_seconds': .02, 'min_remaining': .01, 'reprice': 256, 'on_timeout': False}


def normalize(value):
    if value is None:return None
    if value is True:value = {}
    if not isinstance(value, dict) or set(value) - DEFAULTS.keys():raise ValueError('handoff must be True or a settings dictionary')
    result = {**DEFAULTS, **value}
    if type(result['on_timeout']) is not bool:raise ValueError('invalid handoff on_timeout')
    for name, maximum in (('stall_actions',1000000),('reprice',1024)):
        if type(result[name]) is not int or not 1<=result[name]<=maximum:raise ValueError('invalid handoff '+name)
    for name in ('stall_seconds','min_remaining'):
        if type(result[name]) not in (int,float) or not math.isfinite(result[name]) or not 0<=result[name]<=3600:
            raise ValueError('invalid handoff '+name)
    return result


def install(session, settings):
    from .. import kernel
    if kernel.ws._core.neural.capabilities().get('handoff') != 'deterministic-plateau/1':
        raise ValueError('deterministic-first handoff requires native runtime 0.3.6+')
    options=dict(settings);on_timeout=options.pop('on_timeout',False)
    if on_timeout:
        if kernel.ws._core.neural.capabilities().get('attempt_limits')!='cooperative-per-attempt/1':raise ValueError('timeout handoff requires native 0.3.7+')
        options['on_timeout']=True
    session.neural_handoff(**options)
