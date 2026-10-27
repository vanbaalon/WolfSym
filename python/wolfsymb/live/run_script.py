"""Bounded .ws adapters for imported worker functions and their handles."""
from .runtime import start


def json_arg(value):
    from .. import api
    if isinstance(value,api.Expr):
        if value.kind!='number':raise ValueError('worker arguments require JSON data, not symbolic handles')
        value=value.to_python()
        if type(value) is not int:raise ValueError('pass exact noninteger values as decimal/rational strings')
    if isinstance(value,list):return [json_arg(v) for v in value]
    if value is None or isinstance(value,(str,bool,int,float)):return value
    raise ValueError('unsupported worker argument')


def run_start(function,args=None):
    if args is None:args=[]
    if not isinstance(args,list):raise ValueError('arguments must be a list')
    return start(function,*json_arg(args))


def run_set(run,rules,revision):
    from ..script import Rule,_int
    if not isinstance(rules,list):raise ValueError('expected string-key rules')
    values={}
    for rule in rules:
        if not isinstance(rule,Rule) or not isinstance(rule[0],str) or rule[0] in values:raise ValueError('expected distinct string-key rules')
        values[rule[0]]=json_arg(rule[1])
    return run.set_parameters(values,expected_revision=_int(revision))


SCRIPT_FUNCTIONS={
 'liveStart':run_start,
 'liveServe':lambda r:r.session.serve(r),
 'liveSnapshot':lambda r:r.snapshot(),
 'liveSet':run_set,
 'livePause':lambda r:r.pause(),
 'liveResume':lambda r:r.resume(),
 'liveStop':lambda r:r.stop(),
 'liveResult':lambda r:r.result(),
 'liveDispose':lambda r:r.close(),
}
